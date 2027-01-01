// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <algorithm>
#include <boost/hash2/sha2.hpp>
#include <cmath>
#include <fstream>
#include <future>
#include <stdexcept>
#include <sys/wait.h>
#include <unistd.h>
#include "SyntheticIndex.hpp"
using namespace stellar;
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Index regression");
}
template <class F>
void reject(F f) {
  try {
    f();
  } catch (const std::exception&) {
    return;
  }
  check(false);
}
std::string hash(std::string_view s) {
  boost::hash2::sha2_256 h;
  h.update(s.data(), s.size());
  return boost::hash2::to_string(h.result());
}
std::string read_bytes(const std::filesystem::path& path) {
  std::ifstream in(path, std::ios::binary);
  return {std::istreambuf_iterator<char>(in), {}};
}
int main(int argc, char** argv) {
  namespace fs = std::filesystem;
  std::vector<Source> rows;
  for (size_t i = 0; i < 200; ++i) {
    double t = double(i % 80);
    rows.push_back(
        {(Id{1} << 63) + i, {std::cos(t), std::sin(t), 0}, {1, 2, 3}});
  }
  if (argc == 3) {
    auto loaded = SyntheticIndex::fixture(argv[1], argv[2], rows);
    Scratch scratch(rows.size());
    Statistics stats;
    check(loaded->visit(identity_rotation, {1, 0, 0}, 2., scratch, stats,
                        [](auto&) { return true; }));
    check(stats.delivered == rows.size() && loaded->startup().builds == 0);
    return 0;
  }
  auto root = fs::temp_directory_path() /
              ("synthetic-index-" + std::to_string(getpid()));
  check(fs::create_directory(root));
  fs::create_directory(root / "sky");
  auto src = root / "sky/manifest.json";
  std::ofstream(src) << "fixture";
  auto tree = Spatial::fixture(rows);
  auto build = [&](const char* name, size_t disk) {
    return SyntheticIndex::write(*tree, src, root / name, manifest_pin,
                                 payload_pin, disk);
  };
  const auto disk = SyntheticIndex::disk_required(rows.size());
  reject([&] { build("a", disk - 1); });
  reject([&] { build("sky/unsafe", disk); });
  reject([&] { SyntheticIndex::disk_required(size_t(-1)); });
  auto compete = [&] {
    try {
      build("race", disk);
      return true;
    } catch (const std::exception&) {
      return false;
    }
  };
  auto racer = std::async(std::launch::async, compete);
  bool won = compete();
  check(won != racer.get());
  auto a = build("a", disk), b = build("b", disk);
  check(a.tree == b.tree && a.descriptor == b.descriptor);
  reject([&] { build("a", disk); });
  fs::create_directory(root / "partial");
  std::ofstream(root / "partial/tree.pending") << "interrupted";
  reject([&] { build("partial", disk); });
  auto moved = root.string() + "-moved";
  fs::rename(root, moved);
  root = moved;
  check(read_bytes(root / "sky/manifest.json") == "fixture");
  auto file = root / "a/SyntheticSky.yaml";
  reject([&] { SyntheticIndex::fixture(file, "bad", rows); });
  reject([&] {
    SyntheticIndex::open(file, a.descriptor, manifest_pin, payload_pin,
                         Spatial::persistent_budget - 1);
  });
  auto pid = fork();
  check(pid >= 0);
  if (!pid) {
    execl(argv[0], argv[0], file.c_str(), a.descriptor.c_str(),
          static_cast<char*>(nullptr));
    _exit(2);
  }
  int status = 0;
  check(waitpid(pid, &status, 0) == pid && status == 0);
  auto fresh = SyntheticIndex::fixture(file, a.descriptor, rows);
  check(fresh->startup().builds == 0 && fresh->startup().partitions == 0);
  for (auto pose : {camera_a, identity_rotation})
    for (double r : {0., .01, .3, 2.}) {
      auto get = [&](auto sky) {
        Scratch scratch(200);
        Statistics stats;
        std::vector<Id> ids;
        check(sky->visit(pose, {1, 0, 0}, r, scratch, stats, [&](auto& s) {
          ids.push_back(s.id);
          return true;
        }));
        return ids;
      };
      check(get(fresh) == get(tree));
    }
  auto reader = [&] {
    Scratch scratch(200);
    Statistics stats;
    check(!fresh->visit(camera_a, {0, 0, 1}, 2., scratch, stats,
                        [](auto&) { return false; }));
    check(fresh->visit(camera_a, {0, 0, 1}, 2., scratch, stats,
                       [](auto&) { return true; }));
  };
  auto future = std::async(std::launch::async, reader);
  reader();
  future.get();
  auto doc = read_bytes(file), data = read_bytes(root / "a/tree.bin");
  for (int mode = 0; mode < 6; ++mode) {
    auto corrupt = data;
    if (mode == 0)
      corrupt[3] = '0';
    if (mode == 1)
      corrupt.replace(144, 4, data.substr(148, 4));
    if (mode == 2)
      corrupt.replace(144, 4, 4, char(255));
    if (mode == 3)
      std::swap_ranges(corrupt.begin() + 144, corrupt.begin() + 148,
                       corrupt.end() - 4);
    if (mode == 4)
      corrupt[12] = 15;
    if (mode == 5)
      corrupt[16] = 'x';
    auto changed = doc;
    changed.replace(doc.find(a.tree), 64, hash(corrupt));
    std::ofstream(file) << changed;
    std::ofstream(root / "a/tree.bin", std::ios::binary) << corrupt;
    reject([&] { SyntheticIndex::fixture(file, hash(changed), rows); });
  }
  std::ofstream(file) << doc;
  fs::resize_file(root / "a/tree.bin", 42);
  reject([&] { SyntheticIndex::fixture(file, a.descriptor, rows); });
  fs::remove_all(root);
}
