// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"

#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <sys/file.h>
#include <unistd.h>
#include <utility>

#ifdef SPECTRE_SCREEN_CHECKPOINT
#include <openssl/evp.h>
#endif

#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "Utilities/Serialization/Serialize.hpp"

namespace screen_tiles::checkpoint {
namespace {
namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
void require(bool ok, const char* reason) {
  if (!ok)
    throw std::runtime_error(std::string("Centers checkpoint: ") + reason);
}

// Installed once by Start before any Prepare message. No live tile pointers.
std::unique_ptr<const Centers> session;
std::atomic<const Centers*> active{nullptr};

class Digest {
 public:
#ifdef SPECTRE_SCREEN_CHECKPOINT
  Digest() {
    require(ctx_ && EVP_DigestInit_ex(ctx_.get(), EVP_sha256(), nullptr) == 1,
            "SHA-256 initialization failed");
  }
  void add(const void* bytes, size_t n) {
    require(EVP_DigestUpdate(ctx_.get(), bytes, n) == 1, "SHA-256 failed");
  }
  std::string finish() {
    unsigned char hash[32];
    require(EVP_DigestFinal_ex(ctx_.get(), hash, nullptr) == 1,
            "SHA-256 failed");
    std::string text;
    for (auto b : hash) {
      const char* hex = "0123456789abcdef";
      text += hex[b >> 4];
      text += hex[b & 15];
    }
    return text;
  }

 private:
  std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> ctx_{EVP_MD_CTX_new(),
                                                               EVP_MD_CTX_free};
#else
  Digest() { throw std::runtime_error("Rebuild with OpenSSL for checkpoints"); }
  void add(const void*, size_t) {}
  std::string finish() { return {}; }
#endif
};

std::string hash_file(const fs::path& name) {
  std::ifstream in(name, std::ios::binary);
  std::array<char, 32768> buffer{};
  Digest digest;
  while (in) {
    in.read(buffer.data(), buffer.size());
    digest.add(buffer.data(), static_cast<size_t>(in.gcount()));
  }
  require(in.eof() && !in.bad(), "cannot hash file");
  return digest.finish();
}

void sync_directory(const fs::path& dir) {
  int fd = ::open(dir.c_str(), O_RDONLY | O_DIRECTORY);
  require(fd >= 0, "cannot open directory");
  bool ok = ::fsync(fd) == 0;
  require(::close(fd) == 0 && ok, "directory sync failed");
}

class Output {
 public:
  explicit Output(const fs::path& path)
      : file_(std::fopen(path.c_str(), "wbx"), std::fclose) {
    require(bool(file_), "exclusive create failed");
  }
  void write(const void* data, size_t n) {
    require(std::fwrite(data, 1, n, file_.get()) == n, "short write");
  }
  void close() {
    require(std::fflush(file_.get()) == 0 && ::fsync(fileno(file_.get())) == 0,
            "file sync failed");
    require(std::fclose(file_.release()) == 0, "close failed");
  }

 private:
  std::unique_ptr<FILE, int (*)(FILE*)> file_;
};

void match(std::istream& in, const std::string& expected) {
  for (char ch : expected)
    require(in.get() == ch, "wrong identity, stage, layout or checksum");
}
void end(std::istream& in) {
  require(in.peek() == EOF && in.eof() && !in.bad(),
          "trailing or unreadable data");
}
void verify(const fs::path& path, const std::string& expected) {
  require(fs::is_regular_file(fs::symlink_status(path)), "missing manifest");
  std::ifstream in(path, std::ios::binary);
  match(in, expected);
  end(in);
}
using Row = std::array<uint64_t, 25>;
void validate(const Row& row, size_t expected) {
  require(row[0] == expected && row[2] == 1,
          "wrong center ID or attempt count");
  for (size_t i : {4ul, 5ul, 24ul}) {
    double x = std::bit_cast<double>(row[i]);
    require(x >= 0 && x <= (i == 24 ? 11 : 3) && std::floor(x) == x,
            "invalid terminal or derivative class");
  }
}
}  // namespace

const Centers* current() { return active.load(); }

void initialize(const Config& c, size_t workers, const Ids& reserved) try {
  const char* stop = std::getenv("SPECTRE_SCREEN_STOP_AFTER_CENTERS");
  const char* restart = std::getenv("SPECTRE_SCREEN_RESTART_CENTERS");
  if (!stop && !restart)
    return;
  require(!session && !(stop && restart), "conflicting controls");
  // Linux multicore v1 binds the actual file supplied to the main parser.
  std::ifstream args("/proc/self/cmdline", std::ios::binary);
  std::string arg, input;
  while (std::getline(args, arg, '\0')) {
    if (arg == "--input-file") {
      require(input.empty() && bool(std::getline(args, input, '\0')),
              "expected one --input-file PATH");
    }
  }
  require(!input.empty(), "requires --input-file PATH on Linux");
  std::string epoch;
  require(bool(std::ifstream("/proc/sys/kernel/random/uuid") >> epoch),
          "missing execution identity");
  std::printf("CENTERS_EXECUTION,%s,%d\n", epoch.c_str(), getpid());
  session = std::make_unique<Centers>(
      stop ? stop : restart, restart != nullptr, c, workers, reserved,
      hash_file("/proc/self/exe"), hash_file(input));
  // Process-lifetime lease, released by the kernel even after a hard kill.
  if (restart) {
    static const int lease = ::open(restart, O_RDONLY | O_DIRECTORY);
    require(lease >= 0 && ::flock(lease, LOCK_EX | LOCK_NB) == 0,
            "snapshot already in use");
  }
  active.store(session.get());
} catch (const std::exception& error) {
  // Print before the active quiescence watchdog reports the failed start.
  std::fprintf(stderr, "CENTERS_REJECTED,%s\n", error.what());
  throw;
}

Centers::Centers(const fs::path& directory, bool restart, const Config& config,
                 size_t workers, const Ids& reserved,
                 const std::string& executable_hash,
                 const std::string& input_hash)
    : root_(fs::absolute(directory)),
      restart_(restart),
      config_(config),
      owners_(config.placement(workers, reserved)) {
  auto start = Clock::now();
  const auto& s = config.snapshot;
  require(!directory.empty() && config.upcoming.empty() && config.frames == 1 &&
              s.frame && s.image && s.operation == Operation::Render &&
              s.frame->margin && s.frame->horizontal > 0 && s.compact &&
              !s.region && !s.recover && !s.retention.mask() &&
              s.image->slots == 1 && config.side == 32 &&
              config.policy == StencilPolicy::Regenerate &&
              std::endian::native == std::endian::little,
          "requires a single Margin Render, Regenerate, side 32, one writer");
  auto images = fs::weakly_canonical(fs::absolute(s.image->directory));
  auto root = fs::weakly_canonical(root_);
  auto separate = [](const auto& a, const auto& b) {
    auto rel = a.lexically_relative(b);
    return !rel.empty() && *rel.begin() == "..";
  };
  require(separate(images, root) && separate(root, images),
          "use a separate checkpoint directory");
  auto bytes = serialize(config);
  Digest digest;
  digest.add(bytes.data(), bytes.size());
  std::ostringstream id;
  id << "ScreenTiles 1 Centers LE64 25\n"
     << executable_hash << '\n'
     << input_hash << '\n'
     << digest.finish() << '\n'
     << config.generation << ' ' << s.image->frame << ' ' << config.width << ' '
     << config.height << ' ' << config.side << ' ' << workers << ' '
     << owners_.size() << ' ' << s.frame->centers() << '\n';
  identity_ = id.str();
  if (restart_) {
    require(fs::is_directory(fs::symlink_status(root_)), "missing snapshot");
    auto expected = manifest(&digests_);
    verify(root_ / "manifest", expected);
    std::printf("CENTERS_VERIFIED,%zu,%.9f\n", owners_.size(), elapsed(start));
  } else {
    require(fs::create_directory(root_), "checkpoint directory already exists");
    sync_directory(root_.parent_path());
  }
}

fs::path Centers::shard(size_t tile) const {
  return root_ / ("owner-" + std::to_string(tile));
}
std::string Centers::header(size_t tile) const {
  return identity_ + std::to_string(tile) + " " +
         std::to_string(owners_.at(tile)) + " " +
         std::to_string(config_.layout().owned(tile).size()) + "\n";
}

void Centers::save(const TileState& state, size_t tile, size_t pe) const {
  auto start = config_.snapshot.quiet ? Clock::time_point{} : Clock::now();
  require(!restart_ && owners_.at(tile) == pe && state.live && !state.work &&
              state.next == Kind::Publish &&
              state.generation == config_.generation,
          "owner not at Centers join");
  const auto& a = *state.live;
  const auto keys = config_.layout().owned(tile);
  require(a.records.size() == keys.size() && a.pending.empty() && !a.cursor &&
              a.served.empty() && !a.mask && !a.completed_centers,
          "incomplete owner");
  Output out(shard(tile));
  Digest digest;
  const auto prefix = header(tile);
  out.write(prefix.data(), prefix.size());
  digest.add(prefix.data(), prefix.size());
  for (auto key : keys) {
    const auto& r = a.records.at(key);
    require(r.state == Record::State::Complete && r.remaining.empty() &&
                r.fields.size() == 21,
            "unfinished center");
    Row row{key, r.work.queries, r.work.attempts, r.work.probes};
    std::memcpy(row.data() + 4, r.fields.data(), 21 * sizeof(double));
    validate(row, key);
    out.write(row.data(), sizeof(row));
    digest.add(row.data(), sizeof(row));
  }
  const auto hash = digest.finish();
  out.write(hash.data(), hash.size());
  out.close();
  if (!config_.snapshot.quiet)
    std::printf("CENTERS_SAVED,%zu,%zu,%zu,%zu,%.9f,%s\n", tile, pe,
                keys.size(), fs::file_size(shard(tile)), elapsed(start),
                hash.c_str());
}

std::string Centers::inspect(size_t tile, LiveFrame* target) const {
  const auto name = shard(tile);
  require(fs::is_regular_file(fs::symlink_status(name)), "missing shard");
  std::ifstream in(name, std::ios::binary);
  auto prefix = header(tile);
  match(in, prefix);
  Digest digest;
  digest.add(prefix.data(), prefix.size());
  for (auto key : config_.layout().owned(tile)) {
    Row row{};
    require(bool(in.read(reinterpret_cast<char*>(row.data()), sizeof(row))),
            "truncated center");
    validate(row, key);
    digest.add(row.data(), sizeof(row));
    if (target) {
      std::vector<double> fields(21);
      std::memcpy(fields.data(), row.data() + 4, 21 * sizeof(double));
      auto& r = target->records[key];
      r.begin();
      r.commit(std::move(fields), {row[1], row[2], row[3]});
    }
  }
  auto hash = digest.finish();
  match(in, hash);
  end(in);
  return hash;
}

void Centers::restore(TileState& state, size_t tile, size_t pe) const {
  auto start = config_.snapshot.quiet ? Clock::time_point{} : Clock::now();
  require(restart_ && owners_.at(tile) == pe && state.live && !state.work &&
              state.generation == config_.generation &&
              state.next == Kind::Centers && state.live->records.empty() &&
              !state.live->cursor && state.live->pending.empty() &&
              !state.live->completed_centers && state.live->served.empty() &&
              !state.live->mask,
          "stale restore");
  auto hash = inspect(tile, state.live.get());
  require(hash == digests_.at(tile), "shard changed after verification");
  Digest installed;
  const auto prefix = header(tile);
  installed.add(prefix.data(), prefix.size());
  for (auto id : config_.layout().owned(tile)) {
    const auto& r = state.live->records.at(id);
    Row row{id, r.work.queries, r.work.attempts, r.work.probes};
    installed.add(row.data(), 4 * sizeof(uint64_t));
    installed.add(r.fields.data(), 21 * sizeof(double));
  }
  require(installed.finish() == hash, "restored payload mismatch");
  state.next = Kind::Publish;
  if (!config_.snapshot.quiet)
    std::printf("CENTERS_RESTORED,%zu,%zu,%zu,%.9f,%s\n", tile, pe,
                state.live->records.size(), elapsed(start), hash.c_str());
}

std::string Centers::manifest(std::vector<std::string>* hashes) const {
  std::string result = identity_;
  for (size_t i = 0; i < owners_.size(); ++i) {
    auto hash = inspect(i, nullptr);
    result += header(i).substr(identity_.size()) + hash + "\n";
    if (hashes)
      hashes->push_back(std::move(hash));
  }
  return result;
}

void Centers::publish(const Controller& controller) const {
  auto start = Clock::now();
  require(!restart_ && controller.stage == Kind::Centers &&
              controller.generation == config_.generation &&
              controller.owners == owners_ &&
              controller.completed == owners_.size() && !controller.output &&
              controller.pending.empty() && !controller.committed &&
              !controller.published &&
              controller.seen == Ids(owners_.size(), 1) &&
              controller.slots == Ids(controller.slots.size(), owners_.size()),
          "Centers barrier not drained");
  auto expected = manifest(nullptr);
  auto tmp = root_ / "pending";
  Output out(tmp);
  out.write(expected.data(), expected.size());
  out.close();
  verify(tmp, expected);
  sync_directory(root_);
  fs::create_hard_link(tmp, root_ / "manifest");
  fs::remove(tmp);
  sync_directory(root_);
  verify(root_ / "manifest", expected);
  std::printf("CENTERS_COMMITTED,%zu,%.9f,%s\n", owners_.size(), elapsed(start),
              root_.c_str());
}
}  // namespace screen_tiles::checkpoint
