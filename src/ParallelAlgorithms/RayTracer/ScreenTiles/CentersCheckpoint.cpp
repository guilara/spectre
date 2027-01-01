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
#include <limits>
#include <memory>
#include <optional>
#ifdef __linux__
#include <link.h>
#endif
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <sys/file.h>
#include <unistd.h>
#include <utility>

#ifdef SPECTRE_SCREEN_CHECKPOINT
#include <openssl/evp.h>
#endif

#include "Options/ParseOptions.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "Utilities/Serialization/Serialize.hpp"
#include "Utilities/System/ParallelInfo.hpp"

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
std::unique_ptr<Centers> session;
std::optional<Deadline> deadline;
std::atomic<bool> resumable{false};
std::string recovery = "None";
std::string destination;
double previous = 0.;
void report(const char* event, const char* reason) {
  const double now = sys::wall_time();
  std::printf("DEADLINE,%s,%s,%s,%.9f,%.9f,%.9f,%.9f,%s\n", event,
              recovery.c_str(), reason, now, deadline->remaining(now),
              deadline->reserve(), now - previous, destination.c_str());
  previous = now;
  std::fflush(stdout);
}
std::atomic<Centers*> active{nullptr};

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

std::string runtime_hash() {
  Digest digest;
#ifdef __linux__
  std::vector<std::string> paths;
  dl_iterate_phdr(
      [](dl_phdr_info* info, size_t, void* data) {
        if (info->dlpi_name[0] != 0 &&
            !std::string_view(info->dlpi_name).starts_with("linux-vdso"))
          static_cast<std::vector<std::string>*>(data)->emplace_back(
              info->dlpi_name);
        return 0;
      },
      &paths);
  for (const auto& path : paths) {
    const auto hash = hash_file(path);
    digest.add(hash.data(), hash.size());
  }
#endif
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

namespace {
struct WallclockHours {
  using type = double;
  static constexpr Options::String help{
      "Remaining invocation budget in hours."};
};
struct ReserveSeconds {
  using type = double;
  static constexpr Options::String help{"Drain, exit and uncertainty."};
};
struct CentersSeconds {
  using type = double;
  static constexpr Options::String help{
      "Prepare and integrate or restore centers."};
};
struct ParentSeconds {
  using type = double;
  static constexpr Options::String help{"Write and verify the Centers parent."};
};
struct SelectionSeconds {
  using type = double;
  static constexpr Options::String help{"Rebuild and select ordinary keys."};
};
struct RaysSeconds {
  using type = double;
  static constexpr Options::String help{
      "Integrate or restore ordinary answers."};
};
struct ChildSeconds {
  using type = double;
  static constexpr Options::String help{"Write and verify the Rays child."};
};
struct ImageSeconds {
  using type = double;
  static constexpr Options::String help{"Correct, close and verify the image."};
};
}  // namespace

Deadline::Seconds Deadline::parse(const std::string& yaml) {
  Options::Parser<
      tmpl::list<WallclockHours, ReserveSeconds, CentersSeconds, ParentSeconds,
                 SelectionSeconds, RaysSeconds, ChildSeconds, ImageSeconds>>
      options{"ScreenTiles invocation deadline"};
  options.parse(yaml);
  const double hours = options.get<WallclockHours>();
  if (!std::isfinite(hours) || hours <= 0. || hours > 4294967295. / 3600.)
    throw std::invalid_argument("Invalid WallclockHours");
  return {hours * 3600.,
          options.get<ReserveSeconds>(),
          options.get<CentersSeconds>(),
          options.get<ParentSeconds>(),
          options.get<SelectionSeconds>(),
          options.get<RaysSeconds>(),
          options.get<ChildSeconds>(),
          options.get<ImageSeconds>()};
}

Centers* current() { return active.load(); }

namespace {
class Lease {
 public:
  explicit Lease(const fs::path& path)
      : fd_(::open(path.c_str(),
                   O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC)) {
    if (fd_ < 0 || ::flock(fd_, LOCK_EX | LOCK_NB) != 0) {
      if (fd_ >= 0)
        ::close(fd_);
      throw std::runtime_error("Directory busy or inaccessible: " +
                               path.string());
    }
  }
  Lease(const Lease&) = delete;
  Lease& operator=(const Lease&) = delete;
  ~Lease() { ::close(fd_); }

 private:
  int fd_;
};

std::string input_path(bool inspecting) {
  // Linux multicore v1 binds the actual file supplied to the main parser.
  std::ifstream args("/proc/self/cmdline", std::ios::binary);
  std::string arg, input;
  bool check = false;
  while (std::getline(args, arg, '\0')) {
    require(!deadline || arg != "+useAbsoluteTime",
            "deadline requires elapsed Charm wall time");
    check |= arg == "--check-options";
    if (arg == "--input-file") {
      require(input.empty() && bool(std::getline(args, input, '\0')),
              "expected one --input-file PATH");
    }
  }
  require(!input.empty(), "requires --input-file PATH on Linux");
  require(!inspecting || check, "inspection requires --check-options");
  return input;
}

std::optional<image::Plan> prior_image(const Config& c, const fs::path& prior) {
  require(c.snapshot.image && c.snapshot.frame && c.frames == 1 &&
              c.upcoming.empty() && c.snapshot.operation == Operation::Render,
          "recovery requires one physical still");
  const auto& settings = *c.snapshot.image;
  const auto root = prior / settings.directory;
  require(!fs::is_symlink(root), "symlink image root");
  const auto path = image::published_path(root, image_identity(settings));
  if (!path)
    return std::nullopt;
  auto actual = image::read(*path);
  auto expected = image_plan(c, actual.image.choices);
  size_t selected = 0;
  for (auto byte : actual.image.choices)
    selected += static_cast<size_t>(std::popcount(byte));
  require(selected == c.direct.limit(c.keys()) &&
              image::same_plan(expected, actual),
          "conflicting prior frame plan or selection");
  std::printf("RECOVERY_IMAGE,%s\n", path->c_str());
  return actual;
}
}  // namespace

void inspect_recovery(const Config& c) {
  const char* directory = std::getenv("SPECTRE_SCREEN_INSPECT");
  if (!directory)
    return;
  const char* prior = std::getenv("SPECTRE_SCREEN_PRIOR");
  require(prior && *prior && *directory &&
              !std::getenv("SPECTRE_SCREEN_DEADLINE") &&
              !std::getenv("SPECTRE_SCREEN_CHECKPOINT") &&
              !std::getenv("SPECTRE_SCREEN_RESTART_CENTERS") &&
              !std::getenv("SPECTRE_SCREEN_RESTART_RAYS") &&
              !std::getenv("SPECTRE_SCREEN_STOP_AFTER_CENTERS") &&
              !std::getenv("SPECTRE_SCREEN_STOP_AFTER_RAYS"),
          "inspect with PRIOR alone");
  const auto input = input_path(true);
  const Lease previous(prior);
  const auto image = prior_image(c, prior);
  const fs::path root(directory);
  const Lease snapshot(root);
  const auto present = [&](const char* name) {
    return fs::exists(fs::symlink_status(root / name));
  };
  const char* stage = "None";
  if (present("manifest")) {
    const auto exe = hash_file("/proc/self/exe");
    const auto deck = hash_file(input);
    const auto runtime = runtime_hash();
    const auto workers = static_cast<size_t>(sys::number_of_procs());
    Centers parent(root, true, c, workers, {}, exe, deck, false, runtime);
    stage = "Centers";
    if (present("rays-manifest")) {
      try {
        Centers child(root, true, c, workers, {}, exe, deck, true, runtime);
        if (image)
          child.check_choices(image->image.choices);
        stage = "Rays";
      } catch (...) {
        std::fprintf(stderr, "RECOVERY_REJECTED,Rays,parent_verified\n");
        throw;
      }
    }
  } else {
    require(!present("rays-manifest"), "orphan Rays child");
  }
  std::printf("RECOVERY,%s,%s\n", image ? "Complete" : "Unpublished", stage);
}

void initialize(const Config& c, size_t workers, const Ids& reserved) try {
  require(!std::getenv("SPECTRE_SCREEN_INSPECT"),
          "use --check-options for inspection");
  const char* prior = std::getenv("SPECTRE_SCREEN_PRIOR");
  const char* stop = std::getenv("SPECTRE_SCREEN_STOP_AFTER_CENTERS");
  const char* restart = std::getenv("SPECTRE_SCREEN_RESTART_CENTERS");
  const auto* save_rays = std::getenv("SPECTRE_SCREEN_STOP_AFTER_RAYS");
  const auto* read_rays = std::getenv("SPECTRE_SCREEN_RESTART_RAYS");
  const int count = int(stop != nullptr) + int(restart != nullptr) +
                    int(save_rays != nullptr) + int(read_rays != nullptr);
  const char* spec = std::getenv("SPECTRE_SCREEN_DEADLINE");
  const char* fresh = std::getenv("SPECTRE_SCREEN_CHECKPOINT");
  require(!prior || restart || read_rays || fresh,
          "prior run requires a restart or fresh timed checkpoint");
  if (spec || fresh) {
    require(
        spec && !stop && !save_rays && count + int(fresh != nullptr) == 1,
        "deadline requires one checkpoint or restart path and no manual stop");
    deadline.emplace(Deadline::parse(spec),
                     fresh       ? Deadline::Source::Fresh
                     : read_rays ? Deadline::Source::Rays
                                 : Deadline::Source::Centers,
                     c.generation);
    stop = fresh;
  } else if (!count)
    return;
  require(!session && (deadline || count == 1), "conflicting controls");
  if (save_rays)
    stop = save_rays;
  if (read_rays)
    restart = read_rays;
  require(*(stop ? stop : restart) != 0, "empty checkpoint path");
  const auto input = input_path(false);
  static const Lease work(".");
  if (prior) {
    static const Lease previous(prior);
    require(!prior_image(c, prior), "prior frame already published");
  }
  if (restart) {
    static const Lease snapshot(restart);
  }
  std::string epoch;
  require(bool(std::ifstream("/proc/sys/kernel/random/uuid") >> epoch),
          "missing execution identity");
  std::printf("CENTERS_EXECUTION,%s,%d\n", epoch.c_str(), getpid());
  session = std::make_unique<Centers>(
      stop ? stop : restart, restart != nullptr, c, workers, reserved,
      hash_file("/proc/self/exe"), hash_file(input),
      fresh || save_rays || read_rays, runtime_hash());
  if (!restart) {
    static const Lease snapshot(stop);
  }
  if (deadline) {
    destination = fs::absolute(stop ? stop : restart).string();
    if (restart)
      recovery = read_rays ? "Rays" : "Centers";
    const auto action =
        deadline->decide(Deadline::Gate::Start, c.generation, sys::wall_time());
    if (action != Deadline::Action::Proceed) {
      report("FAILED", restart ? "no_progress" : "insufficient_start");
      throw std::runtime_error(
          "Insufficient budget. Increase remaining seconds before retrying.");
    }
    if (restart && !read_rays)
      session->prepare_child();
    report("START", "admitted");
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
                 const std::string& input_hash, bool rays,
                 const std::string& runtime)
    : root_(fs::absolute(directory)),
      restart_(restart),
      restore_child_(restart && rays),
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
  digest.add(runtime.data(), runtime.size());
  if (rays) {
    require(!owners_.empty() &&
                s.frame->centers() <= std::numeric_limits<size_t>::max() / 9,
            "invalid Rays population");
    proofs_.resize(owners_.size());
  }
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
    if (rays) {
      parent_ = hash_file(root_ / "manifest");
      verify_rays();
    }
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

namespace {
void commit_manifest(const fs::path& root, const char* file,
                     const std::string& expected) {
  auto tmp = root / (std::string(file) + ".pending");
  Output out(tmp);
  out.write(expected.data(), expected.size());
  out.close();
  verify(tmp, expected);
  sync_directory(root);
  fs::create_hard_link(tmp, root / file);
  fs::remove(tmp);
  sync_directory(root);
  verify(root / file, expected);
}
}  // namespace

void Centers::publish(const Controller& controller) {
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
  commit_manifest(root_, "manifest", expected);
  if (rays())
    parent_ = hash_file(root_ / "manifest");
  std::printf("CENTERS_COMMITTED,%zu,%.9f,%s\n", owners_.size(), elapsed(start),
              root_.c_str());
}

namespace {
using RayRow = std::array<uint64_t, 9>;
std::string mask_hash(const std::vector<uint8_t>& bytes) {
  Digest digest;
  digest.add(bytes.data(), bytes.size());
  return digest.finish();
}
std::string child_prefix(const std::string& parent) {
  require(parent.size() == 64, "uncommitted parent");
  return "ScreenTiles 1 Rays LE64 9\n" + parent + "\n";
}
std::string receipt(size_t tile, size_t pe, size_t count,
                    const std::string& checksum) {
  return std::to_string(tile) + " " + std::to_string(pe) + " " +
         std::to_string(count) + " " + checksum + "\n";
}

template <class Visit>
void selected_ids(const OwnerMask& mask, size_t population, Visit visit) {
  for (size_t i = 0; i < mask.bytes().size(); ++i)
    for (size_t bit = 0; bit < 8; ++bit)
      if ((mask.bytes()[i] >> bit) & 1)
        visit(population + 8 * mask.center_at(i) + bit);
}

void validate_ray(const RayRow& row, size_t id) {
  require(row[0] == id && row[2] == 1, "wrong ordinary ID or attempt");
  const double assessment = std::bit_cast<double>(row[4]);
  const double stop = std::bit_cast<double>(row[5]);
  require(assessment >= 0 && assessment <= 3 &&
              assessment == std::floor(assessment) && stop >= 0 && stop <= 11 &&
              stop == std::floor(stop) && (assessment == 0) == (stop == 0),
          "invalid ordinary terminal");
  double norm = 0;
  for (size_t i = 6; i < row.size(); ++i) {
    const double x = std::bit_cast<double>(row[i]);
    norm += x * x;
  }
  require(assessment == 0 ? std::abs(norm - 1) < 1.e-9 : norm == 0,
          "invalid ordinary sky");
}

RayRow encode_ray(const Record& r, size_t id) {
  require(r.state == Record::State::Complete && r.fields.size() == 5 &&
              r.remaining.empty(),
          "unfinished ordinary ray");
  RayRow row{id, r.work.queries, r.work.attempts, r.work.probes};
  std::memcpy(row.data() + 4, r.fields.data(), 5 * sizeof(double));
  validate_ray(row, id);
  return row;
}
}  // namespace

std::string Centers::ray_header(size_t tile) const {
  return child_prefix(parent_) + header(tile).substr(identity_.size());
}

void Centers::prepare_child() {
  require(restart_ && !rays() && !owners_.empty(), "invalid parent");
  // Do not integrate into a namespace with an existing or partial child.
  const auto vacant = [&](const fs::path& path) {
    require(!fs::exists(fs::symlink_status(root_ / path)),
            "existing Rays data. Inspect the child before restarting");
  };
  vacant("rays-manifest");
  vacant("rays-manifest.pending");
  for (size_t i = 0; i < owners_.size(); ++i)
    vacant("ray-" + std::to_string(i));
  parent_ = hash_file(root_ / "manifest");
  proofs_.resize(owners_.size());
}

void Centers::bind_selection(size_t tile, const Round& round,
                             std::span<const Score> scores,
                             const OwnerMask& mask) {
  auto& proof = proofs_.at(tile);
  const auto owned = config_.layout().owned(tile);
  require(!proof.bound && !parent_.empty() && round.frame == config_.frame &&
              round.generation == config_.generation &&
              round.population == config_.keys() &&
              round.target == config_.direct.limit(round.population) &&
              round.digit == round.prefix.size() &&
              mask.bytes().size() == owned.size() &&
              scores.size() == 8 * owned.size(),
          "stale selection");
  OwnerMask::Bytes eligible(owned.size());
  for (size_t i = 0; i < scores.size(); ++i) {
    const auto q = 8 * owned[i / 8] + i % 8;
    const bool present = scores[i].influence > 0;
    if (present)
      eligible[i / 8] |= static_cast<uint8_t>(1U << (i % 8));
    const bool selected = present && round.target &&
                          (round.target == round.population ||
                           priority(scores[i], q) <= round.prefix);
    require(mask.selected(q) == selected, "incorrect cutoff decision");
  }
  const std::string cutoff(round.prefix.begin(), round.prefix.end());
  auto selection = cutoff + mask_hash(eligible);
  auto hash = mask_hash(mask.bytes());
  if (restore_child_) {
    require(selection == proof.selection && hash == proof.mask_hash,
            "changed ordinary selection");
  } else {
    proof.selection = std::move(selection);
    proof.mask_hash = std::move(hash);
    proof.count = mask.count();
  }
  proof.bound = true;
}

void Centers::save_rays(const TileState& state, size_t tile, size_t pe) {
  auto start = config_.snapshot.quiet ? Clock::time_point{} : Clock::now();
  auto& proof = proofs_.at(tile);
  require(!restore_child_ && proof.bound && owners_.at(tile) == pe &&
              state.generation == config_.generation &&
              state.next == Kind::Correct && state.live && state.live->mask &&
              state.live->pending.empty() && !state.live->cursor &&
              state.live->completed_centers ==
                  config_.layout().owned(tile).size() &&
              state.live->records.size() == proof.count &&
              mask_hash(state.live->mask->bytes()) == proof.mask_hash,
          "owner not at Rays join");
  const auto path = root_ / ("ray-" + std::to_string(tile));
  Output out(path);
  Digest digest;
  const auto write = [&](const void* data, size_t size) {
    out.write(data, size);
    digest.add(data, size);
  };
  const auto prefix = ray_header(tile) + proof.selection;
  write(prefix.data(), prefix.size());
  const auto& mask = *state.live->mask;
  write(mask.bytes().data(), mask.bytes().size());
  selected_ids(mask, config_.layout().cells(), [&](size_t id) {
    auto row = encode_ray(state.live->records.at(id), id);
    write(row.data(), sizeof(row));
  });
  const auto checksum = digest.finish();
  out.write(checksum.data(), checksum.size());
  out.close();
  proof.checksum = checksum;
  if (!config_.snapshot.quiet)
    std::printf("RAYS_SAVED,%zu,%zu,%zu,%zu,%.9f,%s\n", tile, pe, proof.count,
                fs::file_size(path), elapsed(start), checksum.c_str());
}

Centers::Proof Centers::read_rays(size_t tile, LiveFrame* target,
                                  std::vector<uint8_t>* choices) const {
  const auto path = root_ / ("ray-" + std::to_string(tile));
  require(fs::is_regular_file(fs::symlink_status(path)), "missing Rays shard");
  std::ifstream in(path, std::ios::binary);
  Digest digest;
  const auto prefix = ray_header(tile);
  match(in, prefix);
  digest.add(prefix.data(), prefix.size());
  const auto read = [&](void* data, size_t size) {
    require(bool(in.read(static_cast<char*>(data),
                         static_cast<std::streamsize>(size))),
            "truncated Rays shard");
    digest.add(data, size);
  };
  Proof result;
  result.selection.resize(Priority{}.size() + 64);
  read(result.selection.data(), result.selection.size());
  const auto layout = config_.layout();
  OwnerMask::Bytes bytes(OwnerMask::payload_size(layout, tile));
  read(bytes.data(), bytes.size());
  result.mask_hash = mask_hash(bytes);
  OwnerMask mask(layout, tile, std::move(bytes));
  if (choices)
    for (size_t i = 0; i < mask.bytes().size(); ++i)
      choices->at(mask.center_at(i)) = mask.bytes()[i];
  result.count = mask.count();
  if (target)
    require(result.selection == proofs_.at(tile).selection &&
                target->mask->bytes() == mask.bytes(),
            "changed Rays proof");
  selected_ids(mask, layout.cells(), [&](size_t id) {
    RayRow row{};
    read(row.data(), sizeof(row));
    validate_ray(row, id);
    if (target) {
      std::vector<double> fields(5);
      std::memcpy(fields.data(), row.data() + 4, 5 * sizeof(double));
      auto& record = target->records[id];
      record.begin();
      record.commit(std::move(fields), {row[1], row[2], row[3]});
      require(encode_ray(record, id) == row, "ordinary restore mismatch");
    }
  });
  result.checksum = digest.finish();
  match(in, result.checksum);
  end(in);
  return result;
}

void Centers::verify_rays() {
  const auto start = Clock::now();
  const auto path = root_ / "rays-manifest";
  require(fs::is_regular_file(fs::symlink_status(path)),
          "missing Rays manifest");
  std::ifstream in(path, std::ios::binary);
  match(in, child_prefix(parent_));
  std::vector<uint8_t> choices(config_.layout().cells());
  size_t remaining = config_.direct.limit(config_.keys());
  for (size_t tile = 0; tile < owners_.size(); ++tile) {
    auto& proof = proofs_[tile];
    proof = read_rays(tile, nullptr, &choices);
    require(proof.count <= remaining, "excess ordinary records");
    remaining -= proof.count;
    match(in, receipt(tile, owners_[tile], proof.count, proof.checksum));
  }
  choices_.resize(64);
  require(!remaining && bool(in.read(choices_.data(), 64)),
          "incomplete Rays manifest");
  match(in, "\n");
  end(in);
  check_choices(choices);
  std::printf("RAYS_VERIFIED,%zu,%.9f\n", owners_.size(), elapsed(start));
}

void Centers::check_choices(const std::vector<uint8_t>& choices) const {
  require(mask_hash(choices) == choices_, "changed Choices");
}

void Centers::restore_rays(TileState& state, size_t tile, size_t pe) {
  const auto start =
      config_.snapshot.quiet ? Clock::time_point{} : Clock::now();
  auto& proof = proofs_.at(tile);
  require(restore_child_ && proof.bound && !proof.restored &&
              owners_.at(tile) == pe &&
              state.generation == config_.generation &&
              state.next == Kind::Rays && state.live && state.live->mask &&
              state.live->records.empty() && !state.live->cursor &&
              state.live->pending.empty() &&
              state.live->completed_centers ==
                  config_.layout().owned(tile).size() &&
              mask_hash(state.live->mask->bytes()) == proof.mask_hash,
          "stale Rays restore");
  const auto restored = read_rays(tile, state.live.get());
  require(restored.checksum == proof.checksum &&
              state.live->records.size() == proof.count,
          "changed Rays shard");
  proof.restored = true;
  state.next = Kind::Correct;
  if (!config_.snapshot.quiet)
    std::printf("RAYS_RESTORED,%zu,%zu,%zu,%.9f,%s\n", tile, pe, proof.count,
                elapsed(start), proof.checksum.c_str());
}

void Centers::finish_rays(const Controller& c) const {
  const auto start = Clock::now();
  require(rays() && c.stage == Kind::Rays &&
              c.generation == config_.generation && c.owners == owners_ &&
              c.completed == owners_.size() && !c.output && c.pending.empty() &&
              !c.published && !c.selection &&
              c.seen == Ids(owners_.size(), 1) &&
              c.slots == Ids(c.slots.size(), owners_.size()) &&
              c.committed == config_.direct.limit(config_.keys()) &&
              c.selected_target == c.committed &&
              c.choices.size() == config_.layout().cells(),
          "Rays barrier not drained");
  if (restore_child_) {
    for (const auto& proof : proofs_)
      require(proof.restored, "missing Rays restore");
    check_choices(c.choices);
    std::printf("RAYS_VALIDATED,%zu,%.9f\n", c.committed, elapsed(start));
    return;
  }
  verify(root_ / "manifest", manifest(nullptr));
  require(hash_file(root_ / "manifest") == parent_, "changed parent");
  auto index = child_prefix(parent_);
  size_t remaining = c.committed;
  for (size_t i = 0; i < owners_.size(); ++i) {
    const auto& expected = proofs_[i];
    const auto actual = read_rays(i, nullptr);
    OwnerMask::Bytes local;
    for (auto id : config_.layout().owned(i))
      local.push_back(c.choices.at(id));
    require(expected.bound && actual.checksum == expected.checksum &&
                expected.selection == actual.selection &&
                expected.mask_hash == actual.mask_hash &&
                actual.mask_hash == mask_hash(local) &&
                actual.count <= remaining &&
                actual.selection.substr(0, 25) ==
                    proofs_[0].selection.substr(0, 25),
            "inconsistent Rays proof");
    remaining -= actual.count;
    index += receipt(i, owners_[i], actual.count, actual.checksum);
  }
  require(!remaining, "missing ordinary records");
  commit_manifest(root_, "rays-manifest", index + mask_hash(c.choices) + "\n");
  std::printf("RAYS_COMMITTED,%zu,%.9f,%s\n", c.committed, elapsed(start),
              root_.c_str());
}

bool stop_at(Deadline::Gate gate, const Controller& controller) {
  using Gate = Deadline::Gate;
  using Action = Deadline::Action;
  auto* file = current();
  if (!file)
    return false;
  if (gate == Gate::Centers && !file->restarting()) {
    try {
      file->publish(controller);
    } catch (...) {
      if (deadline)
        report("FAILED", "parent_unverified");
      throw;
    }
    recovery = "Centers";
    if (!file->rays())
      return true;
  }
  if (gate == Gate::Rays && file->restoring_rays())
    file->finish_rays(controller);
  if (!deadline) {
    if (gate == Gate::Rays && file->rays() && !file->restoring_rays()) {
      file->finish_rays(controller);
      return true;
    }
    return false;
  }

  const auto action =
      deadline->decide(gate, controller.generation, sys::wall_time());
  const auto* stage = gate == Gate::Centers    ? "CENTERS"
                      : gate == Gate::Selected ? "SELECTED"
                                               : "RAYS";
  switch (action) {
    case Action::Proceed:
      report(stage, "continue");
      return false;
    case Action::StopCenters:
      report(stage, "stop_parent");
      resumable.store(true);
      return true;
    case Action::StopRays:
      report(stage, "commit_child");
      try {
        file->finish_rays(controller);
      } catch (...) {
        report("FAILED", "child_unverified_ordinary_at_risk");
        throw;
      }
      recovery = "Rays";
      report("COMMITTED", "child_verified");
      resumable.store(true);
      return true;
    case Action::LostRays:
      report("FAILED", "insufficient_child_ordinary_at_risk");
      throw std::runtime_error("Only Centers verified. Ordinary work at risk.");
    case Action::Refuse:
      report("FAILED", "no_progress");
      throw std::runtime_error("Increase remaining budget before restarting.");
    default:
      throw std::logic_error("Unknown deadline decision");
  }
}

void image_published(const fs::path& path) {
  if (deadline) {
    destination = path.string();
    recovery = "Image";
  }
}

bool timed_stop_requested() { return resumable.load(); }

void drained(bool stopped) {
  if (!deadline)
    return;
  if (stopped) {
    report("STOP", "verified");
    return;
  }
  require(recovery == "Image", "missing timed image publication");
  report("COMPLETE", "image_published");
}
}  // namespace screen_tiles::checkpoint
