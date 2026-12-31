// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "TestTrace.hpp"

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "InjectedOwners.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Diagnostics/ScreenProbe.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"
#include "WriterFixture.hpp"

namespace {
using namespace screen_tiles;
namespace fs = std::filesystem;
namespace codec = image::detail;
using capture::Credits;
using capture::Grant;
using capture::Phase;
using codec::File;
using codec::Handle;
using codec::Hash;
using Word = uint64_t;
using Byte = uint8_t;
using Path = fs::path;
constexpr Word frame = writer_fixture::base;
constexpr size_t chunk = 8;
constexpr size_t arena_limit = 35648;  // Fixed private fixture cap.
constexpr Word manufactured = 0x4d4f434b32410001ULL;
constexpr Score tie{true, 1., 1.};

void ensure(bool condition) {
  if (!condition)
    throw std::runtime_error("Incomplete mock companion");
}

// Opt-in, process-local readings for the single synthetic owner comparison.
// HDF5 object IDs are borrowed. Do not close them or change cache settings.
thread_local bool measuring = false;
void memory(const char* point, size_t stage = 0) {
  if (!measuring)
    return;
  size_t rss = 0, hwm = 0, pid = 0;
  auto* status = std::fopen("/proc/self/status", "r");
  ensure(status != nullptr);
  char line[256];
  while (std::fgets(line, sizeof(line), status)) {
    if (std::sscanf(line, "VmRSS: %zu", &rss) == 1)
      continue;
    if (std::sscanf(line, "VmHWM: %zu", &hwm) == 1)
      continue;
    if (std::sscanf(line, "Pid: %zu", &pid) == 1)
      continue;
  }
  ensure(std::fclose(status) == 0 && rss && hwm && pid);
  std::array<hid_t, 8> files{};
  const auto n =
      H5Fget_obj_ids(H5F_OBJ_ALL, H5F_OBJ_FILE, files.size(), files.data());
  const auto datasets = H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_DATASET);
  const auto handles = H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_ALL);
  ensure(n >= 0 && size_t(n) < files.size() && datasets >= 0 && handles >= 0);
  std::printf(
      "MEM point=%s stage=%zu pid=%zu rssKiB=%zu hwmKiB=%zu files=%ld "
      "datasets=%ld handles=%ld\n",
      point, stage, pid, rss, hwm, long(n), long(datasets), long(handles));
  for (size_t j = 0; j < size_t(n); ++j) {
    const auto id = files[j];
    size_t limit = 0, used = 0, slots = 0, bytes = 0;
    int entries = 0, unused = 0;
    double w = 0.;
    std::array<char, 1024> path{};
    ensure(H5Fget_name(id, path.data(), path.size()) >= 0);
    ensure(H5Fget_mdc_size(id, &limit, nullptr, &used, &entries) >= 0);
    Handle props(H5Fget_access_plist(id), H5Pclose);
    ensure(H5Pget_cache(props.get(), &unused, &slots, &bytes, &w) >= 0);
    std::printf(
        "HDF point=%s stage=%zu file=%s metadata=%zu limit=%zu entries=%d "
        "chunkSlots=%zu chunkLimit=%zu\n",
        point, stage, path.data(), used, limit, entries, slots, bytes);
  }
}

void put(Byte* row, Word value) {
  for (size_t i = 0; i < 8; ++i)
    row[i] = static_cast<Byte>(value >> (8 * i));
}
Word get(const Byte* row) {
  Word v = 0;
  for (size_t i = 0; i < 8; ++i)
    v |= Word{row[i]} << (8 * i);
  return v;
}

// A bounded, fixed-shape HDF5 dataset. Never size storage from file input.
struct Data {
  Handle id;
  static hid_t open(hid_t file, const char* name, hid_t type, hsize_t n,
                    bool create) {
    if (create) {
      Handle space(H5Screate_simple(1, &n, nullptr), H5Sclose);
      return H5Dcreate2(file, name, type, space.get(), H5P_DEFAULT, H5P_DEFAULT,
                        H5P_DEFAULT);
    }
    H5L_info_t link{};
    ensure(H5Lexists(file, name, H5P_DEFAULT) > 0 &&
           H5Lget_info(file, name, &link, H5P_DEFAULT) >= 0 &&
           link.type == H5L_TYPE_HARD);
    return H5Dopen2(file, name, H5P_DEFAULT);
  }
  Data(hid_t file, const char* name, hsize_t n, bool create,
       hid_t type = H5T_STD_U8LE)
      : id(open(file, name, type, n, create), H5Dclose) {
    Handle shape(H5Dget_space(id.get()), H5Sclose);
    Handle actual(H5Dget_type(id.get()), H5Tclose);
    Handle props(H5Dget_create_plist(id.get()), H5Pclose);
    hsize_t size = 0, limit = 0;
    ensure(H5Sget_simple_extent_ndims(shape.get()) == 1 &&
           H5Sget_simple_extent_dims(shape.get(), &size, &limit) == 1 &&
           size == n && limit == n && H5Tequal(actual.get(), type) > 0 &&
           H5Pget_layout(props.get()) == H5D_CONTIGUOUS &&
           H5Pget_external_count(props.get()) == 0 &&
           H5Pget_nfilters(props.get()) == 0 &&
           H5Aget_num_attrs(id.get()) == 0);
  }
  void transfer(bool write, hsize_t offset, hsize_t n, void* bytes,
                hid_t type = H5T_NATIVE_UCHAR) {
    Handle disk(H5Dget_space(id.get()), H5Sclose);
    Handle memory(H5Screate_simple(1, &n, nullptr), H5Sclose);
    ensure(H5Sselect_hyperslab(disk.get(), H5S_SELECT_SET, &offset, nullptr, &n,
                               nullptr) >= 0);
    ensure((write ? H5Dwrite(id.get(), type, memory.get(), disk.get(),
                             H5P_DEFAULT, bytes)
                  : H5Dread(id.get(), type, memory.get(), disk.get(),
                            H5P_DEFAULT, bytes)) >= 0);
  }
};

// Inputs and independent geometry oracle, outside the transport buffers.
struct Fixture {
  OwnerMask::Layout owners{18, 11, 7, 90., true};
  std::array<bool, 2640> eligible{}, expected{};
  std::array<std::optional<OwnerMask>, 6> masks{};
  size_t k;
  explicit Fixture(size_t purchases) : k(purchases) {
    for (size_t p = 0; p < 198; ++p)
      for (auto tap : owners.plane()->occurrences(p))
        if (tap.weight > 0.)
          eligible.at(tap.key) = true;
    size_t n = 0;
    for (size_t q = 0; q < 2640; ++q)
      if (eligible[q])
        expected[q] = n++ < k;
    ensure(n == 2312 && owners.plane()->eligible() == n &&
           owners.cells() == 330);
  }
  void choose() {
    if (masks[0])
      return;
    std::array<std::vector<Score>, 6> scores{};
    for (size_t t = 0; t < 6; ++t)
      for (auto p : owners.owned(t))
        for (size_t j = 0; j < 8; ++j)
          scores[t].push_back(eligible[8 * p + j] ? tie : Score{});
    Selection selection(frame, 1, owners.plane()->eligible(), k);
    for (size_t i = 0; !selection.complete; ++i) {
      ensure(i < 26);
      Histogram sum{selection.round};
      for (size_t t = 0; t < 6; ++t)
        sum = Combine{}(sum,
                        scan(selection.round, owners, t, scores[t], masks[t]));
      selection.accept(sum, 6);
    }
    for (size_t q = 0; q < 2640; ++q)
      ensure(selected(q) == expected[q]);
  }
  bool selected(size_t q) const {
    return masks[owners.sample_owner(q)]->selected(q);
  }
  Word decision() const { return 270000 + k; }
  image::Plan plan() const {
    auto p = writer_fixture::fixture(18, 1, 1);
    p.nodes = 1;
    p.owners = {0};
    auto& a = p.image;
    a.width = 18;
    a.height = 11;
    a.visible_keys = 1584;
    a.exterior_keys = 1056;
    a.run = "manufactured";
    a.config = "mock-v1/" + std::to_string(decision());
    a.selection = "tied-v1";
    a.projection = "Margin90-v1";
    a.choices.assign(330, 0);
    for (size_t q = 0; q < 2640; ++q)
      if (selected(q))
        a.choices[q / 8] |= 1U << (q % 8);
    return p;
  }
};

void ordinary(const Path& root, image::Plan p, bool altered = false) {
  image::begin(root, p);
  image::PackWriter writer(root, p, 0);
  auto tile = writer_fixture::pixels(p, 0);
  if (altered)
    tile.means[0] = 1.;
  writer.submit(p.generation, p.attempt, 0, tile);
  auto receipt = writer.finish();
  image::publish(root, p, {receipt});
}
Word stable(image::Plan p) {
  p.attempt = p.generation = 1;
  p.nodes = 1;
  p.side = 18;
  p.owners = {0};
  return codec::identity(p);
}
using Proof = std::array<Word, 3>;
Proof verify_image(const Fixture& f, const Path& root) {
  ensure(fs::is_regular_file(root / "frame.h5"));
  Word digest = 0;
  auto actual =
      image::read(root, [&](const auto&, const auto&, const image::Tile& t) {
        ensure(t.omega.size() == 198);
        digest = codec::checksum(t);
      });
  auto want = f.plan();
  ensure(stable(actual) == stable(want) &&
         digest == codec::checksum(writer_fixture::pixels(want, 0)));
  for (size_t q = 0; q < 2640; ++q)
    ensure(bool(actual.image.choices.at(q / 8) & (1U << (q % 8))) ==
           f.expected[q]);
  File file(root / "frame.h5", false);
  Word manifest = 0;
  Handle attr(H5Aopen_by_name(file.handle.get(), "Provenance",
                              "ManifestChecksum", H5P_DEFAULT, H5P_DEFAULT),
              H5Aclose);
  ensure(H5Aread(attr.get(), H5T_NATIVE_UINT64, &manifest) >= 0);
  return {stable(actual), digest, manifest};
}

struct Stream {
  Phase phase;
  const char* name;
  size_t rows, stride;
  bool active;
};
auto streams(size_t mask, size_t k, size_t centers, size_t positive) {
  return std::array<Stream, 3>{
      {{Phase::Centers, "Centers", centers,
        16UL + (mask & 1 ? 120 : 0) + (mask & 4 ? 136 : 0), bool(mask & 5)},
       {Phase::Priorities, "Priorities", positive, 48, bool(mask & 2)},
       {Phase::Direct, "Direct", k, 152, bool(mask & 4)}}};
}
auto streams(size_t mask, size_t k) { return streams(mask, k, 330, 2312); }
auto schema(const Fixture& f, size_t mask) { return streams(mask, f.k); }
size_t domain(const Fixture&, Phase phase) {
  return phase == Phase::Centers ? 330 : 2640;
}
size_t owner(const Fixture& f, Phase phase, size_t q) {
  return phase == Phase::Centers ? f.owners.owner(q) : f.owners.sample_owner(q);
}
bool wanted(const Fixture& f, Phase phase, size_t q) {
  return phase == Phase::Centers  ? q < 330
         : phase == Phase::Direct ? f.expected[q]
                                  : f.eligible[q];
}

// Manufactured sentinels only. Even keys have an event, no safe state.
// Odd keys have neither. Beam columns are absent every third key.
void produce(Byte* row, size_t mask, Phase phase, size_t q) {
  put(row, frame);
  put(row + 8, q);
  row += 16;
  if (phase == Phase::Priorities) {
    const auto digits = priority(tie, q);
    std::copy(digits.begin(), digits.end(), row);
    std::fill_n(row + 25, 7, 0);
    return;
  }
  if (phase == Phase::Centers && (mask & 1)) {
    for (size_t i = 0; i < 14; ++i)
      put(row + 8 * i, std::bit_cast<Word>(q % 3 ? double(q + i + 1) : 0.));
    put(row + 112, q % 3 ? 1 : 0);
    row += 120;
  }
  if (mask & 4) {
    for (size_t i = 0; i < 16; ++i)
      put(row + 8 * i, std::bit_cast<Word>(
                           q % 2 == 0 && i < 8 ? double(2 * q + i + 1) : 0.));
    put(row + 128, q % 2 == 0 ? 1 : 0);
  }
}
// Decode independently, including priority rank words and padding.
void oracle(const Byte* row, size_t mask, Phase phase, size_t q) {
  ensure(get(row) == frame && get(row + 8) == q);
  row += 16;
  if (phase == Phase::Priorities) {
    ensure(row[0] == 0);
    for (size_t i = 0; i < 8; ++i) {
      const auto b = static_cast<Byte>(0xc00fffffffffffffULL >> (56 - 8 * i));
      ensure(row[1 + i] == b && row[9 + i] == b &&
             row[17 + i] == static_cast<Byte>(q >> (56 - 8 * i)));
    }
    for (size_t i = 25; i < 32; ++i)
      ensure(!row[i]);
    return;
  }
  if (phase == Phase::Centers && (mask & 1)) {
    ensure(get(row + 112) == Word(q % 3 != 0));
    for (size_t i = 1; i <= 14; ++i)
      ensure(get(row + 8 * (i - 1)) ==
             std::bit_cast<Word>(q % 3 == 0 ? 0. : double(q + i)));
    row += 120;
  }
  if (mask & 4) {
    ensure(get(row + 128) == 1 - q % 2);
    for (size_t i = 0; i < 8; ++i) {
      ensure(get(row + 8 * i) ==
             std::bit_cast<Word>(q % 2 ? 0. : double(q + q + 1 + i)));
      ensure(get(row + 64 + 8 * i) == 0);
    }
  }
}

// Account separately for bounded stack controls and one aligned allocation.
struct Arena {
  size_t capacity, used = 64;
  std::unique_ptr<Byte[]> storage;
  Byte* base;
  explicit Arena(size_t n, size_t limit) : capacity(n - 4096) {
    ensure(limit >= n && n > 4160);
    storage = std::make_unique<Byte[]>(capacity);
    void* ptr = storage.get();
    size_t space = capacity;
    base = static_cast<Byte*>(std::align(64, capacity - 64, ptr, space));
    ensure(base != nullptr);
  }
  Byte* take(size_t n) {
    auto offset = used - 64;
    used = retention::add(used, capture::aligned(n));
    ensure(used <= capacity);
    return base + offset;
  }
};
struct Pending {
  Grant grant{};
  size_t offset{};
  Byte* scratch{};
  std::array<Byte*, 4> copies{};
};
struct Stage {
  Arena arena;
  std::array<Pending, 2> queue{};
  Byte *coverage, *writer, *reader, *page;
  std::optional<Credits> credits;
  size_t live = 0, high = 0, blocked = 0;
  Stage(const Stream& s, const capture::Layout& l, size_t limit, Word binding,
        Word generation = 1)
      : arena(l.bytes(), limit) {
    const size_t packet = l.packet;
    for (auto& p : queue) {
      p.scratch = arena.take(l.chunk * s.stride);
      for (auto& copy : p.copies)
        copy = arena.take(packet);
    }
    coverage = arena.take(l.coverage);
    writer = arena.take(packet);
    reader = arena.take(packet);
    page = arena.take(4096);
    auto* slots = reinterpret_cast<Credits::Slot*>(arena.take(256));
    std::uninitialized_value_construct_n(slots, 2);
    ensure(arena.used == arena.capacity && s.stride == l.stride);
    if (measuring)
      std::printf(
          "ARENA phase=%zu scratch=%zu flight=%zu coverage=%zu slots=%zu "
          "packet=%zu writer=%zu control=%zu allocated=%zu used=%zu\n",
          size_t(s.phase), l.scratch, l.flight, l.coverage, l.descriptors,
          l.packet, l.writer, l.control, arena.capacity, arena.used);
    credits.emplace(std::span<Credits::Slot>(slots, 2), l, limit, s.phase,
                    binding, generation, 1, l.chunk);
  }
};
static_assert(sizeof(Stage) < 1024);
auto layout(const Fixture& f, const Stream& s, size_t mask) {
  return capture::layout(s.phase, mask, 330, f.k, 2, 2, chunk, chunk);
}
// The grant is out of band. Encode and check every ticket field on the wire.
void packet_header(Byte* bytes, const Grant& grant, size_t size) {
  Hash hash{};
  hash.append(bytes + 64, size);
  const auto& h = grant.header;
  size_t i = 0;
  for (auto word : {h.version_phase, h.binding, h.generation, h.attempt,
                    h.owner, h.serial, h.count, hash.value}) {
    put(bytes + i, word);
    i += 8;
  }
}

enum class Fault { None, Owner, Interrupt, Lost, Cancel };

Word write_stream(File& file, const Fixture& f, const Stream& s, size_t mask,
                  Fault fault, const Path& image_root,
                  std::optional<Stage>* quarantine) {
  Data data(file.handle.get(), s.name, retention::multiply(s.rows, s.stride),
            true);
  Hash digest{};
  if (!s.rows)
    return digest.value;
  const auto model = layout(f, s, mask);
  std::optional<Stage> local;
  auto& storage = quarantine ? *quarantine : local;
  ensure(!storage);
  ensure(64 + chunk * s.stride <= 4096);
  auto& a = storage.emplace(s, model, model.bytes(), f.decision());
  auto& c = *a.credits;
  auto receive = [&](size_t slot) {
    auto& p = a.queue.at(slot);
    const auto& g = p.grant;
    ensure(c.submitted(g));
    const size_t bytes = g.header.count * s.stride;
    std::copy_n(p.copies[3], 64 + bytes, a.writer);
    std::copy_n(a.writer + 64, bytes, a.page + 64);
    packet_header(a.page, g, bytes);
    ensure(std::equal(a.page, a.page + 64, a.writer));
    for (size_t j = 0; j < g.header.count; ++j) {
      auto* row = a.writer + 64 + j * s.stride;
      auto q = get(row + 8);
      ensure(q < (s.phase == Phase::Centers ? 330 : 2640) &&
             wanted(f, s.phase, q) && owner(f, s.phase, q) == g.header.owner &&
             a.coverage[q] == 0);
      oracle(row, mask, s.phase, q);
      a.coverage[q] = 1;
    }
    data.transfer(true, p.offset, bytes, a.writer + 64);
    data.transfer(false, p.offset, bytes, a.reader);
    ensure(std::equal(a.reader, a.reader + bytes, p.copies[0] + 64));
    c.release(g);
    --a.live;
    CHECK_THROWS_AS(c.release(g), std::logic_error);
  };
  size_t rows = 0;
  for (size_t q = 0; q < 2640;) {
    if (!(s.phase == Phase::Direct ? f.selected(q) : wanted(f, s.phase, q))) {
      ++q;
      continue;
    }
    size_t tile = owner(f, s.phase, q), count = 1;
    while (count < chunk && q + count < 2640 &&
           (s.phase == Phase::Direct ? f.selected(q + count)
                                     : wanted(f, s.phase, q + count)) &&
           owner(f, s.phase, q + count) == tile)
      ++count;
    auto grant = c.acquire(tile, count).value();
    ensure(c.producing(grant));
    auto& p = a.queue[grant.slot];
    p.grant = grant;
    p.offset = rows * s.stride;
    for (size_t i = 0; i < count; ++i)
      produce(p.scratch + i * s.stride, mask, s.phase, q + i);
    size_t bytes = count * s.stride;
    digest.append(p.scratch, bytes);
    std::copy_n(p.scratch, bytes, p.copies[0] + 64);
    packet_header(p.copies[0], grant, bytes);
    if (fault == Fault::Owner)
      put(p.copies[0] + 32, tile + 1);
    for (size_t i = 1; i < 4; ++i)
      std::copy_n(p.copies[i - 1], 64 + bytes, p.copies[i]);
    c.submit(grant);
    std::fill_n(p.scratch, bytes, 0xff);
    rows += count;
    q += count;
    a.high = std::max(a.high, ++a.live);
    if (a.live == 2) {
      auto stale = grant;
      ++stale.header.generation;
      CHECK_THROWS_AS(c.release(stale), std::logic_error);
      for (size_t i = 0; i < 16; ++i) {
        ensure(!c.acquire(tile, 1));
        ++a.blocked;
      }
      if (rows == count + a.queue[0].grant.header.count && mask == 7 &&
          s.phase == Phase::Centers) {
        verify_image(f, image_root);
        ensure(c.outstanding() == 2);
        if (screen_tiles::test_trace() || measuring)
          std::printf("IMAGE_PROGRESS grants=2\n");
      }
      if (fault == Fault::Lost || fault == Fault::Cancel) {
        c.cancel();
        c.release(a.queue[1].grant);
        ensure(c.outstanding() == 1);
        if (fault == Fault::Lost) {
          for (size_t tick = 0; tick < 32; ++tick)
            ensure(c.outstanding() == 1);
          if (screen_tiles::test_trace() || measuring)
            std::printf("LOSS ticks=32 pinned=1 bytes=%zu incomplete\n",
                        model.bytes());
          throw std::runtime_error("Quarantined at simulated process exit");
        }
        c.release(a.queue[0].grant);
        ensure(!c.outstanding());
        throw std::runtime_error("Confirmed cancellation");
      }
      try {
        receive(1);
      } catch (...) {
        // Both mocks have returned synchronously and confirm cancellation.
        c.cancel();
        c.release(a.queue[1].grant);
        c.release(a.queue[0].grant);
        throw;
      }
      if (fault == Fault::Interrupt) {
        c.cancel();
        c.release(a.queue[0].grant);
        throw std::runtime_error("Interrupted after one packet");
      }
      receive(0);
    }
  }
  if (a.live)
    receive(0);
  ensure(!c.outstanding() && !a.live && rows == s.rows);
  for (size_t q = 0; q < (s.phase == Phase::Centers ? 330UL : 2640UL); ++q)
    ensure(a.coverage[q] == wanted(f, s.phase, q));
  if (screen_tiles::test_trace() || measuring)
    std::printf(
        "STAGE mask=%zu phase=%zu rows=%zu heap=%zu control=4096 peak=%zu "
        "high=%zu blocked=%zu live=%zu\n",
        mask, static_cast<size_t>(s.phase), rows, a.arena.used,
        a.arena.used + 4096, a.high, a.blocked, a.live);
  return digest.value;
}

using Seal = std::array<Word, 14>;
Seal header(const Fixture& f, size_t mask, const Proof& proof) {
  return {manufactured, 1,        frame,    f.decision(), mask, 330, 2312,
          f.k,          proof[0], proof[1], proof[2],     0,    0,   0};
}
size_t required(const Fixture& f, size_t mask) {
  ensure(mask > 0 && mask <= 7);
  size_t peak = 0;
  for (const auto& s : streams(mask, f.k))
    if (s.active)
      peak = std::max(peak, layout(f, s, mask).bytes());
  return peak;
}
void stage(Fixture& f, size_t mask, const Path& path, const Path& image_root,
           Fault fault = Fault::None,
           std::optional<Stage>* quarantine = nullptr,
           size_t capacity = arena_limit) {
  ensure(required(f, mask) <= capacity);
  File file(path, true);
  Seal seal{};
  size_t i = 11;
  for (const auto& s : streams(mask, f.k)) {
    if (s.phase == Phase::Priorities)
      f.choose();
    if (s.active)
      seal[i] = write_stream(file, f, s, mask, fault, image_root, quarantine);
    ++i;
  }
  // No image lock or grant is held by the companion. The first image is
  // published only after its private data has been staged.
  ensure(H5Fflush(file.handle.get(), H5F_SCOPE_LOCAL) >= 0);
  if (!fs::exists(image_root))
    ordinary(image_root, f.plan());
  auto values = header(f, mask, verify_image(f, image_root));
  std::copy_n(values.begin(), 11, seal.begin());
  Data(file.handle.get(), "Seal", seal.size(), true, H5T_STD_U64LE)
      .transfer(true, 0, seal.size(), seal.data(), H5T_NATIVE_UINT64);
  size_t limit = 0, current = 0;
  int entries = 0;
  ensure(H5Fget_mdc_size(file.handle.get(), &limit, nullptr, &current,
                         &entries) >= 0);
  if (screen_tiles::test_trace() || measuring)
    std::printf("CACHE writing=%d current=%zu limit=%zu entries=%d\n",
                int(file.writing), current, limit, entries);
  file.handle.close();
}
void check_row(const Fixture&, const Byte* row, size_t mask, Phase phase,
               size_t key) {
  oracle(row, mask, phase, key);
}
size_t ceiling(const Fixture&) { return arena_limit; }
void admit(const auto& f, size_t mask, size_t limit) {
  ensure(mask > 0 && mask <= 7 && limit <= ceiling(f));
  ensure(required(f, mask) <= limit);
}
void verify(const auto& f, size_t mask, const Path& path, const Path& root,
            std::optional<size_t> limit_bytes = std::nullopt) {
  admit(f, mask, limit_bytes.value_or(ceiling(f)));
  auto expected = header(f, mask, verify_image(f, root));
  File file(path, false);
  Handle group(H5Gopen2(file.handle.get(), "/", H5P_DEFAULT), H5Gclose);
  ensure(H5Aget_num_attrs(group.get()) == 0);
  group.close();
  Seal seal{};
  Data(file.handle.get(), "Seal", seal.size(), false, H5T_STD_U64LE)
      .transfer(false, 0, seal.size(), seal.data(), H5T_NATIVE_UINT64);
  ensure(std::equal(expected.begin(), expected.begin() + 11, seal.begin()));
  size_t links = 1, i = 11;
  for (const auto& s : schema(f, mask)) {
    const auto keys = domain(f, s.phase);
    if (s.active) {
      ++links;
      Data data(file.handle.get(), s.name,
                retention::multiply(s.stride, s.rows), false);
      Hash digest{};
      if (s.rows) {
        const auto model = layout(f, s, mask);
        Stage a(s, model, model.bytes(), f.decision());
        size_t rows = 0, q = 0;
        while (rows < s.rows) {
          const size_t count = std::min(model.chunk, s.rows - rows);
          ensure(count && count * s.stride <= model.packet - 64);
          data.transfer(false, rows * s.stride, count * s.stride, a.reader);
          digest.append(a.reader, count * s.stride);
          for (size_t j = 0; j < count; ++j) {
            while (q < keys && !wanted(f, s.phase, q))
              ++q;
            ensure(q < keys);
            check_row(f, a.reader + j * s.stride, mask, s.phase, q++);
          }
          rows += count;
        }
        memory("readback", size_t(s.phase));
        for (; q < keys; ++q)
          ensure(!wanted(f, s.phase, q));
      }
      expected[i] = digest.value;
    }
    ++i;
  }
  H5G_info_t info{};
  ensure(seal == expected && H5Gget_info(file.handle.get(), &info) >= 0 &&
         info.nlinks == links);
  size_t limit = 0, current = 0;
  int entries = 0;
  ensure(H5Fget_mdc_size(file.handle.get(), &limit, nullptr, &current,
                         &entries) >= 0);
  if (screen_tiles::test_trace() || measuring)
    std::printf("CACHE writing=%d current=%zu limit=%zu entries=%d\n",
                int(file.writing), current, limit, entries);
  file.handle.close();
  memory("reader_close");
}
void publish_private(const auto& f, size_t mask, const Path& path,
                     const Path& root, const Path& dest) {
  verify(f, mask, path, root);
  fs::create_hard_link(path, dest);
}

enum class Status { Unrequested, Incomplete, Verified };
Status lookup(const auto& f, size_t mask, const Path& dest,
              const Path& image_root) {
  if (!mask)
    return Status::Unrequested;
  if (!fs::is_regular_file(dest))
    return Status::Incomplete;
  try {
    verify(f, mask, dest, image_root);
  } catch (const std::exception&) {
    return Status::Incomplete;
  }
  return Status::Verified;
}

// Only damage fresh, unpublished candidates.
void damage(const Path& path, const std::string& cause) {
  Handle file(H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
  if (cause == "extra") {
    Data extra(file.get(), "Unexpected", 1, true);
  } else if (cause == "missing") {
    ensure(H5Ldelete(file.get(), "Direct", H5P_DEFAULT) >= 0);
  } else if (cause == "digest") {
    Word wrong = 0;
    Data(file.get(), "Seal", 14, false, H5T_STD_U64LE)
        .transfer(true, 11, 1, &wrong, H5T_NATIVE_UINT64);
  } else {
    Data data(file.get(), "Centers", 330 * 272, false);
    Word wrong = cause == "frame" ? frame + 1 : cause == "status" ? 8 : 1;
    size_t offset = cause == "frame"       ? 0
                    : cause == "duplicate" ? 8
                    : cause == "status"    ? 128
                                           : 16;
    data.transfer(true, offset, 8, &wrong);
  }
}
void check_failures(Fixture& f, const Path& dir, const Path& root) {
  const auto refused = dir / "refused.h5";
  const auto good = dir / "contender";
  stage(f, 7, good, root);
  const auto wrong = dir / "wrong";
  ordinary(wrong, f.plan(), true);
  CHECK_THROWS_AS(publish_private(f, 7, good, wrong, refused),
                  std::runtime_error);
  CHECK_THROWS_AS(publish_private(f, 7, good, dir / "absent", refused),
                  std::runtime_error);
  CHECK_THROWS_AS(publish_private(f, 5, good, root, refused),
                  std::runtime_error);
  for (auto cause : {"extra", "missing", "digest", "frame", "duplicate",
                     "status", "payload"}) {
    auto path = dir / cause;
    stage(f, 7, path, root);
    damage(path, cause);
    CHECK_THROWS_AS(publish_private(f, 7, path, root, refused),
                    std::runtime_error);
    CHECK_FALSE(fs::exists(refused));
    if (screen_tiles::test_trace() || measuring)
      std::printf("REFUSED %s\n", cause);
  }
  for (auto fault : {Fault::Owner, Fault::Interrupt, Fault::Cancel}) {
    auto path = dir / ("fault-" + std::to_string(static_cast<int>(fault)));
    CHECK_THROWS_AS(stage(f, 7, path, root, fault), std::runtime_error);
    CHECK(lookup(f, 7, refused, root) == Status::Incomplete);
    if (screen_tiles::test_trace() || measuring)
      std::printf("FAULT %d incomplete\n", static_cast<int>(fault));
  }
  std::printf("Rejected 7 corruptions (including duplicate) and 3 faults\n");
  const auto broken = dir / "broken";
  ensure(fs::create_directory(broken));
  {
    File invalid(broken / "frame.h5", true);
    Word bad_version = 2;
    Data(invalid.handle.get(), "ImageMajor", 1, true, H5T_STD_U64LE)
        .transfer(true, 0, 1, &bad_version, H5T_NATIVE_UINT64);
  }
  CHECK_THROWS_AS(publish_private(f, 7, good, broken, refused),
                  std::runtime_error);
  CHECK_FALSE(fs::exists(refused));
  auto other = dir / "competitor";
  stage(f, 7, other, root);
  const auto winner = dir / "race.h5";
  verify(f, 7, good, root);
  verify(f, 7, other, root);
  // Two verified contenders reach the exclusive operation in sequence.
  publish_private(f, 7, other, root, winner);
  CHECK_THROWS_AS(publish_private(f, 7, good, root, winner),
                  fs::filesystem_error);
  CHECK(fs::equivalent(winner, other));
  CHECK_FALSE(fs::equivalent(winner, good));
  CHECK(lookup(f, 7, winner, root) == Status::Verified);
  CHECK(lookup(f, 7, winner, wrong) == Status::Incomplete);
  CHECK(lookup(f, 7, dir / "published-7", root) == Status::Verified);
  if (screen_tiles::test_trace() || measuring)
    std::printf("RACE winners=1 prior=verified wrong=incomplete\n");
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.Companion",
                  "[Unit][Parallel]") {
  const auto dir =
      fs::temp_directory_path() /
      ("ScreenTiles-companion-2a-" +
       std::to_string(
           std::chrono::steady_clock::now().time_since_epoch().count()));
  REQUIRE(fs::create_directory(dir));
  const auto root = dir / "ordinary";
  Fixture f(231);
  CHECK(lookup(f, 0, dir / "unrequested", root) == Status::Unrequested);
  CHECK_FALSE(fs::exists(dir / "unrequested"));
  for (size_t mask = 1; mask <= 7; ++mask) {
    const auto path = dir / ("candidate-" + std::to_string(mask));
    const auto dest = dir / ("published-" + std::to_string(mask));
    CHECK(lookup(f, mask, dest, root) == Status::Incomplete);
    const auto budget = required(f, mask);
    CHECK_THROWS_AS(
        stage(f, mask, path, root, Fault::None, nullptr, budget - 1),
        std::runtime_error);
    CHECK_FALSE(fs::exists(path));
    stage(f, mask, path, root, Fault::None, nullptr, budget);
    publish_private(f, mask, path, root, dest);
    CHECK(lookup(f, mask, dest, root) == Status::Verified);
    auto proof = verify_image(f, root);
    if (screen_tiles::test_trace() || measuring)
      std::printf(
          "PUBLISHED mask=%zu size=%zu observation=%lu pixels=%lu "
          "manifest=%lu\n",
          mask, static_cast<size_t>(fs::file_size(dest)), proof[0], proof[1],
          proof[2]);
  }
  auto unselected = f.plan();
  ++unselected.image.frame;
  ordinary(dir / "ordinary-next", unselected);
  CHECK(image::read(dir / "ordinary-next").image.frame == frame + 1);
  CHECK(lookup(f, 0, dir / "unrequested", dir / "ordinary-next") ==
        Status::Unrequested);
  CHECK_FALSE(fs::exists(dir / "unrequested"));
  auto p = f.plan();
  const auto proof = stable(p);
  ++p.generation;
  ++p.attempt;
  p.nodes = 2;
  p.owners[0] = 1;
  CHECK(stable(p) == proof);
  ++p.image.frame;
  CHECK(stable(p) != proof);
  Fixture empty(0);
  stage(empty, 4, dir / "empty", dir / "zero-image");
  publish_private(empty, 4, dir / "empty", dir / "zero-image", dir / "zero.h5");
  CHECK(lookup(empty, 4, dir / "zero.h5", dir / "zero-image") ==
        Status::Verified);
  stage(empty, 4, dir / "lost-empty", dir / "zero-image");
  damage(dir / "lost-empty", "missing");
  CHECK_THROWS_AS(verify(empty, 4, dir / "lost-empty", dir / "zero-image"),
                  std::runtime_error);
  check_failures(f, dir, root);
  for (const auto& stream : streams(7, f.k)) {
    auto model = layout(f, stream, 7);
    CHECK_THROWS_AS(Stage(stream, model, model.bytes() - 1, f.decision()),
                    std::runtime_error);
  }
  CHECK_THROWS_AS(capture::aligned(std::numeric_limits<size_t>::max()),
                  std::overflow_error);
  std::optional<Stage> quarantine;
  CHECK_THROWS_WITH(stage(f, 7, dir / "lost", root, Fault::Lost, &quarantine),
                    "Quarantined at simulated process exit");
  REQUIRE(quarantine.has_value());
  CHECK(quarantine->credits->outstanding() == 1);
  CHECK_FALSE(fs::exists(dir / "refused.h5"));
  if (screen_tiles::test_trace() || measuring)
    std::printf("CONTROLS stage=%zu fixture=%zu\n", sizeof(Stage),
                sizeof(Fixture));
  CHECK(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_FILE) == 0);
}

namespace owner_case {
namespace rt = ray_tracing;
using Reason = rt::DerivativeReason;
using Stop = rt::PhotonStop;
using Target = capture::Destination;
constexpr std::array<Reason, 9> reasons{
    Reason::Valid,          Reason::Grazing,        Reason::Boundary,
    Reason::ReadoutFailure, Reason::IllConditioned, Reason::Missing,
    Reason::Missing,        Reason::Missing,        Reason::Valid};

enum class Budget { Original, Comparison };
constexpr size_t comparison_limit = 45504;
Config configuration(size_t event, size_t k, size_t width = 18,
                     size_t height = 11) {
  PhysicalFrame f{};
  f.width = width;
  f.height = height;
  f.margin = true;
  f.horizontal = 90.;
  f.eligible =
      OwnerMask::Layout(width, height, 7, 90., true).plane()->eligible();
  f.event.position = {10., 0., 0.};
  f.event.epoch = double(event);
  orient(f, {0., 1., 0.}, {0., 0., 1.}, {});
  Config c{width, height, 7, f.decision(k), event + 1, 1, 113,
           0,     512,    0, 536870912,     6,         1, 0};
  c.direct = DirectBudget::parse("CountV1 Absolute " + std::to_string(k));
  auto& s = c.snapshot;
  s.frame = std::make_shared<PhysicalFrame>(f);
  s.operation = Operation::Synthetic;
  s.batch = 1;
  s.compact = true;
  s.quiet = true;
  s.image.emplace();
  s.image->rendering = screen_tiles::Rendering{15};
  s.image->run = "injected-v2";
  s.image->camera = "margin";
  s.image->sequence = "owners";
  s.image->frame = frame + event;
  s.retention = RetentionPlan::bind(*s.image, s.operation, c.frame, 0);
  c.validate(2, true);
  return c;
}

// Test inputs own geometry, eligibility, installed choices and the independent
// field oracle. The codec never sizes these from a companion.
void check_coverage(size_t cells) {
  ensure(capture::aligned(cells) <= arena_limit);
}
struct Observation {
  const Budget budget;
  Config config;
  OwnerMask::Layout owners;
  size_t k, packet;
  std::vector<bool> eligible, expected;
  std::vector<Byte> choices{};
  Word content = 0;
  explicit Observation(Config c, size_t batch, Budget policy = Budget::Original)
      : budget(policy),
        config(std::move(c)),
        owners(config.layout()),
        k(config.direct.limit(config.keys())),
        packet(batch) {
    const auto& physical = *config.snapshot.frame;
    const auto cells = owners.cells();
    ensure(cells && owners.plane() && cells == physical.centers() &&
           physical.width == config.width && physical.height == config.height &&
           config.keys() == owners.plane()->eligible() && k <= config.keys() &&
           physical.decision(k) == decision() && packet && packet <= chunk);
    const auto keys = retention::multiply(8, cells);
    // Even test eligibility inputs must fit the largest legal coverage domain.
    check_coverage(cells);
    const auto pixels = retention::multiply(config.width, config.height);
    ensure(pixels <= cells);
    eligible.resize(keys);
    expected.resize(keys);
    for (size_t p = 0; p < pixels; ++p)
      for (auto tap : owners.plane()->occurrences(p))
        if (tap.weight > 0.)
          eligible.at(tap.key) = true;
    ensure(size_t(std::count(eligible.begin(), eligible.end(), true)) ==
           config.keys());
  }
  virtual ~Observation() = default;
  virtual void fields(const Byte* row, size_t mask, Phase phase,
                      size_t key) const = 0;
  Word id() const { return config.snapshot.image->frame; }
  Word decision() const { return config.frame; }
};

size_t ceiling(const Observation& f) {
  return f.budget == Budget::Comparison ? comparison_limit : arena_limit;
}
struct Case : Observation {
  std::vector<Priority> digits;
  explicit Case(size_t event, size_t count)
      : Observation(configuration(event, count), chunk),
        digits(eligible.size()) {}
  explicit Case(Config c, Budget policy)
      : Observation(std::move(c), chunk, policy), digits(eligible.size()) {}
  void fields(const Byte*, size_t, Phase, size_t) const override;
};

size_t domain(const Observation& f, Phase phase) {
  return phase == Phase::Centers ? f.owners.cells() : f.eligible.size();
}
bool wanted(const Observation& f, Phase phase, size_t key) {
  if (key >= domain(f, phase))
    return false;
  return phase == Phase::Centers ||
         (phase == Phase::Priorities ? f.eligible[key]
                                     : f.expected[key] && f.eligible[key]);
}
size_t owner(const Observation& f, Phase phase, size_t key) {
  return phase == Phase::Centers ? f.owners.owner(key)
                                 : f.owners.sample_owner(key);
}
auto schema(const Observation& f, size_t mask) {
  ensure(mask && mask <= 7 && f.k <= f.config.keys() &&
         f.config.snapshot.frame->decision(f.k) == f.decision());
  return streams(mask, f.k, f.owners.cells(), f.config.keys());
}
auto layout(const Observation& f, const Stream& s, size_t mask) {
  return capture::layout(s.phase, mask, f.owners.cells(), f.k, 2, 2, f.packet,
                         f.packet);
}
size_t required(const Observation& f, size_t mask) {
  size_t peak = 0;
  for (const auto& s : schema(f, mask))
    if (s.active) {
      retention::multiply(s.rows, s.stride);
      peak = std::max(peak, layout(f, s, mask).bytes());
    }
  return peak;
}
void check_row(const Observation& f, const Byte* row, size_t mask, Phase phase,
               size_t key) {
  ensure(wanted(f, phase, key) && get(row) == f.id() && get(row + 8) == key);
  f.fields(row + 16, mask, phase, key);
}
Word token(const Observation& f, size_t mask) {
  return RetentionPlan::bind(*f.config.snapshot.image,
                             f.config.snapshot.operation, f.decision(), mask)
      .binding();
}
Seal header(const Observation& f, size_t mask, const Proof& proof) {
  return {manufactured,
          2,
          f.id(),
          f.decision(),
          mask,
          f.owners.cells(),
          f.config.keys(),
          f.k,
          proof[0],
          proof[1],
          proof[2],
          0,
          0,
          0};
}
Proof verify_image(const Observation& f, const Path& root) {
  Hash pixels{};
  auto actual =
      image::read(root, [&](const auto&, const auto&, const image::Tile& t) {
        if (pixels.value == Hash{}.value)
          memory("image_scan");
        const auto sum = codec::checksum(t);
        pixels.append(&sum, 8);
      });
  auto wanted_plan = image_plan(f.config, f.choices);
  if (measuring)
    std::printf("VERIFY_COPY choices=%zu/%zu wanted=%zu/%zu\n",
                actual.image.choices.size(), actual.image.choices.capacity(),
                wanted_plan.image.choices.size(),
                wanted_plan.image.choices.capacity());
  memory("image_checked");
  ensure(actual.image.choices == f.choices && pixels.value == f.content &&
         actual.generation == wanted_plan.generation &&
         actual.attempt == wanted_plan.attempt &&
         f.choices.size() == f.owners.cells() &&
         size_t(std::count(f.expected.begin(), f.expected.end(), true)) == f.k);
  for (size_t q = 0; q < f.expected.size(); ++q)
    ensure(bool(actual.image.choices[q / 8] & (1U << (q % 8))) ==
               f.expected[q] &&
           (!f.expected[q] || f.eligible[q]));
  actual.generation = wanted_plan.generation = 1;
  actual.attempt = wanted_plan.attempt = 1;
  const auto identity = codec::identity(actual);
  ensure(identity == codec::identity(wanted_plan));
  Word manifest{};
  File file(root / "frame.h5", false);
  Handle attr(H5Aopen_by_name(file.handle.get(), "Provenance",
                              "ManifestChecksum", H5P_DEFAULT, H5P_DEFAULT),
              H5Aclose);
  ensure(H5Aread(attr.get(), H5T_NATIVE_UINT64, &manifest) >= 0);
  return {identity, pixels.value, manifest};
}

// The typed inputs are distinguishable by event, member, block and lane.
// Only initial camera data is used. No ray is evolved.
rt::EventSample sample(const FramePlan& plan, size_t id) {
  const auto data = initial_data(*plan.snapshot.frame, id);
  rt::EventSample s{};
  std::copy_n(data.begin() + 2, 3, s.screen.direction.begin());
  for (size_t j = 0; j < 2; ++j)
    std::copy_n(data.begin() + 5 + 3 * j, 3, s.screen.tangents[j].begin());
  auto& m = s.members.emplace_back();
  m.attempts = 1;
  auto& r = m.result;
  const auto tag = id % 9;
  const double x = 1000000. * plan.snapshot.frame->event.epoch + 100. * id;
  r.stop = tag == 5   ? Stop::EnergyLimit
           : tag == 6 ? Stop::EscapeRadius
           : tag == 7 ? Stop::TimeLimit
                      : Stop::Source;
  if (r.stop == Stop::Source) {
    r.visibility = rt::SourceVisibility::Reached;
    r.evidence = rt::SourceEvidence::Crossing;
    m.sky = std::array{0., 1., 0.};
  }
  if (tag != 6 && tag != 7)
    r.event.emplace();
  if (tag != 5 && tag != 7)
    r.safe.emplace();
  for (auto* block : {&r.event, &r.safe}) {
    if (!*block)
      continue;
    const double start = x + (block == &r.event ? 20. : 40.);
    (*block)->epoch = -start;
    for (size_t j = 0; j < 7; ++j)
      (*block)->state[j] = start + j + 1;
  }
  if (id < plan.population()) {
    s.reason = reasons[tag];
    r.grazing = s.reason == Reason::Grazing;
    m.boundary = s.reason == Reason::Boundary;
    if (s.reason == Reason::Valid) {
      s.jacobian.emplace();
      (*s.jacobian)[0][0] = 1. + id % 3;
      s.sphere_columns.emplace();
      for (size_t i = 0; i < 14; ++i)
        (*s.sphere_columns)[i / 7][i % 7] = x + i + 1;
    }
  }
  return s;
}
Priority independent_priority(const Score& score, Word q) {
  Priority result{};
  result[0] = score.boundary ? 0 : score.sigma ? 1 : 2;
  auto encode = [&](size_t offset, Word bits) {
    for (size_t j = 8; j > 0; --j) {
      result[offset + j - 1] = static_cast<Byte>(bits);
      bits >>= 8;
    }
  };
  auto descending = [](double x) {
    return ~std::bit_cast<Word>(x == 0. ? 0. : x);
  };
  encode(1,
         descending(score.boundary ? score.mixing : score.sigma.value_or(0.)));
  encode(9, descending(score.influence));
  encode(17, q);
  return result;
}
void Case::fields(const Byte* row, size_t mask, Phase phase, size_t key) const {
  const auto& f = *this;
  if (phase == Phase::Priorities) {
    ensure(std::equal(f.digits[key].begin(), f.digits[key].end(), row));
    for (size_t i = 25; i < 32; ++i)
      ensure(!row[i]);
    return;
  }
  const size_t id = key + (phase == Phase::Direct ? owners.cells() : 0);
  const size_t tag = id % 9;
  const size_t base = 1000000 * (f.id() - frame) + 100 * id;
  auto same = [](const Byte* p, double x) {
    ensure(get(p) == std::bit_cast<Word>(x));
  };
  if (phase == Phase::Centers && (mask & 1)) {
    constexpr std::array<Word, 9> flags{1,   1024, 1280, 1792, 2048,
                                        768, 768,  768,  1};
    ensure(get(row + 112) == flags[tag]);
    for (size_t j = 1; j <= 14; ++j)
      same(row + 8 * (j - 1), flags[tag] == 1 ? double(base + j) : 0.);
    row += 120;
  }
  if (mask & 4) {
    constexpr std::array<Word, 9> flags{
        3, 3, 3, 3, 3, 0x03020101, 0x03020202, 0x03020300, 3};
    ensure(get(row + 128) == flags[tag]);
    for (size_t i = 0; i < 2; ++i) {
      const bool present = flags[tag] & (1UL << i);
      double first = double(base + 20 * (1 + i));
      same(row, present ? -first : 0.);
      for (size_t j = 1; j <= 7; ++j)
        same(row + 8 * j, present ? first + j : 0.);
      row += 64;
    }
  }
}

struct Sink {
  const Observation& f;
  size_t mask;
  Stream stream;
  Stage stage;
  Data data;
  size_t rows = 0, refusals = 0;
  // Leave 512 bytes for the checked one-row ticket. The rest of the
  // existing 4 KiB page holds at most 448 sparse rank prefixes.
  static constexpr size_t prefixes = (4096 - 512) / 8;
  size_t block = 1;
  Sink(const Observation& input, size_t bits, Stream s, File& file,
       size_t limit)
      : f(input),
        mask(bits),
        stream(s),
        stage(s, layout(input, s, bits), limit, token(input, bits),
              input.config.generation),
        data(file.handle.get(), s.name, retention::multiply(s.rows, s.stride),
             true) {
    ensure(s.stride <= 512 - 64);
    const auto keys = domain(f, s.phase);
    block = 1 + (keys - 1) / prefixes;
    size_t count = 0;
    for (size_t q = 0; q < keys; ++q) {
      if (q % block == 0)
        put(stage.page + 512 + 8 * (q / block), count);
      count += wanted(f, s.phase, q);
    }
    ensure(count == s.rows);
    if (measuring)
      std::printf("INDEX phase=%zu keys=%zu rowCount=%zu prefixBytes=%zu\n",
                  size_t(s.phase), keys, count, 8 * (1 + (keys - 1) / block));
    memory("stage_open", size_t(s.phase));
  }
  void consume(size_t slot) {
    auto& p = stage.queue.at(slot);
    ensure(stage.credits->submitted(p.grant) && p.grant.header.count == 1 &&
           rows < stream.rows);
    const auto n = stream.stride;
    std::copy_n(p.copies[3], 64 + n, stage.writer);
    std::copy_n(stage.writer + 64, n, stage.page + 64);
    packet_header(stage.page, p.grant, n);
    ensure(std::equal(stage.page, stage.page + 64, stage.writer));
    auto key = get(stage.writer + 72);
    ensure(key < domain(f, stream.phase) && wanted(f, stream.phase, key) &&
           owner(f, stream.phase, key) == p.grant.header.owner &&
           !stage.coverage[key]);
    check_row(f, stage.writer + 64, mask, stream.phase, key);
    stage.coverage[key] = 1;
    const auto group = key / block;
    size_t rank = get(stage.page + 512 + 8 * group);
    for (size_t q = group * block; q < key; ++q)
      rank += wanted(f, stream.phase, q);
    ensure(rank < stream.rows);
    data.transfer(true, n * rank, n, stage.writer + 64);
    data.transfer(false, n * rank, n, stage.reader);
    ensure(std::equal(stage.reader, stage.reader + n, p.copies[0] + 64));
    stage.credits->release(p.grant);
    --stage.live;
    ++rows;
  }
  Target reserve(size_t tile) {
    auto& c = *stage.credits;
    auto grant = c.acquire(tile, 1);
    if (!grant) {
      ++refusals;
      ensure(stage.live == 2);
      consume(1);
      consume(0);
      grant = c.acquire(tile, 1);
    }
    auto& p = stage.queue.at(grant.value().slot);
    p.grant = *grant;
    Target target{c,
                  *grant,
                  f.id(),
                  token(f, mask),
                  f.config.generation,
                  1,
                  mask,
                  tile,
                  {p.scratch, stream.stride}};
    target.check(stream.phase);
    return target;
  }
  void handoff(const Target& out) {
    auto& p = stage.queue.at(out.grant.slot);
    auto& copies = p.copies;
    auto n = stream.stride;
    std::copy_n(p.scratch, n, copies[0] + 64);
    packet_header(copies[0], out.grant, n);
    for (size_t i = 1; i < 4; ++i)
      std::copy_n(copies[i - 1], 64 + n, copies[i]);
    stage.credits->submit(out.grant);
    std::fill_n(p.scratch, n, 0xff);
    stage.high = std::max(stage.high, ++stage.live);
    if (measuring && !rows && stage.live == 2)
      memory("credits_full", size_t(stream.phase));
  }
  Word drain() {
    if (stage.live == 2)
      consume(1);
    if (stage.live)
      consume(0);
    ensure(rows == stream.rows && !stage.credits->outstanding());
    Hash hash{};
    for (size_t key = 0; key < domain(f, stream.phase); ++key)
      ensure(bool(stage.coverage[key]) == wanted(f, stream.phase, key));
    for (size_t j = 0; j < rows;) {
      const auto count = std::min(f.packet, rows - j);
      const auto bytes = count * stream.stride;
      data.transfer(false, j * stream.stride, bytes, stage.reader);
      hash.append(stage.reader, bytes);
      if (measuring && !j)
        std::printf(
            "WINDOW phase=%zu row=%zu read=%zu payloadInFlight=%zu "
            "records=%zu\n",
            size_t(stream.phase), stream.stride, bytes,
            stage.high * 4 * (64 + stream.stride), rows);
      j += count;
    }
    memory("drain", size_t(stream.phase));
    if (screen_tiles::test_trace() || measuring)
      std::printf(
          "OWNER stage=%zu rows=%zu chunk=%zu tail=%zu peak=%zu high=%zu "
          "refused=%zu live=%zu\n",
          size_t(stream.phase), rows, f.packet, rows % f.packet,
          stage.arena.used + 4096, stage.high, refusals, stage.live);
    return hash.value;
  }
};

// Stages are disjoint. Even an empty requested stream has a dataset.
struct Writer {
  const Observation& f;
  size_t mask, limit, next = 0;
  bool started = false;
  Path candidate;
  std::optional<File> file;
  std::optional<Sink> sink;
  Seal seal{};
  Writer(const Observation& input, size_t bits, const Path& path,
         size_t capacity)
      : f(input), mask(bits), limit(capacity), candidate(path) {
    if (mask) {
      admit(f, mask, limit);
      file.emplace(candidate, true);
    }
  }
  void start(size_t index) {
    ensure(!started && !sink && index == next && index < 3);
    started = true;
    if (!mask)
      return;
    const auto s = schema(f, mask).at(index);
    if (!s.active)
      return;
    if (s.rows)
      sink.emplace(f, mask, s, *file, limit);
    else {
      Data empty(file->handle.get(), s.name, 0, true);
      seal[11 + index] = Hash{}.value;
    }
  }
  void end(size_t index) {
    ensure(started && index == next && index < 3);
    started = false;
    if (sink) {
      seal[11 + index] = sink->drain();
      sink.reset();
    }
    ++next;
  }
  Proof finish(const Path& root, const Path& published) {
    ensure(next == 3 && !sink);
    const auto proof = verify_image(f, root);
    if (mask) {
      const auto values = header(f, mask, proof);
      std::copy_n(values.begin(), 11, seal.begin());
      Data(file->handle.get(), "Seal", seal.size(), true, H5T_STD_U64LE)
          .transfer(true, 0, seal.size(), seal.data(), H5T_NATIVE_UINT64);
      memory("sealed");
      file->handle.close();
      memory("writer_close");
      publish_private(f, mask, candidate, root, published);
      verify(f, mask, published, root, limit);
    } else
      ensure(!fs::exists(candidate) && !fs::exists(published));
    return proof;
  }
};
static_assert(sizeof(Writer) < 4096);

size_t exact_limit(const Observation& f, size_t mask, const Path& dir) {
  if (!mask)
    return 0;
  const auto bytes = required(f, mask);
  admit(f, mask, bytes);
  const auto short_path = dir / "short";
  CHECK_THROWS_AS(Writer(f, mask, short_path, bytes - 1), std::runtime_error);
  CHECK_FALSE(fs::exists(short_path));
  if (screen_tiles::test_trace() || measuring)
    std::printf(
        "CAPACITY frame=%lu C=%zu N=%zu K=%zu mask=%zu peak=%zu "
        "short=refused\n",
        f.id(), f.owners.cells(), f.config.keys(), f.k, mask, bytes);
  return bytes;
}

// Provider callbacks have no context argument. This lease is scoped to one
// synchronous advance and never enters the tile, a message or the renderer.
thread_local const Target* current = nullptr;
thread_local size_t produced = 0;
thread_local bool fail_before_commit = false;
void inject(const FramePlan& plan, size_t id, size_t generation, size_t tile,
            int, Record& record) {
  const bool center = id < plan.population();
  if (current) {
    current->check(center ? Phase::Centers : Phase::Direct);
    ensure(current->owner == tile && current->generation == generation &&
           current->frame == plan.snapshot.image->frame);
  }
  ++produced;
  record.begin();
  try {
    auto input = sample(plan, id);
    if (measuring && produced == 1)
      std::printf("PROVIDER members=%zu/%zu\n", input.members.size(),
                  input.members.capacity());
    capture::commit(record, input, center ? id : id - plan.population(), center,
                    fail_before_commit, current);
    input.sphere_columns.emplace();
    input.members.front().result = {};
    input.reason = Reason::NotSmooth;
    input.members.clear();
  } catch (...) {
    record.state = Record::State::Failed;
    throw;
  }
}
using Tiles = std::vector<TileState>;
constexpr std::array<size_t, 6> group_order{5, 0, 3, 1, 4, 2};

void storage(const char*, const Tiles&, const Case&);
void run(Case& f, Tiles& tiles, size_t mask, const Path& dir) {
  const auto& c = f.config;
  if (tiles.empty())
    tiles.resize(f.owners.count());
  ensure(tiles.size() == f.owners.count());
  std::vector<size_t> order;
  order.reserve(tiles.size());
  for (size_t base = 0; base < tiles.size(); base += group_order.size())
    for (auto offset : group_order)
      if (base + offset < tiles.size())
        order.push_back(base + offset);
  if (measuring)
    std::printf("ORDER bytes=%zu capacity=%zu tiles=%zu\n",
                order.size() * sizeof(size_t),
                order.capacity() * sizeof(size_t), tiles.size());
  auto& e = example_provider;
  const Provider provider{e.selected,      e.center, e.direct, e.check_pixel,
                          e.after_service, e.probe,  e.finish, inject};
  const auto root = dir / "image", candidate = dir / "candidate",
             published = dir / "published";
  ensure(fs::create_directory(dir));
  Writer companion(f, mask, candidate, exact_limit(f, mask, dir));
  auto& sink = companion.sink;
  produced = 0;
  auto advance = [&](size_t t, Kind kind) {
    Message msg{c, c.generation, 0, t, 0, 0, kind};
    for (size_t steps = 0; steps < 5000; ++steps) {
      const size_t dest = msg.destination;
      std::optional<Target> grant;
      if (sink && (kind == Kind::Centers || kind == Kind::Rays) &&
          (kind == Kind::Centers || tiles[t].live->mask->count())) {
        grant.emplace(sink->reserve(t));
      }
      struct Clear {
        ~Clear() { current = nullptr; }
      } clear{};
      current = grant ? &*grant : nullptr;
      const auto before = produced;
      msg = tiles.at(dest).advance(c, dest, 0, 0, std::move(msg), provider);
      current = nullptr;
      if (grant) {
        ensure(produced == before + 1);
        sink->handoff(*grant);
      }
      if (msg.kind == Kind::Done)
        return msg;
      ensure(msg.kind == Kind::Pull || msg.kind == Kind::Reply ||
             msg.kind == Kind::ContinueBatch);
    }
    throw std::runtime_error("Owner did not finish");
  };
  for (auto t : order)
    advance(t, Kind::Prepare);
  storage("prepared", tiles, f);
  companion.start(0);
  for (auto t : order)
    advance(t, Kind::Centers);
  storage("centers", tiles, f);
  companion.end(0);
  ensure(produced == f.owners.cells());
  for (auto kind : {Kind::Publish, Kind::Render})
    for (auto t : order)
      advance(t, kind);
  storage("rendered", tiles, f);
  Selection selection(c.frame, c.generation, c.keys(), f.k);
  for (size_t round = 0; !selection.complete; ++round) {
    ensure(round < 26);
    Histogram sum{selection.round};
    for (auto t : order)
      sum = Combine{}(sum, tiles[t].contribute(c, t, selection.round));
    selection.accept(sum, tiles.size());
  }
  size_t positive = 0;
  companion.start(1);
  for (auto t : order) {
    auto& tile = tiles[t];
    ensure(tile.live->records.empty() &&
           tile.live->completed_centers == f.owners.owned(t).size());
    for (auto p : f.owners.owned(t))
      for (size_t q = 8 * p; q < 8 * p + 8; ++q)
        f.expected[q] = tile.live->selected(q);
    auto audit = [&](size_t q, const Score& score) {
      ensure(f.eligible.at(q) && f.owners.sample_owner(q) == t &&
             score.influence > 0. && f.digits[q] == Priority{});
      ++positive;
      f.digits[q] = independent_priority(score, q);
      if (sink) {
        auto grant = sink->reserve(t);
        grant.copy_priority(q, score);
        sink->handoff(grant);
      }
    };
    if (t == 0) {
      CHECK_THROWS_AS(
          capture::final_scores(tile, 1, c.generation, std::ref(audit)),
          std::invalid_argument);
      CHECK_THROWS_AS(
          capture::final_scores(tile, t, c.generation + 1, std::ref(audit)),
          std::invalid_argument);
    }
    capture::final_scores(tile, t, c.generation, std::ref(audit));
  }
  storage("priorities", tiles, f);
  companion.end(1);
  ensure(positive == c.keys());
  std::vector<size_t> ranked(positive);
  size_t n = 0;
  for (size_t q = 0; q < f.eligible.size(); ++q)
    if (f.eligible[q])
      ranked.at(n++) = q;
  std::sort(ranked.begin(), ranked.end(),
            [&](auto a, auto b) { return f.digits[a] < f.digits[b]; });
  for (size_t j = 0; j < ranked.size(); ++j)
    ensure(f.expected[ranked[j]] == (j < f.k));
  if (measuring)
    std::printf("RANK bytes=%zu capacity=%zu keys=%zu\n",
                ranked.size() * sizeof(size_t),
                ranked.capacity() * sizeof(size_t), n);
  companion.start(2);
  for (auto t : order)
    collect_mask(c, advance(t, Kind::Rays), f.choices);
  storage("direct", tiles, f);
  companion.end(2);
  ensure(produced == f.owners.cells() + f.k);
  auto plan = image_plan(c, f.choices);
  image::begin(root, plan);
  if (measuring)
    std::printf("PLAN_COPY choices=%zu/%zu owners=%zu/%zu\n",
                plan.image.choices.size(), plan.image.choices.capacity(),
                plan.owners.size() * sizeof(Word),
                plan.owners.capacity() * sizeof(Word));
  image::PackWriter writer(root, plan, 0);
  for (auto t : order) {
    advance(t, Kind::Correct);
    ensure(!tiles[t].work);
    writer.submit(c.generation, 1, t, tiles[t].output);
  }
  storage("corrected", tiles, f);
  Hash pixels{};
  for (auto& tile : tiles) {
    auto sum = codec::checksum(tile.output);
    pixels.append(&sum, 8);
    tile.output = {};
  }
  f.content = pixels.value;
  for (auto t : order) {
    advance(t, Kind::Release);
    ensure(!tiles[t].live && !tiles[t].work);
  }
  const auto receipt = writer.finish();
  image::publish(root, plan, {receipt});
  storage("image_published", tiles, f);
  const auto proof = companion.finish(root, published);
  // Match the two ordinary scans made by candidate verification and
  // published readback, then match the final lookup below.
  const bool control = f.budget == Budget::Comparison && !mask;
  if (control) {
    ensure(verify_image(f, root) == proof);
    ensure(verify_image(f, root) == proof);
  }
  memory("verified");
  CHECK(lookup(f, mask, published, root) ==
        (mask ? Status::Verified : Status::Unrequested));
  if (control)
    ensure(verify_image(f, root) == proof);
  if (mask) {
    CHECK(lookup(f, mask, dir / "absent", root) == Status::Incomplete);
    CHECK_THROWS_AS(verify(f, mask, published, root, companion.limit - 1),
                    std::runtime_error);
  }
  if (screen_tiles::test_trace() || measuring)
    std::printf(
        "TYPED frame=%lu decision=%lu mask=%zu K=%zu calls=%zu pixels=%lu "
        "manifest=%lu disk=%zu\n",
        f.id(), c.frame, mask, f.k, produced, f.content, proof[2],
        mask ? size_t(fs::file_size(published)) : 0UL);
}

void negative(Case& f, const Path& dir) {
  const auto root = dir / "image", dest = dir / "refused";
  auto path = dir / "published";
  const auto before = verify_image(f, root);
  ++f.config.frame;
  CHECK_THROWS_AS(verify(f, 7, path, root), std::runtime_error);
  --f.config.frame;
  ++f.config.snapshot.image->frame;
  CHECK_THROWS_AS(verify(f, 7, path, root), std::runtime_error);
  --f.config.snapshot.image->frame;
  for (auto cause : {"duplicate", "missing", "status", "frame"}) {
    const auto copy = dir / cause;
    ensure(fs::copy_file(path, copy));
    damage(copy, cause);
    CHECK_THROWS_AS(publish_private(f, 7, copy, root, dest),
                    std::runtime_error);
    CHECK_FALSE(fs::exists(dest));
  }
  // Replace the first purchased q by an earlier eligible, unpurchased
  // key. Preserve sorted order, cardinality and the stream checksum.
  const auto substituted = dir / "substitution";
  ensure(fs::copy_file(path, substituted));
  {
    Handle file(H5Fopen(substituted.c_str(), H5F_ACC_RDWR, H5P_DEFAULT),
                H5Fclose);
    Data data(file.get(), "Direct", retention::multiply(f.k, 152), false);
    std::array<Byte, 152> row{};
    data.transfer(false, 0, row.size(), row.data());
    const auto first = get(row.data() + 8);
    size_t replacement = 0;
    while (replacement < first && !f.eligible.at(replacement))
      ++replacement;
    ensure(replacement < first && !f.expected.at(replacement));
    put(row.data() + 8, replacement);
    data.transfer(true, 0, row.size(), row.data());
    Hash sum{};
    for (size_t j = 0; j < f.k; ++j) {
      data.transfer(false, j * row.size(), row.size(), row.data());
      sum.append(row.data(), row.size());
    }
    Data(file.get(), "Seal", 14, false, H5T_STD_U64LE)
        .transfer(true, 13, 1, &sum.value, H5T_NATIVE_UINT64);
  }
  CHECK_THROWS_AS(publish_private(f, 7, substituted, root, dest),
                  std::runtime_error);
  CHECK_FALSE(fs::exists(dest));
  const auto incompatible = dir / "old-version";
  ensure(fs::copy_file(path, incompatible));
  {
    Handle file(H5Fopen(incompatible.c_str(), H5F_ACC_RDWR, H5P_DEFAULT),
                H5Fclose);
    Word version = 1;
    Data(file.get(), "Seal", 14, false, H5T_STD_U64LE)
        .transfer(true, 1, 1, &version, H5T_NATIVE_UINT64);
  }
  CHECK_THROWS_AS(publish_private(f, 7, incompatible, root, dest),
                  std::runtime_error);
  CHECK(verify_image(f, root) == before);
  verify(f, 7, path, root);
}
void failures(Case& f) {
  CHECK_THROWS_AS(required(f, 8), std::runtime_error);
  CHECK_THROWS_AS(required(f, 0), std::runtime_error);
  CHECK_THROWS_AS(
      capture::layout(Phase::Centers, 7, std::numeric_limits<size_t>::max(), 1,
                      2, 2, 8, 8),
      std::overflow_error);
  const auto plan = FramePlan::read(f.config);
  const OwnerMask::Layout sphere(4, 2, 2);
  OwnerMask spherical(sphere, 1, {0, 0, 0, 0});
  CHECK(spherical.center_at(2) == 6);
  CHECK_THROWS_AS(spherical.center_at(4), std::out_of_range);
  for (size_t i = 4; i <= 11; ++i) {
    auto s = sample(plan, 7);
    s.members[0].result.stop = static_cast<Stop>(i);
    Record r{};
    r.begin();
    CHECK_THROWS_AS(capture::commit(r, s, 7, true, false),
                    std::invalid_argument);
    CHECK(r.fields.empty());
  }
  auto s = sample(plan, 0);
  const auto stream = schema(f, 7)[0];
  Stage stage(stream, layout(f, stream, 7), arena_limit, token(f, 7));
  auto& credits = *stage.credits;
  auto grant = credits.acquire(0, 1).value();
  Target target{credits,     grant, f.id(),
                token(f, 7), 1,     1,
                7,           0,     {stage.queue[0].scratch, 272}};
  Record r{};
  r.begin();
  CHECK_THROWS_AS(capture::commit(r, s, 0, true, true, &target),
                  std::runtime_error);
  s.sphere_columns.reset();
  CHECK_THROWS_AS(capture::commit(r, s, 0, true, false, &target),
                  std::invalid_argument);
  s = sample(plan, 0);
  s.members.front().result.event.reset();
  CHECK_THROWS_AS(capture::commit(r, s, 0, true, false, &target),
                  std::invalid_argument);
  s = sample(plan, 0);
  s.members[0].attempts = 0;
  s.reason = Reason::Pole;
  CHECK_THROWS_AS(capture::commit(r, s, 0, true, false, &target),
                  std::invalid_argument);
  CHECK(r.fields.empty());
  for (auto reason : {Reason::Pole, Reason::NotRequested, Reason::SideFailure,
                      Reason::Mixed, Reason::NotSmooth, Reason::Ambiguous}) {
    s = sample(plan, 7);
    s.reason = reason;
    CHECK_THROWS_AS(capture::commit(r, s, 7, true, false, &target),
                    std::invalid_argument);
  }
  for (auto evidence : {rt::SourceEvidence::EmptySupport,
                        rt::SourceEvidence::SearchedSupport}) {
    s = sample(plan, 7);
    s.members.front().result.evidence = evidence;
    s.members.front().result.visibility = rt::SourceVisibility::Excluded;
    CHECK_THROWS_AS(capture::commit(r, s, 7, true, false, &target),
                    std::invalid_argument);
  }
  s = sample(plan, 0);
  (*s.sphere_columns)[1][6] = std::numeric_limits<double>::infinity();
  CHECK_THROWS_AS(capture::commit(r, s, 0, true, false, &target),
                  std::invalid_argument);
  s = sample(plan, 0);
  s.members.front().result.safe->state[4] =
      std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(capture::commit(r, s, 0, true, false, &target),
                  std::invalid_argument);
  s.members.clear();
  CHECK_THROWS_AS(capture::commit(r, s, 0, true, false, &target),
                  std::invalid_argument);
  ++target.grant.header.generation;
  CHECK_THROWS_AS(target.check(Phase::Centers), std::invalid_argument);
  target.grant = grant;
  // Fail inside the actual tile transaction. No cursor advance or second
  // provider invocation is permitted for the failed authorization.
  TileState tile{};
  const auto& c = f.config;
  auto& e = example_provider;
  const Provider provider{e.selected,      e.center, e.direct, e.check_pixel,
                          e.after_service, e.probe,  e.finish, inject};
  auto attempt = [&](Kind kind) {
    return tile.advance(c, 0, 0, 0, Message{c, c.generation, 0, 0, 0, 0, kind},
                        provider);
  };
  attempt(Kind::Prepare);
  current = &target;
  fail_before_commit = true;
  produced = 0;
  CHECK_THROWS_AS(attempt(Kind::Centers), std::runtime_error);
  current = nullptr;
  fail_before_commit = false;
  CHECK(tile.live->cursor == 0);
  CHECK(tile.live->records.at(0).state == Record::State::Failed);
  CHECK_THROWS_AS(attempt(Kind::Centers), std::invalid_argument);
  CHECK(produced == 1);
  credits.cancel();
  CHECK_THROWS_AS(target.check(Phase::Centers), std::invalid_argument);
  CHECK(!credits.outstanding());
}
// Optional sealed test input. Read only the typed witness and score records.
// No launch or renderer provider is involved in this adapter.
Config clip_config() {
  PhysicalFrame f{};
  f.width = f.height = 1;
  f.horizontal = 90.;
  f.eligible = 8;
  f.event.position = {10., 0., 0.};
  orient(f, {20., 0., 0.}, {0., 0., 1.}, {});
  Config c{1, 1,   1, f.decision(1), 9711, 1, 113,
           0, 512, 0, 2147483648UL,  6,    1, 0};
  ensure(c.frame == 7472744181132831228ULL);
  c.policy = StencilPolicy::Regenerate;
  c.direct = {DirectBudget::Kind::Fraction, 1, 8};
  auto& s = c.snapshot;
  s.frame = std::make_shared<PhysicalFrame>(f);
  s.operation = Operation::Render;
  s.compact = s.quiet = true;
  s.image = ImageOptions{"images", "demo", "front", "preview", frame, 1};
  s.image->rendering = screen_tiles::Rendering{15};
  s.retention = RetentionPlan::bind(*s.image, s.operation, c.frame, 0);
  return c;
}
struct WitnessReader {
  std::ifstream input;
  explicit WitnessReader(const Path& path) : input(path) {
    input.exceptions(std::ios::failbit | std::ios::badbit);
  }
  void tag(const char* name) {
    std::string text;
    input.width(32);
    input >> text;
    ensure(text == name);
  }
  Word word() {
    Word value{};
    input >> value;
    return value;
  }
  double number() {
    const auto value = std::bit_cast<double>(word());
    ensure(std::isfinite(value));
    return value;
  }
  void numbers(auto& values) {
    for (auto& value : values)
      value = number();
  }
  rt::EventSample read(size_t key, bool center) {
    tag("sample");
    ensure(word() == frame && word() == key);
    rt::EventSample sample{};
    auto& m = sample.members.emplace_back();
    auto& r = m.result;
    sample.reason = center ? Reason::Valid : Reason::NotRequested;
    r.stop = Stop::Source;
    r.visibility = rt::SourceVisibility::Reached;
    r.evidence = rt::SourceEvidence::Crossing;
    m.attempts = 1;
    ensure(word() == Word(sample.reason) && word() == Word(r.stop) &&
           word() == Word(r.visibility) && word() == Word(r.evidence) &&
           word() == m.attempts);
    for (auto* point : {&r.event, &r.safe}) {
      tag("present");
      auto& p = point->emplace();
      p.epoch = number();
      numbers(p.state);
    }
    if (center) {
      for (auto& column : sample.sphere_columns.emplace()) {
        tag("column");
        numbers(column);
      }
    } else
      tag("unavailable");
    // Compact sky and axes only satisfy the existing commit validation.
    tag("compact");
    ensure(word() == (center ? key : key + 1) && word() == 0 && word() == 0);
    numbers(m.sky.emplace());
    if (center) {
      numbers(sample.screen.direction);
      for (auto& axis : sample.screen.tangents)
        numbers(axis);
      for (auto& axis : sample.jacobian.emplace())
        numbers(axis);
      ensure(word() == 0);
    }
    return sample;
  }
};
struct Clip final : Observation {
  std::array<rt::EventSample, 2> samples{};
  std::array<Score, 8> scores{};
  Word observation = 0;
  explicit Clip(const Path& path) : Observation(clip_config(), 5) {
    WitnessReader in(path);
    in.tag("witness_bytes");
    ensure(in.word() > 0);
    samples[0] = in.read(0, true);
    std::array<Priority, 8> ranking{};
    Byte bits = 0;
    for (size_t q = 0; q < scores.size(); ++q) {
      in.tag("score");
      ensure(in.word() == q && eligible.at(q));
      const auto chosen = in.word();
      ensure(chosen <= 1 && in.word() == 0 && in.word() == 1);
      expected[q] = chosen == 1;
      bits |= static_cast<Byte>(chosen << q);
      auto& s = scores[q];
      s.mixing = in.number();
      s.sigma = in.number();
      s.influence = in.number();
      ensure(s.influence > 0. && *s.sigma > 0.);
      ranking[q] = independent_priority(s, q);
    }
    ensure(bits == 0x80 && std::min_element(ranking.begin(), ranking.end()) ==
                               ranking.begin() + 7);
    choices.push_back(bits);
    samples[1] = in.read(7, false);
    in.tag("image");
    observation = in.word();
    content = in.word();
    ensure(in.word() == 7);
    in.tag("replay");
  }
  void fields(const Byte* row, size_t mask, Phase phase,
              size_t key) const override {
    ensure(mask == 7);
    if (phase == Phase::Priorities) {
      auto bytes = independent_priority(scores.at(key), key);
      ensure(std::equal(bytes.begin(), bytes.end(), row));
      for (size_t i = 25; i < 32; ++i)
        ensure(row[i] == 0);
      return;
    }
    const bool center = phase == Phase::Centers;
    const auto& s = samples[center ? 0 : 1];
    auto same = [&](double x) {
      ensure(get(row) == std::bit_cast<Word>(x));
      row += 8;
    };
    if (center) {
      for (const auto& column : s.sphere_columns.value())
        for (double x : column)
          same(x);
      ensure(get(row) == 1);
      row += 8;
    }
    const auto& r = s.members.front().result;
    for (const auto* p : {&r.event.value(), &r.safe.value()}) {
      same(p->epoch);
      for (double x : p->state)
        same(x);
    }
    ensure(get(row) == 3);
  }
};

void clip_negatives(const Clip& f, const Path& dir, const Path& root) {
  const auto published = dir / "published", dest = dir / "refused";
  const auto proof = verify_image(f, root);
  for (const std::string cause : {"q6", "stale", "duplicate", "missing",
                                  "status", "truncated", "identity"}) {
    const auto path = dir / cause;
    ensure(fs::copy_file(published, path));
    {
      Handle file(H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT), H5Fclose);
      if (cause == "missing" || cause == "truncated") {
        ensure(H5Ldelete(file.get(), "Direct", H5P_DEFAULT) >= 0);
        if (cause == "truncated") {
          Data short_row(file.get(), "Direct", 151, true);
        }
      } else if (cause == "identity") {
        Word wrong = proof[0] ^ 1;
        Data(file.get(), "Seal", 14, false, H5T_STD_U64LE)
            .transfer(true, 8, 1, &wrong, H5T_NATIVE_UINT64);
      } else {
        // Recompute the digest to test semantic validation even on a consistent
        // file.
        const bool duplicate = cause == "duplicate";
        const size_t n = duplicate ? 384 : 152;
        Data data(file.get(), duplicate ? "Priorities" : "Direct", n, false);
        std::array<Byte, 384> buf{};
        data.transfer(false, 0, n, buf.data());
        if (duplicate)
          std::copy_n(buf.data(), 48, buf.data() + 48);
        else if (cause == "stale")
          put(buf.data(), frame - 1);
        else if (cause == "q6")
          put(buf.data() + 8, 6);
        else
          put(buf.data() + 144, 0xff03);
        data.transfer(true, 0, n, buf.data());
        Hash digest{};
        digest.append(buf.data(), n);
        Data(file.get(), "Seal", 14, false, H5T_STD_U64LE)
            .transfer(true, duplicate ? 12 : 13, 1, &digest.value,
                      H5T_NATIVE_UINT64);
      }
    }
    CHECK_THROWS_AS(publish_private(f, 7, path, root, dest),
                    std::runtime_error);
    CHECK_FALSE(fs::exists(dest));
  }
  CHECK_THROWS_AS(publish_private(f, 7, dir / "candidate", root, published),
                  fs::filesystem_error);
  CHECK(verify_image(f, root) == proof);
  verify(f, 7, published, root);
}
void archive(const Path& input, const Path& dir) {
  rt::EventDispatch denied(false);
  denied.start = -1.;
  const Clip f(input / "witness");
  const auto root = input / "image";
  ensure(fs::create_directory(dir));
  ensure(verify_image(f, root)[0] == f.observation);
  verify(f, 7, input / "published", root);
  CHECK_THROWS_AS(verify(f, 7, input / "published", root, required(f, 7) - 1),
                  std::runtime_error);
  Writer writer(f, 7, dir / "candidate", exact_limit(f, 7, dir));
  for (size_t stage = 0; stage < 3; ++stage) {
    writer.start(stage);
    auto& sink = writer.sink.value();
    for (size_t key = 0; key < domain(f, sink.stream.phase); ++key) {
      if (!wanted(f, sink.stream.phase, key))
        continue;
      auto out = sink.reserve(0);
      if (stage == 1)
        out.copy_priority(key, f.scores.at(key));
      else {
        Record record{};
        record.begin();
        capture::commit(record, f.samples.at(stage / 2), key, stage == 0, false,
                        &out);
      }
      sink.handoff(out);
    }
    writer.end(stage);
  }
  writer.finish(root, dir / "published");
  clip_negatives(f, dir, root);
  verify(f, 7, input / "published", root);
  CHECK((denied.start == -1. && denied.end == 0.));
  size_t bytes = 0;
  for (const auto& s : schema(f, 7))
    bytes += s.rows * s.stride;
  CHECK(bytes == 808);
  std::printf("ARCHIVE C=1 N=8 K=1 q=7 bytes=%zu original=%zu written=%zu\n",
              bytes, size_t(fs::file_size(input / "published")),
              size_t(fs::file_size(dir / "published")));
}

// Compare the exact geometry and capture layouts before constructing any
// larger owner fixture. This is arithmetic only, with no companion allocation.
void forecast(size_t w, size_t h, size_t positive, size_t peak) {
  const OwnerMask::Layout grid(w, h, 7, 90., true);
  const auto cells = grid.cells(), n = grid.plane()->eligible(), k = n / 10;
  CHECK(n == positive);
  size_t need = 0;
  for (auto phase : {Phase::Centers, Phase::Priorities, Phase::Direct}) {
    const auto model = capture::layout(phase, 7, cells, k, 2, 2, chunk, chunk);
    need = std::max(need, model.bytes());
    if (screen_tiles::test_trace() || measuring)
      std::printf(
          "PLAN w=%zu h=%zu tiles=%zu C=%zu N=%zu K=%zu phase=%zu coverage=%zu "
          "bytes=%zu limit=%zu\n",
          w, h, grid.count(), cells, n, k, size_t(phase), model.coverage,
          model.bytes(), arena_limit);
  }
  CHECK(need == peak);
  CHECK((need <= arena_limit) == (w == 18));
}

// Admission only. Neither an accepted plan nor a refusal starts an owner.
void preflight(const Path& path, size_t w, size_t h, size_t expected_rows,
               const std::array<size_t, 3>& expected_bytes) {
  const auto before = produced;
  const OwnerMask::Layout grid(w, h, 7, 90., true);
  const auto k = grid.plane()->eligible() / 10;
  const auto config = configuration(0, k, w, h);
  check_coverage(grid.cells());
  const auto limit =
      *std::max_element(expected_bytes.begin(), expected_bytes.end());
  {
    const Case original(config, Budget::Original);
    if (limit <= arena_limit)
      admit(original, 7, arena_limit);
    else {
      CHECK_THROWS_AS(Writer(original, 7, path, arena_limit),
                      std::runtime_error);
      CHECK_THROWS_AS(Writer(original, 7, path, limit), std::runtime_error);
    }
  }
  const Case f(config, Budget::Comparison);
  size_t bytes = 0;
  const auto streams7 = schema(f, 7);
  for (size_t j = 0; j < streams7.size(); ++j) {
    const auto& s = streams7[j];
    const auto model = layout(f, s, 7);
    CHECK(model.bytes() == expected_bytes[j]);
    bytes = retention::add(bytes, retention::multiply(s.rows, s.stride));
  }
  CHECK(bytes == expected_rows);
  CHECK(required(f, 7) == limit);
  admit(f, 7, limit);
  CHECK_THROWS_AS(Writer(f, 7, path, limit - 1), std::runtime_error);
  CHECK_THROWS_AS(Writer(f, 7, path, comparison_limit + 1), std::runtime_error);
  CHECK_FALSE(fs::exists(path));
  CHECK(produced == before);
  if (screen_tiles::test_trace() || measuring)
    std::printf(
        "ADMIT width=%zu C=%zu N=%zu K=%zu rowsB=%zu alignedC=%zu exact=%zu "
        "old=%s short=refused files=0 produced=0\n",
        w, grid.cells(), f.config.keys(), k, bytes,
        capture::aligned(grid.cells()), limit,
        limit <= arena_limit ? "accepted" : "refused");
}

void storage(const char* point, const Tiles& tiles, const Case& f) {
  if (!measuring)
    return;
  decltype(tiles.front().storage()) totals{};
  size_t used = 0, capacity = 0;
  const auto add = [&](const auto& v) {
    used += v.size() * sizeof(*v.data());
    capacity += v.capacity() * sizeof(*v.data());
  };
  for (const auto& tile : tiles) {
    const auto item = tile.storage();
    for (size_t i = 0; i < item.size(); ++i)
      for (size_t j = 0; j < 2; ++j)
        totals[i][j] += item[i][j];
    add(tile.output.means);
    add(tile.output.omega);
    add(tile.output.unknown);
    add(tile.output.assessment);
    add(tile.output.causes);
  }
  std::printf("AUX point=%s tiles=%zu choices=%zu/%zu output=%zu/%zu", point,
              tiles.capacity() * sizeof(TileState), f.choices.size(),
              f.choices.capacity(), used, capacity);
  for (size_t i = 0; i < totals.size(); ++i)
    std::printf(" cat%zu=%zu/%zu", i, totals[i][0], totals[i][1]);
  std::printf("\n");
  memory(point);
}
void measured(const std::string& mode, const Path& dir) {
  ensure(mode == "image" || mode == "companion");
  measuring = true;
  memory("baseline");
  {
    const auto* size = std::getenv("SPECTRE_TEST_OWNER_PAIR");
    const bool medium = size && std::string(size) == "64x36";
    ensure(!size || medium || std::string(size) == "18x11");
    const size_t width = medium ? 64 : 18, height = medium ? 36 : 11;
    const OwnerMask::Layout grid(width, height, 7, 90., true);
    const auto n = grid.plane()->eligible();
    Case f(configuration(0, n / 10, width, height),
           size ? Budget::Comparison : Budget::Original);
    Tiles tiles(f.owners.count());
    const auto need = required(f, 7);
    admit(f, 7, need);
    std::printf(
        "GEOMETRY width=%zu height=%zu C=%zu N=%zu K=%zu ceiling=%zu "
        "required=%zu digitCount=%zu\n",
        width, height, grid.cells(), n, f.k, ceiling(f), need, f.digits.size());
    std::printf(
        "ORACLE object=%zu digits=%zu eligibleBits=%zu/%zu "
        "expectedBits=%zu/%zu sample=%zu member=%zu target=%zu writer=%zu "
        "sink=%zu stage=%zu\n",
        sizeof(f), f.digits.capacity() * sizeof(Priority), f.eligible.size(),
        f.eligible.capacity(), f.expected.size(), f.expected.capacity(),
        sizeof(rt::EventSample), sizeof(rt::EventMember), sizeof(Target),
        sizeof(Writer), sizeof(Sink), sizeof(Stage));
    storage("fixture", tiles, f);
    run(f, tiles, mode == "image" ? 0 : 7, dir / mode);
    storage("closed", tiles, f);
  }
  memory("teardown");
  measuring = false;
  CHECK(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_FILE) == 0);
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.OwnerCapture",
                  "[Unit][Parallel]") {
  const auto dir =
      fs::temp_directory_path() /
      ("ScreenTiles-owners-" +
       std::to_string(
           std::chrono::steady_clock::now().time_since_epoch().count()));
  REQUIRE(fs::create_directory(dir));
  if (const auto* mode = std::getenv("SPECTRE_TEST_OWNER_MEMORY")) {
    measured(mode, dir);
    return;
  }
  forecast(18, 11, 2312, 35648);
  forecast(64, 36, 20839, 45504);
  forecast(256, 144, 304440, 331584);
  preflight(dir / "small-refused", 18, 11, 235848, {35648, 16448, 26432});
  preflight(dir / "medium-refused", 64, 36, 2056728, {38016, 35520, 45504});
  CHECK_THROWS_AS(check_coverage(38480), std::runtime_error);
  CHECK_THROWS_AS(check_coverage(std::numeric_limits<size_t>::max()),
                  std::overflow_error);
  CHECK_THROWS_AS(retention::multiply(std::numeric_limits<size_t>::max(),
                                      sizeof(capture::CenterRow)),
                  std::overflow_error);
  Tiles tiles{};
  if (screen_tiles::test_trace() || measuring)
    std::printf(
        "TYPED_ABI destination=%zu sink=%zu oracle=%zu tile=%zu record=%zu "
        "sample=%zu\n",
        sizeof(Target), sizeof(Sink), sizeof(Case), sizeof(TileState),
        sizeof(Record), sizeof(rt::EventSample));
  if (const char* path = std::getenv("SPECTRE_TEST_COMPANION_ARCHIVE"))
    archive(path, dir / "clip");
  Case first(0, 231);
  failures(first);
  run(first, tiles, 0, dir / "off");
  for (size_t mask = 1; mask <= 7; ++mask) {
    Case f(0, 231);
    Tiles fresh{};
    auto root = dir / std::to_string(mask);
    run(f, fresh, mask, root);
    CHECK(f.choices == first.choices);
    CHECK(f.content == first.content);
    if (mask == 7) {
      negative(f, root);
      Case next(1, 231);
      run(next, fresh, 7, dir / "next");
      CHECK_THROWS_AS(verify(next, 7, root / "published", root / "image"),
                      std::runtime_error);
    }
  }
  Case empty(0, 0);
  Tiles fresh{};
  run(empty, fresh, 7, dir / "zero");
  CHECK(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_FILE) == 0);
}
}  // namespace owner_case
}  // namespace

// Use the same typed center injection as the companion, stopping at the
// selection barrier. No writer, direct phase, probe or physical provider.
screen_tiles::Config screen_tiles::test::inject_margin(
    std::array<TileState, 6>& tiles) {
  const auto c = owner_case::configuration(0, 231);
  const auto& e = example_provider;
  const Provider provider{e.selected,    e.center,          e.direct,
                          e.check_pixel, e.after_service,   e.probe,
                          e.finish,      owner_case::inject};
  owner_case::produced = 0;
  for (auto kind :
       {Kind::Prepare, Kind::Centers, Kind::Publish, Kind::Render}) {
    for (auto tile : owner_case::group_order) {
      Message msg{c, c.generation, 0, tile, 0, 0, kind};
      for (size_t step = 0;; ++step) {
        ensure(step < 5000);
        const auto dest = msg.destination;
        msg = tiles.at(dest).advance(c, dest, 0, 0, std::move(msg), provider);
        if (msg.kind == Kind::Done)
          break;
        ensure(msg.kind == Kind::Pull || msg.kind == Kind::Reply ||
               msg.kind == Kind::ContinueBatch);
      }
    }
  }
  ensure(owner_case::produced == 330);
  Selection selection(c.frame, c.generation, c.keys(), 231);
  for (size_t round = 0; !selection.complete; ++round) {
    ensure(round < 26);
    Histogram sum{selection.round};
    for (auto t : owner_case::group_order)
      sum = Combine{}(sum, tiles[t].contribute(c, t, selection.round));
    selection.accept(sum, tiles.size());
  }
  return c;
}
