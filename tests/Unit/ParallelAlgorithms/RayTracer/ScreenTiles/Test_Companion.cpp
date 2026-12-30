// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenTiles/Capture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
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
  Data(file.handle.get(), "ManifestChecksum", 1, false, H5T_STD_U64LE)
      .transfer(false, 0, 1, &manifest, H5T_NATIVE_UINT64);
  return {stable(actual), digest, manifest};
}

struct Stream {
  Phase phase;
  const char* name;
  size_t rows, stride;
  bool active;
};
auto streams(size_t mask, size_t k) {
  return std::array<Stream, 3>{
      {{Phase::Centers, "Centers", 330,
        16UL + (mask & 1 ? 120 : 0) + (mask & 4 ? 136 : 0), bool(mask & 5)},
       {Phase::Priorities, "Priorities", 2312, 48, bool(mask & 2)},
       {Phase::Direct, "Direct", k, 152, bool(mask & 4)}}};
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
    used += ((n + 63) / 64) * 64;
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
  Stage(const Stream& s, const capture::Layout& l, size_t limit, Word binding)
      : arena(l.bytes(), limit) {
    size_t packet = 64 + chunk * s.stride;
    for (auto& p : queue) {
      p.scratch = arena.take(chunk * s.stride);
      for (auto& copy : p.copies)
        copy = arena.take(packet);
    }
    coverage = arena.take(s.phase == Phase::Centers ? 330 : 2640);
    writer = arena.take(packet);
    reader = arena.take(packet);
    page = arena.take(4096);
    auto* slots = reinterpret_cast<Credits::Slot*>(arena.take(256));
    std::uninitialized_value_construct_n(slots, 2);
    ensure(arena.used == arena.capacity && s.stride == l.stride);
    credits.emplace(std::span<Credits::Slot>(slots, 2), l, limit, s.phase,
                    binding, 1, 1, chunk);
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
  Data data(file.handle.get(), s.name, s.rows * s.stride, true);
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
        std::printf("IMAGE_PROGRESS grants=2\n");
      }
      if (fault == Fault::Lost || fault == Fault::Cancel) {
        c.cancel();
        c.release(a.queue[1].grant);
        ensure(c.outstanding() == 1);
        if (fault == Fault::Lost) {
          for (size_t tick = 0; tick < 32; ++tick)
            ensure(c.outstanding() == 1);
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
  std::printf("CACHE writing=%d current=%zu limit=%zu entries=%d\n",
              int(file.writing), current, limit, entries);
  file.handle.close();
}
void verify(const Fixture& f, size_t mask, const Path& path, const Path& root) {
  ensure(mask > 0 && mask <= 7);
  ensure(required(f, mask) <= arena_limit);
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
  for (const auto& s : streams(mask, f.k)) {
    if (s.active) {
      ++links;
      Data data(file.handle.get(), s.name, s.stride * s.rows, false);
      Hash digest{};
      if (s.rows) {
        const auto model = layout(f, s, mask);
        Stage a(s, model, model.bytes(), f.decision());
        size_t rows = 0, q = 0;
        while (rows < s.rows) {
          size_t count = std::min(chunk, s.rows - rows);
          data.transfer(false, rows * s.stride, count * s.stride, a.reader);
          digest.append(a.reader, count * s.stride);
          for (size_t j = 0; j < count; ++j) {
            while (q < 2640 && !wanted(f, s.phase, q))
              ++q;
            ensure(q < 2640);
            oracle(a.reader + j * s.stride, mask, s.phase, q++);
          }
          rows += count;
        }
        for (; q < 2640; ++q)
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
  std::printf("CACHE writing=%d current=%zu limit=%zu entries=%d\n",
              int(file.writing), current, limit, entries);
  file.handle.close();
}
void publish_private(const Fixture& f, size_t mask, const Path& path,
                     const Path& root, const Path& dest) {
  verify(f, mask, path, root);
  fs::create_hard_link(path, dest);
}

enum class Status { Unrequested, Incomplete, Verified };
Status lookup(const Fixture& f, size_t mask, const Path& dest,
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
    std::printf("REFUSED %s\n", cause);
  }
  for (auto fault : {Fault::Owner, Fault::Interrupt, Fault::Cancel}) {
    auto path = dir / ("fault-" + std::to_string(static_cast<int>(fault)));
    CHECK_THROWS_AS(stage(f, 7, path, root, fault), std::runtime_error);
    CHECK(lookup(f, 7, refused, root) == Status::Incomplete);
    std::printf("FAULT %d incomplete\n", static_cast<int>(fault));
  }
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
    std::printf(
        "PUBLISHED mask=%zu size=%zu observation=%lu pixels=%lu manifest=%lu\n",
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
  std::printf("CONTROLS stage=%zu fixture=%zu\n", sizeof(Stage),
              sizeof(Fixture));
  CHECK(H5Fget_obj_count(H5F_OBJ_ALL, H5F_OBJ_FILE) == 0);
}
}  // namespace
