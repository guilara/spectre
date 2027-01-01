// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ColoredCheckerboard.hpp"
#ifdef SPECTRE_SCREEN_STELLAR
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarPlan.hpp"
#endif
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <limits>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <utility>
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenMath.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CompactImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/GroupedImage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/LiveFrame.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerCapture.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"

namespace screen_tiles {
namespace {
using namespace ray_tracing;
using namespace ray_tracing::screen;
using namespace ray_tracing::screen::diffuse;
using A = SourceAssessment;
using Light = std::optional<Colors>;
void check(bool condition,
           const char* reason = "ScreenTiles validation failed") {
  if (!condition)
    throw std::invalid_argument(reason);
}
double now() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}
uint64_t bits(double x) { return std::bit_cast<uint64_t>(x); }
uint64_t mix(uint64_t z) {
  z ^= z >> 30;
  z *= 0xbf58476d1ce4e5b9ULL;
  z ^= z >> 27;
  z *= 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}
size_t index_of(const Ids& ids, size_t key) {
  auto i = std::lower_bound(ids.begin(), ids.end(), key);
  check(i != ids.end() && *i == key, "Unexpected screen ID");
  return static_cast<size_t>(i - ids.begin());
}
Ids cells(const Ids& keys) {
  Ids result;
  for (auto q : keys)
    if (result.empty() || result.back() != q / 8)
      result.push_back(q / 8);
  return result;
}
size_t stride(Stream s) {
  switch (s) {
    case Stream::Rebuild:
    case Stream::Forward:
      return 21;
    case Stream::Boundary:
      return 1;
    case Stream::Reverse:
      return 2;
    case Stream::Direct:
      return 5;
    default:
      throw std::invalid_argument("Unknown screen stream");
  }
}
void append(std::vector<double>& data, const Vector& v) {
  data.insert(data.end(), v.begin(), v.end());
}
void terminal(std::vector<double>& data, const Terminal& t) {
  data.push_back(static_cast<double>(t.assessment));
  data.push_back(static_cast<double>(t.stop));
  append(data, t.sky);
}
Terminal decode(const double* v) {
  check(v[0] >= 0 && v[0] <= 3 && v[0] == std::floor(v[0]) && v[1] >= 0 &&
        v[1] <= static_cast<double>(PhotonStop::Ambiguous) &&
        v[1] == std::floor(v[1]));
  return {static_cast<A>(static_cast<int>(v[0])),
          static_cast<PhotonStop>(static_cast<int>(v[1])),
          {v[2], v[3], v[4]}};
}
Center unpack(const double* v, bool physical) {
  auto vec = [&](size_t i) { return Vector{v[i], v[i + 1], v[i + 2]}; };
  check(v[20] == static_cast<double>(DerivativeReason::Valid) ||
        v[20] == static_cast<double>(DerivativeReason::Missing) ||
        (physical && v[20] >= 0 &&
         v[20] <= static_cast<double>(DerivativeReason::Ambiguous) &&
         v[20] == std::floor(v[20])));
  return {decode(v),
          vec(5),
          {vec(8), vec(11)},
          {vec(14), vec(17)},
          static_cast<DerivativeReason>(static_cast<int>(v[20]))};
}
// Bind a sparse terminal stream to the complete, ordered subscription.
uint64_t reply_checksum(const Message& msg) {
  uint64_t hash = mix(msg.config.frame);
  if (msg.stream == Stream::Rebuild) {
    hash = mix(hash ^ static_cast<size_t>(Kind::Correct));
    hash = mix(hash ^ static_cast<size_t>(msg.stream));
    hash = mix(hash ^ static_cast<size_t>(msg.kind));
    hash = mix(hash ^ msg.config.snapshot.attempt);
    hash = mix(hash ^ msg.config.snapshot.retention.binding());
  }
  for (auto x :
       {msg.generation, msg.source, msg.destination, msg.ordinal, msg.count})
    hash = mix(hash ^ x);
  for (auto q : msg.ids)
    hash = mix(hash ^ q);
  for (auto b : msg.decisions)
    hash = mix(hash ^ b);
  for (auto v : msg.data)
    hash = mix(hash ^ bits(v));
  return hash;
}

void serve(const Partition& l, const TileState& state, Message& msg,
           const Provider& provider) {
  check(msg.ids.size() == msg.count && msg.count <= msg.config.chunk &&
            msg.data.empty() &&
            std::is_sorted(msg.ids.begin(), msg.ids.end()) &&
            std::adjacent_find(msg.ids.begin(), msg.ids.end()) == msg.ids.end(),
        "Malformed screen request");
  msg.data.reserve(stride(msg.stream) * msg.count);
  const bool direct = state.live && msg.stream == Stream::Direct;
  if (direct) {
    check(state.next == Kind::Correct || state.next == Kind::Release);
    msg.decisions.resize((msg.count + 7) / 8);
  }
  for (size_t j = 0; j < msg.ids.size(); ++j) {
    const auto k = msg.ids[j];
    check((msg.stream == Stream::Direct ? l.sample_owner(k) : l.owner(k)) ==
              msg.destination,
          "Wrong screen owner");
    if (msg.stream == Stream::Reverse) {
      check(state.live || state.next == Kind::Render ||
            state.next == Kind::Prepare);
      auto i = index_of(state.boundary, k);
      msg.data.push_back(state.values.at(2 * i));
      msg.data.push_back(state.values.at(2 * i + 1));
    } else if (state.live) {
      if (direct) {
        if (!state.live->selected(k))
          continue;
        msg.decisions[j / 8] |= static_cast<uint8_t>(1U << (j % 8));
      }
      const auto& row = state.live->payload(k, msg.stream);
      if (l.plane()) {
        const auto t = decode(row.data());
        check(t.stop <= PhotonStop::SupportEnd &&
                  ((t.stop == PhotonStop::Source) ==
                   (t.assessment == A::Crossing)),
              "Missing or inconsistent perspective terminal");
      }
      msg.data.insert(msg.data.end(), row.begin(),
                      row.begin() + static_cast<ptrdiff_t>(stride(msg.stream)));
    } else if (msg.stream == Stream::Direct) {
      check(provider.selected(msg.config.mode, k));
      terminal(msg.data, provider.direct(msg.config, k));
    } else {
      auto a = provider.center(l, k);
      if (msg.stream == Stream::Boundary) {
        msg.data.push_back(static_cast<double>(a.result.assessment));
        continue;
      }
      terminal(msg.data, a.result);
      append(msg.data, a.launch);
      for (auto v : a.axes)
        append(msg.data, v);
      for (auto v : a.columns)
        append(msg.data, v);
      msg.data.push_back(static_cast<double>(a.reason));
    }
  }
  msg.kind = Kind::Reply;
  std::swap(msg.source, msg.destination);
  msg.idle = !state.work;
  if (direct || msg.stream == Stream::Rebuild)
    msg.checksum = reply_checksum(msg);
}
}  // namespace
Partition Config::layout() const {
#ifdef SPECTRE_SCREEN_STELLAR
  if (stellar_request)
    return Partition(width, height, side, 60., true);
#endif
  const auto& f = snapshot.frame;
  return Partition(width, height, side, f ? f->horizontal : 0., f && f->margin);
}
void Config::check_binding() const {
#ifdef SPECTRE_SCREEN_STELLAR
  if (stellar_request) {
    const auto& r = *stellar_request;
    check(width == r.detector.width && height == r.detector.height &&
              side == 32 && capacity == r.budget &&
              (!r.detector.full || (r.validate && r.inventory.empty())) &&
              !(r.hybrid && r.elliptical),
          "Inconsistent stellar detector or reconstruction");
    check(stars::SamplePlan(r.detector, side).counts().purchases > 0,
          "Empty stellar selection");
    return;
  }
#endif
  snapshot.check_retention(frame);
  if (snapshot.image)
    check(snapshot.frame->decision(direct.limit(keys())) == frame,
          "Retention decision mismatch");
}

void Config::check_successor(const Config& next) const {
  check_binding();
  next.check_binding();
  check(snapshot.image && next.snapshot.image && next.generation > generation &&
            next.generation - generation == 1 && next.upcoming.empty() &&
            snapshot.operation == next.snapshot.operation &&
            snapshot.light_storage == next.snapshot.light_storage &&
            snapshot.image->run == next.snapshot.image->run &&
            snapshot.image->camera == next.snapshot.image->camera &&
            snapshot.image->sequence == next.snapshot.image->sequence &&
            snapshot.image->rendering == next.snapshot.image->rendering &&
            snapshot.image->frame < next.snapshot.image->frame,
        "Invalid retention successor");
}

void Config::pup(PUP::er& p) {
  p | width;
  p | height;
  p | side;
  p | frame;
  p | generation;
  p | frames;
  p | seed;
  p | shuffle;
  p | chunk;
  p | reverse;
  p | capacity;
  p | mode;
  p | verify;
  p | fault;
  p | policy;
  p | direct.kind;
  p | direct.value;
  p | direct.denominator;
  p | snapshot;
  p | upcoming;
#ifdef SPECTRE_SCREEN_STELLAR
  bool has_stars = stellar_request.has_value();
  p | has_stars;
  if (has_stars) {
    if (p.isUnpacking())
      stellar_request.emplace();
    stellar_request->pup(p);
  } else {
    stellar_request.reset();
  }
#endif
  if (p.isUnpacking()) {
    check_binding();
    for (const auto& s : upcoming) {
      check(s.frame && s.image, "Missing pending image");
      s.check_retention(s.frame->decision(direct.limit(s.frame->keys())));
    }
  }
}
void Totals::pup(PUP::er& p) {
  p | pixels;
  p | keys;
  p | taps;
  p | selected;
  p | dirty;
  p | strict;
  p | scalar;
  p | image;
  p | geometry;
  p | weight;
  p | mixing;
  p | area_mixing;
  p | compute;
  p | elapsed;
  p | service;
  p | storage;
  p | request_buffers;
  p | packets;
  p | records;
  p | bytes;
  p | remote;
  p | inactive;
  p | cross_packets;
  p | cross_bytes;
}
void Message::pup(PUP::er& p) {
  p | config;
  p | generation;
  p | source;
  p | destination;
  p | ordinal;
  p | count;
  p | kind;
  p | stream;
  p | pe;
  p | node;
  p | idle;
  p | service;
  if (stream == Stream::Rebuild) {
    check(config.snapshot.rebuild_light() &&
          (kind == Kind::Pull || kind == Kind::Reply));
    p | checksum;
  }
  if (kind == Kind::Install) {
    check(ids.empty() && data.empty());
  } else {
    p | ids;
    p | data;
  }
  if (kind == Kind::Done)
    p | totals;
  if (kind == Kind::Done && ordinal == static_cast<size_t>(Kind::Rays) &&
      config.snapshot.image) {
    size_t n = decisions.size();
    p | n;
    check(n == OwnerMask::payload_size(config.layout(), source));
    decisions.resize(n);
    p(decisions.data(), n);
    p | checksum;
  } else if (kind == Kind::Install ||
             (kind == Kind::Reply && config.mode >= 4 &&
              stream == Stream::Direct)) {
    size_t n = decisions.size();
    p | n;
    if (kind == Kind::Install) {
      check(config.mode >= 4 &&
            (config.snapshot.frame ||
             (config.width == 256 && config.height == 128)) &&
            config.side <= 128 &&
            n == OwnerMask::payload_size(config.layout(), destination));
    } else {
      check(count <= 512 && n == (count + 7) / 8);
    }
    decisions.resize(n);
    if (n)
      p(decisions.data(), n);
    p | checksum;
  } else if (kind == Kind::Done &&
             ordinal == static_cast<size_t>(Kind::Install))
    p | checksum;
}
size_t Message::bytes() const {
  PUP::sizer p;
  const_cast<Message*>(this)->pup(p);
  return p.size();
}
void TileState::pup(PUP::er& p) {
  check((!work && !probe && !live && output.omega.empty()) || p.isSizing(),
        "Active screen migration disabled");
  p | generation;
  p | next;
  p | boundary;
  p | values;
}
bool Controller::advance_frame(Config& c, size_t previous) {
  if (!published || previous != c.generation) {
    return false;
  }
  check(!output && generation == previous + 1 && stage == Kind::Release &&
        !selection && !ranking && !selected_target && choices.empty());
  if (!pending.empty()) {
    Config next = c;
    next.snapshot = pending.back();
    check(next.snapshot.frame != nullptr, "Missing pending frame");
    ++next.generation;
    next.frame = next.snapshot.frame->decision(next.direct.limit(next.keys()));
    c.check_successor(next);
  }
  auto remaining = std::move(pending);
  *this = Controller{};
  if (remaining.empty()) {
    return false;
  }
  c.snapshot = std::move(remaining.back());
  remaining.pop_back();
  pending = std::move(remaining);
  ++c.generation;
  c.frame = c.snapshot.frame->decision(c.direct.limit(c.keys()));
  return true;
}
void Controller::pup(PUP::er& p) {
#ifdef SPECTRE_SCREEN_STELLAR
  check(!stellar_run || p.isSizing(), "No migration during stellar run");
#endif
  check((!ranking && !selection && !selected_target && !output &&
         choices.empty() && !published && (pending.empty() || !generation)) ||
        p.isSizing());
  p | generation;
  p | pending;
  p | completed;
  p | committed;
  p | stage;
  p | owners;
  p | seen;
  p | slots;
  p | excluded;
  p | results;
  p | start;
}
size_t Config::validate(size_t workers, bool distributed, size_t reserved,
                        size_t pending_slots, LaneStorage* lane) const {
  check_binding();
  if (snapshot.frame) {
    check(distributed && frames == 1 && !fault && shuffle <= 2 && !reverse &&
              verify == (snapshot.operation != Operation::Validate),
          "Invalid physical execution plan");
    validate_physical(*this);
  }
  check(workers >= 1 && reserved < workers &&
            ((snapshot.frame && snapshot.frame->horizontal != 0.) ||
             (width >= 4 && width % 2 == 0 && height >= 2)) &&
            side > 0 && (side <= 64 || (mode >= 5 && side == 128)) && frame &&
            generation && frames && frames <= 16 &&
            generation <= std::numeric_limits<size_t>::max() - frames &&
            (shuffle <= 1 || (mode >= 5 && shuffle <= 3)) && reverse <= 1 &&
            chunk && chunk <= 512 &&
            (snapshot.frame || mode <= 2 ||
             ((mode == 4 || mode == 5 || mode == 6) && width == 256 &&
              height == 128 &&
              (side == 64 ||
               (mode >= 5 && (side == 16 || side == 32 || side == 128))) &&
              chunk == 512 && frames == 1 && verify && !fault) ||
             (mode == 3 && width == 256 && height == 128 &&
              (side == 32 || side == 64) && !verify)) &&
            verify <= 1 && fault <= 2,
        "Invalid ScreenTiles configuration");
  check(std::getenv("SPECTRE_SCREEN_STENCIL") == nullptr,
        "Remove SPECTRE_SCREEN_STENCIL and use ScreenTiles.StencilPolicy");
  Partition l(width, height, side);
  if (!snapshot.attempt || snapshot.recover >= snapshot.attempt ||
      (snapshot.recover && snapshot.operation != Operation::Synthetic) ||
      (!snapshot.region && !snapshot.image && snapshot.attempt != 1))
    throw std::invalid_argument("Invalid Grouped attempt");
  check(!snapshot.compact || snapshot.frame != nullptr);
  check(!verify || snapshot.compact || l.cells() <= 196608,
        "ScreenTiles verification or tile limit exceeded");
  check(!distributed || mode >= 4);
  if (snapshot.image) {
    if (!snapshot.compact || snapshot.region || snapshot.recover || side > 32 ||
        !snapshot.image->slots || snapshot.image->slots > 64 ||
        l.count() > 65536 || width > 65536 || height > 65536 ||
        width * height > image::max_visible_keys / 8 ||
        snapshot.frame->centers() - width * height >
            image::max_exterior_keys / 8)
      throw std::invalid_argument("Image layout or execution limits exceeded");
  }
  auto storage = plan_storage(width, height, side, workers, reserved, policy,
                              mode < 4      ? StorageModel::Streaming
                              : distributed ? StorageModel::Radix
                                            : StorageModel::Legacy,
                              chunk, direct, snapshot.frame.get(),
                              snapshot.compact, snapshot.region, &snapshot,
                              std::max(pending_slots, upcoming.capacity()));
  if (lane)
    *lane = storage.lane;
  return storage.admit(capacity);
}
Ids Config::placement(size_t workers, const Ids& excluded) const {
#ifdef SPECTRE_SCREEN_STELLAR
  if (stellar_request) {
    stars::admit(capacity, workers, 1);
    check(excluded.empty(), "Stellar rendering requires all local PEs");
    check_binding();
    if (stellar_request->detector.full)
      return {0};
    Ids owners(6);
    for (size_t i = 0; i < owners.size(); ++i)
      owners[i] = i % workers;
    return owners;
  }
#endif
  validate(workers, mode >= 4, excluded.size());
  if (direct.kind != DirectBudget::Kind::Legacy) {
    const auto request = FramePlan::read(*this);
    validate(workers, request.distributed, excluded.size());
  }
  Ids eligible;
  for (size_t i = 0; i < workers; ++i)
    if (std::find(excluded.begin(), excluded.end(), i) == excluded.end())
      eligible.push_back(i);
  check(eligible.size() == workers - excluded.size());
  if (snapshot.frame && snapshot.operation == Operation::Validate)
    return {eligible.front()};
  Ids owners(Partition(width, height, side).count());
  for (size_t i = 0; i < owners.size(); ++i)
    owners[i] = eligible[i % eligible.size()];
  if (shuffle == 3)
    return cost_placement(FramePlan::read(*this).costs, eligible);
  if (shuffle == 2) {
    for (size_t i = 0; i < owners.size(); ++i)
      owners[i] = eligible[i * eligible.size() / owners.size()];
  }
  if (shuffle == 1) {
    std::mt19937_64 rng(seed);
    std::shuffle(owners.begin(), owners.end(), rng);
  }
  return owners;
}

namespace {
// Only a controller-issued Install or first Select follows the global
// Render barrier. A locally parked tile may still owe both kinds of data.
void retire_centers(TileState& state, size_t tile) {
  auto& frame = *state.live;
  const auto& f = frame.plan.snapshot.frame;
  const auto count =
      Partition(frame.plan.width(), frame.plan.height(), frame.plan.side,
                f ? f->horizontal : 0., f && f->margin)
          .owned(tile)
          .size();
  check(!frame.completed_centers && frame.pending.empty() &&
        frame.records.size() == count);
  for (const auto& [id, record] : frame.records)
    check(id < frame.plan.population() &&
          record.state == Record::State::Complete &&
          record.fields.size() == 21);
  if (frame.plan.snapshot.rebuild_light()) {
    // Transfer nodes only after the last Reverse join.
    static_assert(sizeof(Results) + sizeof(frame.centers) + 32 <= 128);
    auto service = std::make_shared<Results>();
    service->swap(frame.records);
    frame.centers = std::move(service);
  } else {
    frame.records.clear();
  }
  frame.completed_centers = count;
  frame.served.clear();
  Ids{}.swap(state.boundary);
  std::vector<double>{}.swap(state.values);
}

bool measuring() {
  static const bool enabled = std::getenv("SPECTRE_SCREEN_STORAGE") != nullptr;
  return enabled;
}

void sample(const TileState& state, size_t tile, const char* phase) {
  if (!measuring())
    return;
  const auto data = state.storage();
  std::ostringstream line;
  for (auto pair : data)
    line << ',' << pair[0] << ',' << pair[1];
  std::printf("STORAGE,%.12f,%zu,%zu,%s%s\n", now(), state.generation, tile,
              phase, line.str().c_str());
}
}  // namespace

// One stop-and-wait stream. A response consumes exactly the current credit.
// Request ordinals remain canonical even when issued in reverse.
struct Workspace {
  Partition layout;
  size_t tile;
  double start = now();
  double issued = 0.;
  size_t request_bytes = 0;
  Totals stats{};
  std::optional<Stencil> stencil{};
  bool regenerate = false;
  bool quiet;
  const Stencil& geometry() const { return stencil.value(); }
  void interval(const char* operation, double begin, size_t scratch = 0) const {
    if (!quiet && measuring())
      std::printf("GEOMETRY,%zu,%s,%.12f,%.12f,%zu,%zu\n", tile, operation,
                  begin, now(), stencil ? stencil->storage() : 0, scratch);
  }
  void park(bool rebuild) {
    check(stencil.has_value() && stream == Stream::Reverse && !plan);
    const double begin = !quiet && measuring() ? now() : 0.;
    if (regenerate)
      stencil.reset();
    if (rebuild) {
      std::vector<Light>{}.swap(light);
      std::vector<Vector>{}.swap(colored);
      check(light.capacity() == 0 && colored.capacity() == 0);
    }
    interval("park", begin);
  }
  void restore(bool rebuild) {
    check(regenerate == !stencil.has_value());
    if (regenerate) {
      const double begin = !quiet && measuring() ? now() : 0.;
      const auto targets = layout.pixels(tile);
      stencil.emplace(layout, targets);
      interval("rebuild", begin, targets.capacity() * sizeof(size_t));
    }
    check((rebuild ? light.capacity() == 0
                   : geometry().keys().size() == light.size()) &&
          geometry().pixels().size() == pixels.size());
  }
  Ids keys{}, halo{};
  std::vector<double> values{};
  std::optional<Receipts> plan{};
  Stream stream = Stream::Boundary;
  size_t cursor = 0;
  std::vector<Light> light{};
  // One extra triple per shared key only for the painted sky.
  std::vector<Vector> colored{};
  DiffuseSignals signals{};
  Rendering rendering = historical;  // Fixed diagnostic and replay layouts.
  std::vector<unsigned char> assessments{};
  std::vector<diffuse::Prediction> predictions{};
  std::vector<Score> scores{};
  std::vector<Mixture> mixtures{};
  std::vector<Pixel> pixels{};
  Workspace(bool silent, const Partition& l, size_t id, const Ids& targets,
            bool primary = false, StencilPolicy policy = StencilPolicy::Retain)
      : layout(l),
        tile(id),
        regenerate(policy == StencilPolicy::Regenerate),
        quiet(silent) {
    const double begin = !quiet && measuring() ? now() : 0.;
    stencil.emplace(layout, targets);
    interval(primary ? "initial" : "boundary", begin);
  }
  void prepare(const Config& c, size_t gen, Stream pass, Ids ids) {
    keys = std::move(ids);
    stream = pass;
    cursor = 0;
    values.assign(keys.size() * stride(stream), 0.);
    plan.emplace(layout,
                 Route{c.frame, gen,
                       stream == Stream::Direct ? Pass::Direct : Pass::Centers,
                       0, tile, 0},
                 keys, c.chunk);

    if (!quiet)
      stats.storage = std::max(
          stats.storage,
          geometry().storage() + keys.capacity() * 8 + values.capacity() * 8 +
              scores.capacity() * sizeof(Score) +
              predictions.capacity() * sizeof(diffuse::Prediction) +
              light.capacity() * sizeof(Light) +
              colored.capacity() * sizeof(Vector) +
              mixtures.capacity() * sizeof(Mixture) +
              pixels.capacity() * sizeof(Pixel) + halo.capacity() * 8);
  }
  // Called only on the last reply, after receive has copied its payload.
  void close_pass() {
    check(plan && cursor == plan->requests().size(), "Pending screen receipt");
    plan.reset();
  }
  void discard_inputs() {
    check(!plan);
    Ids{}.swap(keys);
    std::vector<double>{}.swap(values);
  }
  const Chunk& current(const Config& c) const {
    check(plan.has_value(), "Closed screen pass");
    const auto& v = plan.value().requests();
    check(cursor < v.size(), "No outstanding screen credit");
    return v.at(c.reverse ? v.size() - 1 - cursor : cursor);
  }
  Message request(const Config& c, size_t gen, int pe, int node) {
    auto& r = current(c);
    Message msg{c,
                gen,
                tile,
                r.route.source,
                r.route.chunk,
                r.keys.size(),
                Kind::Pull,
                stream,
                pe,
                node};
    msg.ids = r.keys;
    if (stream == Stream::Rebuild)
      msg.checksum = reply_checksum(msg);
    stats.request_buffers += !msg.ids.empty();
    request_bytes = msg.bytes();
    stats.bytes[static_cast<size_t>(stream)] += request_bytes;
    issued = quiet ? 0. : now();
    if (!quiet && measuring())
      std::printf("ISSUED,%.12f,%zu,%zu,%zu\n", issued, tile,
                  msg.ids.size() * 8, msg.ids.capacity() * 8);
    return msg;
  }
  bool receive(const Message& msg, int pe, int node) {
    if (!quiet && measuring())
      std::printf("ARRIVAL,%.12f,%zu\n", now(), tile);
    const auto& r = current(msg.config);
    const bool sparse = stream == Stream::Direct && msg.config.mode >= 4;
    size_t selected = msg.count;
    if (sparse) {
      check(msg.count == r.keys.size() &&
            msg.decisions.size() == (msg.count + 7) / 8 &&
            msg.checksum == reply_checksum(msg));
      if (msg.count % 8)
        check((msg.decisions.back() >> (msg.count % 8)) == 0);
      selected = 0;
      for (auto b : msg.decisions)
        selected += static_cast<size_t>(std::popcount(b));
    }
    check(msg.kind == Kind::Reply && msg.stream == stream &&
              msg.source == r.route.source && msg.ordinal == r.route.chunk &&
              msg.ids == r.keys && msg.count == r.keys.size() &&
              msg.data.size() == stride(stream) * selected,
          "Unexpected or duplicate screen reply");
    if (stream == Stream::Rebuild)
      check(msg.checksum == reply_checksum(msg), "Invalid light reply");
    const size_t i = static_cast<size_t>(stream);
    // Sizing also checks the PUP payload. Keep it independent of logging.
    const auto reply_bytes = msg.bytes();
    stats.packets[i]++;
    if (!quiet && msg.config.mode >= 4)
      std::printf("RECEIPT,%zu,%zu,%zu,%zu,%zu,%zu,%d,%d,%.12g,%.12g,%zu\n",
                  msg.generation, msg.source, tile, i, msg.ordinal, msg.count,
                  msg.pe, pe, now() - issued, msg.service,
                  request_bytes + reply_bytes);
    stats.service += msg.service;
    stats.bytes[i] += reply_bytes;
    stats.records[i] += msg.count;
    if (msg.idle)
      stats.inactive[i] += msg.count;
    if (pe != msg.pe) {
      ++stats.cross_packets[i];
      stats.cross_bytes[i] += request_bytes + reply_bytes;
    }
    if (pe != msg.pe && msg.count) {
      if (!quiet && (msg.config.verify || tile == 0) && stats.remote[i] == 0)
        std::printf("REMOTE,%zu,%zu,%zu,%zu,%zu,%zu,%d,%d,%d,%d,%zu,%zu,%d\n",
                    msg.generation, i, msg.source, tile, msg.ordinal,
                    msg.ids.front(), msg.pe, msg.node, pe, node, msg.count,
                    reply_bytes, int(msg.idle));
      stats.remote[i] += msg.count;
    }
    size_t j = 0;
    if (sparse && !quiet) {
      // Record the exact subscription result, including negative decisions.
      std::string flags;
      flags.reserve(2 * msg.decisions.size());
      for (auto b : msg.decisions) {
        constexpr char hex[] = "0123456789abcdef";
        flags.push_back(hex[b >> 4]);
        flags.push_back(hex[b & 15]);
      }
      std::printf("SUBSET,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%s\n",
                  msg.generation, msg.source, tile, msg.ordinal, selected,
                  msg.decisions.capacity(), keys.capacity(), values.capacity(),
                  request_bytes, reply_bytes, flags.c_str());
    }
    for (size_t k = 0; k < msg.count; ++k) {
      const auto offset = index_of(keys, msg.ids[k]) * stride(stream);
      if (sparse && !(msg.decisions[k / 8] & (1U << (k % 8)))) {
        // Outside the assessment enum. Incomplete is a real replacement.
        values[offset] = -1.;
        continue;
      }
      if (sparse)
        check(msg.data[j] >= 0.);
      std::copy_n(msg.data.data() + j, stride(stream), values.data() + offset);
      j += stride(stream);
    }
    return ++cursor == plan->requests().size();
  }
  void publish(TileState& state) {
    std::vector<A> classes;
    for (auto q : geometry().keys()) {
      auto x = values.at(index_of(keys, q / 8));
      check(x >= 0 && x <= 3 && x == std::floor(x));
      classes.push_back(static_cast<A>(static_cast<int>(x)));
    }
    state.values.resize(2 * state.boundary.size());
    for (size_t i = 0; i < state.boundary.size(); ++i) {
      auto m = geometry().mixture(i, classes);
      state.values[2 * i] = m.denominator;
      state.values[2 * i + 1] = m.mixed;
    }
    if (!quiet)
      sample(state, tile, "published");
    if (!quiet && measuring())
      std::printf("TEMP,%.12f,%zu,%zu,%zu\n", now(), tile,
                  classes.size() * sizeof(A), classes.capacity() * sizeof(A));
  }
  Ids center_union() const {
    auto ids = cells(geometry().keys());
    for (auto p : layout.owned(tile)) {
      ids.push_back(p);
      for (auto k : neighbors(layout, p))
        ids.push_back(k);
    }
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    return ids;
  }
  void subscribe(const Config& c, size_t gen, const LiveFrame& live) {
    const double begin = !quiet && measuring() ? now() : 0.;
    Ids subscriptions;
    for (auto q : geometry().keys())
      if (layout.sample_owner(q) != tile || live.selected(q))
        subscriptions.push_back(q);
    prepare(c, gen, Stream::Direct, std::move(subscriptions));
    interval("subscribe", begin);
  }
  Center center(size_t p, bool physical) const {
    return unpack(values.data() + 21 * index_of(keys, p), physical);
  }
  void predict_light(bool physical, bool compact, std::vector<A>* classes) {
    const auto& ids = geometry().keys();
    check(light.empty() && !plan);
    light.reserve(ids.size());
    static_assert(sizeof(Light) <= 80);
    if (stream == Stream::Rebuild)
      check(assessments.size() == ids.size() && classes == nullptr &&
            light.capacity() <= 8 * 36 * 36);
    if (rendering.contains(Sky::ColoredCheckerboard))
      colored.resize(ids.size());
    if (stream == Stream::Rebuild)
      check(colored.capacity() <= 8 * 36 * 36);
    for (auto q : ids) {
      auto x = reconstruct(layout, q, center(q / 8, physical));
      if (classes) {
        predictions.push_back(x);
        classes->push_back(x.assessment);
        if (compact)
          assessments.push_back(static_cast<unsigned char>(x.assessment));
      } else {
        check(assessments.at(light.size()) ==
              static_cast<unsigned char>(x.assessment));
      }
      if (!colored.empty() && x.excursion)
        colored[light.size()] = colored_checkerboard(x.sky);
      light.push_back(x.excursion ? Light(signals(x.sky))
                      : layout.plane() && x.assessment == A::ModelAbsent
                          ? Light(Colors{})
                          : Light{});
    }
    check(light.size() == ids.size());
  }
  void forward(const TileState& state) {
    const bool physical = state.live && state.live->plan.snapshot.frame;
    auto donor = [&](size_t p) { return center(p, physical); };
    std::vector<A> classes;
    auto& qids = geometry().keys();
    const bool compact = state.live && state.live->plan.snapshot.compact;
    if (compact)
      assessments.reserve(qids.size());
    predictions.reserve(qids.size());
    if (state.live && state.live->plan.snapshot.image)
      rendering = state.live->plan.snapshot.image->rendering;
    signals = {rendering.contains(Sky::CelestialDirection),
               rendering.contains(Sky::BlackWhiteCheckerboard),
               rendering.contains(Sky::AnalyticGalacticPlane)};
    predict_light(physical, compact, &classes);
    if (state.live && state.live->plan.snapshot.rebuild_light())
      check(light.capacity() <= 8 * 36 * 36 &&
            colored.capacity() <= 8 * 36 * 36 &&
            assessments.capacity() <= 8 * 36 * 36);
    auto& pix = geometry().pixels();
    const auto owned = layout.owned(tile);
    scores.reserve(8 * owned.size());
    for (auto p : owned) {
      auto n = neighbors(layout, p);
      auto s = donor_score(
          donor(p), {donor(n[0]), donor(n[1]), donor(n[2]), donor(n[3])});
      for (size_t j = 0; j < 8; ++j) {
        auto score = s;
        const auto x = p < layout.width() * layout.height()
                           ? predictions.at(index_of(qids, 8 * p + j))
                           : reconstruct(layout, 8 * p + j, donor(p));
        if (x.excursion)
          score.severity =
              std::max(score.severity.value_or(0.), *x.excursion / .01);
        scores.push_back(score);
      }
    }
    for (size_t i = 0; i < pix.size(); ++i) {
      mixtures.push_back(geometry().mixture(i, classes));
      pixels.push_back(geometry().filter(i, light));
      stats.area_mixing += pixels.back().omega * mixtures.back().mixed;
    }
    auto support = layout.pixels(tile, 2);
    std::set_difference(support.begin(), support.end(), pix.begin(), pix.end(),
                        std::back_inserter(halo));
    if (layout.plane()) {
      std::erase_if(halo, [&](size_t p) {
        const auto taps = layout.plane()->occurrences(p);
        return std::none_of(taps.begin(), taps.end(), [&](auto e) {
          return layout.sample_owner(e.key) == tile;
        });
      });
    }
    if (!quiet)
      sample(state, tile, "forward");
    if (!quiet && measuring())
      std::printf("TEMP,%.12f,%zu,%zu,%zu\n", now(), tile,
                  classes.size() * sizeof(A) + support.size() * 8,
                  classes.capacity() * sizeof(A) + support.capacity() * 8);
  }
  void transpose() {
    const double begin = !quiet && measuring() ? now() : 0.;
    Stencil outer(layout, keys);
    interval("outer", begin, outer.storage());
    if (!quiet)
      stats.storage += outer.storage();
    if (!quiet && measuring())
      std::printf("TEMP,%.12f,%zu,%zu,%zu\n", now(), tile,
                  outer.logical_bytes(), outer.storage());
    const auto owned = layout.owned(tile);
    size_t local = 0, remote = 0;
    for (auto p : layout.pixels(tile, 2)) {
      const bool mine = layout.owner(p) == tile;
      if (!mine && (remote >= keys.size() || keys[remote] != p))
        continue;
      auto& s = mine ? geometry() : outer;
      auto j = mine ? local++ : remote++;
      check(s.pixels().at(j) == p);
      Mixture m =
          mine ? mixtures[j] : Mixture{values.at(2 * j), values.at(2 * j + 1)};
      transpose_row(layout, tile, p, s.taps(j), s.keys(), m, scores, false,
                    owned);
    }
    check(local == pixels.size() && remote == keys.size());
    if (!quiet && measuring())
      std::printf("TEMP,%.12f,%zu,0,0\n", now(), tile);
  }
  size_t digit = 0;
  size_t sent = 0;
  Message send_scores(const Config& c, int pe, int node) {
    check(sent + c.chunk <= scores.size());
    Message packet{c,    c.generation, tile,         0,
                   sent, c.chunk,      Kind::Scores, Stream::Reverse,
                   pe,   node};
    packet.data.reserve(c.chunk * 5);
    for (size_t i = 0; i < c.chunk; ++i) {
      const auto& s = scores.at(sent++);
      packet.data.insert(packet.data.end(),
                         {double(s.boundary), s.influence, s.mixing,
                          s.sigma.value_or(NAN), s.severity.value_or(NAN)});
    }
    return packet;
  }
  void baseline(size_t gen, bool physical_plane) const {
    std::ofstream file;
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.open(std::string(physical_plane ? "render_baseline_" : "baseline_") +
                  std::to_string(gen) + "_" + std::to_string(tile),
              std::ios::binary);
    auto write = [&](double v) {
      file.write(reinterpret_cast<const char*>(&v), sizeof(v));
    };
    for (size_t i = 0; i < pixels.size(); ++i) {
      auto p = geometry().pixels()[i];
      const auto& pixel = pixels[i];
      write(double(p));
      write(pixel.omega);
      write(pixel.unknown);
      for (auto a : {pixel.preview_zero, pixel.intensity, pixel.flux})
        for (double x : a)
          write(x);
      for (size_t q = 8 * p; q < 8 * p + 8; ++q) {
        const auto& x = predictions.at(index_of(geometry().keys(), q));
        for (double v : x.sky)
          write(v);
        write(x.excursion.value_or(NAN));
        write(double(x.assessment));
      }
    }
    file.close();
  }
  void finish(const Config& c, size_t gen, const Provider& provider,
              TileState& state);
};
void Workspace::finish(const Config& c, size_t gen, const Provider& provider,
                       TileState& state) {
  const auto* live = state.live.get();
  const auto& ids = geometry().keys();
  if (provider.owner_scores)
    provider.owner_scores(scores.data(), scores.size());
  if (provider.before_correction && c.snapshot.compact)
    for (size_t i = 0; i < ids.size(); ++i)
      provider.before_correction(ids[i], assessments.at(i),
                                 light.at(i) ? light[i]->data() : nullptr);
  std::vector<bool> changed(ids.size());
  for (size_t j = 0; j < keys.size(); ++j) {
    if (live && values[5 * j] == -1.)
      continue;
    auto k = index_of(ids, keys[j]);
    changed[k] = true;
    const auto answer = decode(values.data() + 5 * j);
    if (c.snapshot.compact)
      assessments.at(k) = static_cast<unsigned char>(answer.assessment);
    light[k] = replacement({keys[j], {}, Status::Completed, answer}, signals);
    if (!colored.empty())
      colored[k] = answer.assessment == A::Crossing
                       ? colored_checkerboard(answer.sky)
                       : Vector{};
  }
  discard_inputs();
  if (!quiet)
    sample(state, tile, "refilter");
  std::ofstream file;
  const bool comparison = c.verify && !c.snapshot.compact;
  std::optional<compact_image::Shard> shard;
  if (c.snapshot.compact && !c.snapshot.image)
    shard.emplace(c, tile);
  if (comparison) {
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.open(
        std::string(layout.plane() && c.snapshot.operation == Operation::Render
                        ? "render_tile_"
                        : "tile_") +
            std::to_string(gen) + "_" + std::to_string(tile),
        std::ios::binary);
  }
  std::vector<double> buffer;
  const bool streaming = live && live->plan.distributed;
  if (c.mode >= 5)
    buffer.reserve(85 * (streaming ? 1 : pixels.size()));
  if (!quiet && measuring())
    std::printf("TEMP,%.12f,%zu,%zu,%zu\n", now(), tile,
                (changed.size() + 7) / 8,
                (changed.capacity() + 7) / 8 + buffer.capacity() * 8 +
                    (live ? pixels.size() : 0));
  double output_time = 0.;
  auto write = [&](double v) {
    if (c.mode >= 5) {
      buffer.push_back(v);
      return;
    }
    file.write(reinterpret_cast<const char*>(&v), sizeof(v));
  };
  const auto r = layout.rectangle(tile);
  check(pixels.size() == r.width * r.height);
  if (c.snapshot.image) {
    check(rendering == c.snapshot.image->rendering);
    state.output.means.reserve(pixels.size() * rendering.count());
  }
  bool traced = false;
  std::string dirty_pixels;
  if (live && !quiet)
    dirty_pixels.reserve(pixels.size());
  for (size_t i = 0; i < pixels.size(); ++i) {
    auto p = geometry().pixels()[i];
    auto x = p % c.width, y = p / c.width;
    check(x == r.x + i % r.width && y == r.y + i / r.width &&
          layout.owner(p) == tile);
    auto taps = geometry().taps(i);
    if (!quiet && layout.plane() && std::getenv("SPECTRE_SCREEN_INCIDENCE")) {
      for (auto [j, w] : taps)
        std::printf("INCIDENCE,%zu,%zu,%zu,%.17g,%d\n", tile, p, ids[j], w,
                    int(changed[j]));
    }
    stats.taps += taps.size();
    bool dirty = false;
    for (auto entry : taps)
      if (changed[entry.key]) {
        dirty = true;
        if (!quiet && !traced && c.verify &&
            layout.sample_owner(ids[entry.key]) != tile) {
          std::printf("CORRECT,%zu,%zu,%zu,%zu,%zu\n", gen, tile, p,
                      ids[entry.key], layout.sample_owner(ids[entry.key]));
          traced = true;
        }
      }
    auto pixel = dirty ? geometry().filter(i, light) : pixels[i];
    stats.pixels++;
    if (provider.corrected_pixel)
      provider.corrected_pixel(p, dirty, pixel);
    stats.dirty += dirty;
    if (live && !quiet)
      dirty_pixels.push_back(dirty ? '1' : '0');
    stats.strict += pixel.unknown == 0.;
    check((layout.plane() ||
           std::abs(pixel.preview_zero[0] + pixel.unknown - 1.) < 1.e-12) &&
          pixel.denominator == mixtures[i].denominator);
    uint64_t hash = mix(p) ^ bits(pixel.unknown);
    for (size_t j = 0; j < 8; ++j) {
      check(std::isfinite(pixel.preview_zero[j]) &&
            std::isnan(pixel.intensity[j]) == (pixel.unknown > 0.) &&
            std::isnan(pixel.flux[j]) == (pixel.unknown > 0.));
    }
    const Vector rgb = colored.empty() ? Vector{}
                                       : filter_colored(taps, light, colored,
                                                        pixel.denominator);
    rendering.components([&](size_t j, const char*) {
      const double v = j < 8 ? pixel.preview_zero[j] : rgb[j - 8];
      check(std::isfinite(v));
      hash = mix(hash ^ bits(v));
      if (c.snapshot.image)
        state.output.means.push_back(v);
    });
    stats.image ^= hash;
    if (!live &&
        (x == 0 || x == c.width - 1 || x == 31 || x == 63 || x == 64 ||
         x == c.width / 2 || x == 127 || x == 128) &&
        (y == 0 || y == c.height - 1 || y == 32 || y == 63 || y == 64 ||
         y == c.height / 2)) {
      provider.check_pixel(c.mode, layout, p, pixel);
      ++stats.scalar;
    }
    if (shard || c.snapshot.image) {
      std::array<double, 4> fractions{};
      for (auto [j, w] : taps)
        fractions.at(assessments.at(j)) += w / pixel.denominator;
      if (shard)
        shard->append(p, pixel, fractions);
      else {
        auto& out = state.output;
        out.omega.push_back(pixel.omega);
        out.unknown.push_back(pixel.unknown);
        out.causes.push_back(pixel.unknown == 0.
                                 ? image::Legacy
                                 : image::Legacy | image::Unclassified);
        out.assessment.insert(out.assessment.end(), fractions.begin(),
                              fractions.end());
      }
    }
    if (comparison) {
      write(static_cast<double>(p));
      write(static_cast<double>(taps.size()));
      write(pixel.denominator);
      write(mixtures[i].mixed);
      write(pixel.unknown);
      for (auto a : {pixel.preview_zero, pixel.intensity, pixel.flux})
        for (auto v : a)
          write(v);
    }
    for (size_t j = 0; j < 8; ++j) {
      const auto q = 8 * p + j;
      auto& s = scores[8 * i + j];
      const bool bought =
          live ? live->selected(q) : provider.selected(c.mode, q);
      check(layout.sample_owner(q) == tile && s.influence > 0 &&
            changed[index_of(ids, q)] == bought);
      stats.keys++;
      stats.selected += bought;
      stats.weight += s.influence;
      stats.mixing += s.mixing;
      stats.geometry ^= mix(q ^ bits(s.influence) ^ mix(bits(s.mixing)) ^
                            bits(s.sigma.value_or(-1.)));
      if (comparison) {
        write(static_cast<double>(q));
        write(s.boundary);
        write(s.influence);
        write(s.mixing);
        write(s.sigma.value_or(NAN));
        write(s.severity.value_or(NAN));
        write(changed[index_of(ids, q)]);
      }
    }
    if (streaming && !buffer.empty()) {
      const auto before = quiet ? 0. : now();
      file.write(reinterpret_cast<const char*>(buffer.data()),
                 static_cast<std::streamsize>(buffer.size() * sizeof(double)));
      buffer.clear();
      if (!quiet)
        output_time += now() - before;
    }
  }
  if (layout.plane()) {
    const auto owned = layout.owned(tile);
    for (size_t i = pixels.size(); i < owned.size(); ++i) {
      for (size_t j = 0; j < 8; ++j) {
        const auto q = 8 * owned[i] + j;
        const auto& s = scores[8 * i + j];
        const bool bought = live->selected(q);
        if (s.influence > 0.) {
          ++stats.keys;
          stats.selected += bought;
          stats.weight += s.influence;
          stats.mixing += s.mixing;
          check(changed.at(index_of(ids, q)) == bought);
        } else
          check(!bought);
        if (!quiet)
          std::printf("EXTERIOR,%zu,%zu,%d,%.17g,%.17g,%.17g,%.17g,%d\n", tile,
                      q, int(s.boundary), s.influence, s.mixing,
                      s.sigma.value_or(NAN), s.severity.value_or(NAN),
                      int(bought));
      }
    }
  }
  if (live && !quiet)
    std::printf("DIRTY,%zu,%zu,%s\n", gen, tile, dirty_pixels.c_str());
  if (c.snapshot.region) {
    grouped::stage(c, tile, shard->release(),
                   [&](size_t q) { return live->selected(q); });
  } else if (c.snapshot.image) {
    check(state.output.omega.size() == pixels.size());
  } else if (shard)
    shard->close();
  else if (c.mode >= 5) {
    const auto before = quiet ? 0. : now();
    file.write(reinterpret_cast<const char*>(buffer.data()),
               static_cast<std::streamsize>(buffer.size() * sizeof(double)));
    file.close();
    if (!quiet) {
      if (streaming)
        std::printf("ROW_IO,%zu,%.12g\n", tile, output_time);
      std::printf("WRITE,%zu,%.12f,%.12f,%zu\n", tile, before, now(),
                  buffer.capacity() * sizeof(double));
    }
  } else if (c.verify)
    file.close();
  if (!quiet && measuring())
    std::printf("TEMP,%.12f,%zu,0,0\n", now(), tile);
}

std::array<std::array<size_t, 2>, 15> TileState::storage() const {
  std::array<std::array<size_t, 2>, 15> result{};
  auto add = [&result](size_t i, const auto& v) {
    result[i][0] += v.size() * sizeof(*v.data());
    result[i][1] += v.capacity() * sizeof(*v.data());
  };
  add(0, boundary);
  add(0, values);
  if (live) {
    add(1, live->pending);
    add(1, live->plan.costs);
    for (const auto& item : live->records)
      add(2, item.second.fields);
    result[3].fill(live->records.size() * sizeof(Results::value_type));
    if (live->centers) {
      for (const auto& item : *live->centers)
        add(2, item.second.fields);
      result[3].fill(result[3][0] +
                     live->centers->size() * sizeof(Results::value_type));
    }
    result[4].fill(live->served.size() *
                   sizeof(decltype(live->served)::value_type));
    if (live->mask)
      add(5, live->mask->bytes());
  }
  if (work) {
    if (work->stencil)
      result[6] = {work->geometry().logical_bytes(),
                   work->geometry().storage()};
    add(7, work->keys);
    add(7, work->halo);
    add(8, work->values);
    if (work->plan)
      result[9] = {work->plan->storage(false), work->plan->storage(true)};
    add(10, work->predictions);
    add(11, work->light);
    add(11, work->colored);
    add(12, work->scores);
    add(13, work->mixtures);
    add(14, work->pixels);
  }
  return result;
}

void TileState::cancel_correction() {
  work.reset();
  live.reset();
  output = {};
  // Keep the generation closed, including late requests and replies.
  next = Kind::Release;
}

Histogram TileState::contribute(const Config& c, size_t tile, const Round& r) {
  check(next == Kind::Select && live && live->plan.distributed && work &&
        r.population == c.keys() && work->tile == tile && r.frame == c.frame &&
        r.generation == generation && r.target == live->plan.count &&
        r.digit == ((r.target == 0 || r.target == r.population)
                        ? r.prefix.size()
                        : work->digit));
  auto h = scan(r, work->layout, tile, work->scores, live->mask);
  if (work->digit == 0)
    retire_centers(*this, tile);
  ++work->digit;
  if (!c.snapshot.quiet && (work->digit == 1 || live->mask))
    sample(*this, tile, live->mask ? "validated" : "radix");
  if (live->mask) {
    if (auto* file = checkpoint::current(); file && file->rays())
      file->bind_selection(tile, r, work->scores, *live->mask);
    next = Kind::Rays;
    if (!c.snapshot.quiet)
      std::printf("LOCAL,%zu,%zu,%zu,%zu,%lu,%lu\n", generation, tile,
                  live->mask->bytes().capacity(), live->mask->count(),
                  h.decisions, h.fields);
  }
  return h;
}

namespace {
const Workspace& frozen_scores(const TileState& state, size_t tile,
                               size_t generation) {
  const auto& w = state.work;
  check(state.generation == generation && state.next == Kind::Rays &&
        state.live && state.live->plan.distributed && state.live->mask && w &&
        w->tile == tile && state.live->pending.empty() &&
        state.live->records.empty());
  const auto& mask = *state.live->mask;
  check(w->scores.size() == 8 * mask.bytes().size());
  return *w;
}
}  // namespace

std::optional<capture::PriorityRow> capture::next_priority(
    const TileState& state, size_t tile, size_t generation, size_t attempt,
    uint64_t frame, uint64_t binding, size_t& cursor) {
  const auto& w = frozen_scores(state, tile, generation);
  const auto& plan = state.live->plan;
  const auto& s = plan.snapshot;
  check(s.frame && s.image && s.operation == Operation::Synthetic &&
        s.attempt == attempt && s.image->frame == frame &&
        RetentionPlan::bind(*s.image, s.operation,
                            s.frame->decision(plan.count),
                            retention::Refinement)
                .binding() == binding &&
        cursor <= w.scores.size());
  while (cursor < w.scores.size()) {
    const auto i = cursor++;
    const auto& score = w.scores[i];
    if (score.influence == 0.)
      continue;
    const auto q = 8 * state.live->mask->center_at(i / 8) + i % 8;
    check(w.layout.sample_owner(q) == tile && score.influence > 0.);
    return PriorityRow{{frame, q}, priority(score, q)};
  }
  return {};
}

void capture::final_scores(
    const TileState& state, size_t tile, size_t generation,
    const std::function<void(size_t, const Score&)>& visit) {
  const auto& w = frozen_scores(state, tile, generation);
  const auto& mask = *state.live->mask;
  for (size_t i = 0; i < w.scores.size(); ++i) {
    const auto& score = w.scores[i];
    if (score.influence == 0.)
      continue;
    const auto q = 8 * mask.center_at(i / 8) + i % 8;
    check(w.layout.sample_owner(q) == tile && score.influence > 0.);
    visit(q, score);
  }
}

Message TileState::advance(const Config& c, size_t tile, int pe, int node,
                           Message msg, const Provider& provider) {
  const double t = c.snapshot.quiet ? 0. : now();
  const auto l = c.layout();
  check(msg.config == c && msg.destination == tile && tile < l.count(),
        "Wrong screen configuration or destination");
  if (!c.snapshot.quiet && c.mode >= 5 && msg.kind == Kind::Prepare)
    std::printf("READY,%zu,%d,%.12f\n", tile, pe, now());
  check(
      msg.decisions.empty() || msg.kind == Kind::Install ||
      (msg.kind == Kind::Reply && msg.stream == Stream::Direct && c.mode >= 4));
  if (c.mode == 3)
    return provider.probe(*this, c, tile, pe, node, std::move(msg));
  if (msg.kind == Kind::Prepare) {
    check(msg.ids.empty() && msg.data.empty() && next == Kind::Prepare &&
              !work &&
              msg.generation == (generation ? generation + 1 : c.generation) &&
              msg.generation - c.generation < c.frames,
          "Stale screen generation");
    // Attribute the last sample to the retiring generation, before any
    // assignment or reservation can conceal stale backing.
    if (generation && !c.snapshot.quiet && c.snapshot.image)
      sample(*this, tile, "before_reuse");
    generation = msg.generation;
    next = Kind::Publish;
    if (c.mode >= 4) {
      if (l.plane())
        check(c.snapshot.operation == Operation::Synthetic ||
                  c.snapshot.operation == Operation::Render,
              "Unsupported perspective provider");
      live = std::make_shared<LiveFrame>(FramePlan::read(c));
      // Placement has already consumed the weights.
      Ids{}.swap(live->plan.costs);
      next = Kind::Centers;
    }
    Ids{}.swap(boundary);
    boundary.reserve(std::min(c.side * c.side, 8 * c.side));
    std::vector<double>{}.swap(values);
  } else {
    check(generation && msg.generation == generation, "Stale screen packet");
    if (c.snapshot.rebuild_light() ||
        (live && live->plan.snapshot.rebuild_light()))
      check(live && live->plan.snapshot == c.snapshot);
    if (msg.kind == Kind::Pull) {
      check(msg.source < l.count() && msg.pe >= 0 && msg.node >= 0);
      const auto receipt = std::tuple{msg.stream, msg.source, msg.ordinal};
      const bool rebuild = msg.stream == Stream::Rebuild;
      // A 36 x 36 union touches at most nine owners. Only the home
      // owner can need three chunks. Each adjacent strip fits one.
      if (rebuild)
        check(c.snapshot.rebuild_light() && live && live->centers &&
                  msg.count && msg.ordinal < 11 &&
                  msg.checksum == reply_checksum(msg),
              "Invalid light pull");
      if (c.mode >= 4) {
        check(live && (msg.stream == Stream::Direct || rebuild
                           ? (next == Kind::Correct || next == Kind::Release)
                           : !live->completed_centers),
              "Closed screen service");
        check(!live->served.contains(receipt), "Duplicate analytic pull");
      }
      serve(l, *this, msg, provider);
      if (c.mode >= 4)
        live->served.insert(receipt);
      // Track the producer map separately from the independently owned
      // packet. Local delivery can transfer the same buffers by move.
      if (!c.snapshot.quiet && measuring() && live)
        std::printf(
            "SERVICE_BYTES,%.12f,%zu,%zu,%zu,%zu,%zu\n", now(), tile,
            msg.destination,
            live->served.size() * sizeof(decltype(live->served)::value_type),
            msg.ids.size() * 8 + msg.data.size() * 8 + msg.decisions.size(),
            msg.ids.capacity() * 8 + msg.data.capacity() * 8 +
                msg.decisions.capacity());
      msg.service = c.snapshot.quiet ? 0. : now() - t;
      provider.after_service(msg);
      msg.pe = pe;
      msg.node = node;
      return msg;
    }
    if (live && next == Kind::Install) {
      check(msg.kind == next && msg.source == 0 &&
            msg.stream == Stream::Direct && !msg.ordinal && msg.data.empty() &&
            msg.ids.empty() && !live->mask);
      OwnerMask local(l, tile, std::move(msg.decisions));
      check(local.count() == msg.count &&
            local.checksum(c.frame, generation) == msg.checksum);
      retire_centers(*this, tile);
      live->mask.emplace(std::move(local));
      next = Kind::Rays;
      Message ack{c,
                  generation,
                  tile,
                  0,
                  static_cast<size_t>(Kind::Install),
                  msg.count,
                  Kind::Done,
                  Stream::Direct,
                  pe,
                  node};
      ack.checksum = msg.checksum;
      return ack;
    }
    if (live && (next == Kind::Centers || next == Kind::Rays)) {
      auto& a = *live;
      check(c.direct == a.plan.budget, "Stale direct budget");
      c.direct.check_request(c.keys(), a.plan.count);
      auto* file = checkpoint::current();
      if (file && file->restarting() &&
          (next == Kind::Centers || file->restoring_rays())) {
        const bool rays = next == Kind::Rays;
        check(msg.kind == (rays ? Kind::RestoreRays : Kind::Centers) &&
              msg.source == 0 && !msg.ordinal && !msg.count &&
              msg.ids.empty() && msg.data.empty() && msg.decisions.empty() &&
              pe >= 0 && node == 0);
        Message done{
            c, generation, tile,           0,  static_cast<size_t>(next),
            0, Kind::Done, Stream::Direct, pe, node};
        if (rays) {
          file->restore_rays(*this, tile, static_cast<size_t>(pe));
          done.decisions = a.mask->bytes();
          done.checksum = a.mask->checksum(c.frame, generation);
        } else {
          file->restore(*this, tile, static_cast<size_t>(pe));
        }
        done.count = a.records.size();
        return done;
      }
      if (msg.kind == next)
        a.authorize(msg, tile);
      else
        check(msg.kind == Kind::ContinueBatch && msg.source == tile &&
              a.cursor && msg.ordinal == a.cursor &&
              msg.count == static_cast<size_t>(next));
      if (!c.snapshot.quiet && !a.cursor)
        a.started = t;
      const size_t limit = std::min(a.pending.size(), a.cursor + a.plan.batch);
      while (a.cursor < limit) {
        // Keep the consumed map entry on failure. Only a validated
        // commit advances the cursor, so a stale continuation cannot
        // skip a failed key or refund its attempt.
        const auto id = a.pending.at(a.cursor);
        check((next == Kind::Centers
                   ? id < l.cells() && l.owner(id) == tile
                   : id >= l.cells() &&
                         l.sample_owner(id - l.cells()) == tile &&
                         a.selected(id - l.cells())));
        if (next == Kind::Rays)
          check(a.records.size() < a.pending.size() &&
                a.pending.size() <= a.plan.count);
        auto [it, inserted] = a.records.try_emplace(id);
        check(inserted);
        if (c.snapshot.frame)
          check(c.snapshot.operation != Operation::Validate &&
                c.snapshot == a.plan.snapshot);
        if (c.mode == 5 || (c.snapshot.frame &&
                            c.snapshot.operation == Operation::Synthetic)) {
          // Consume the thread-local allowance before invoking the diagnostic.
          // Both nested monitors and a direct integrator entry then fail.
          EventDispatch denied(false);
          denied.start = -1.;
          if (c.mode != 5)
            provider.solve(a.plan, id, generation, tile, pe, it->second);
          else {
            check(provider.replay != nullptr);
            provider.replay(a.replay, tile, id, it->second,
                            c.snapshot.frame ? &a.plan : nullptr);
          }
          check(denied.start == -1. && denied.end == 0.);
        } else
          provider.solve(a.plan, id, generation, tile, pe, it->second);
        check((!c.snapshot.rebuild_light() || next != Kind::Centers ||
               it->second.fields.capacity() <= 32) &&
              it->second.state == Record::State::Complete &&
              it->second.work.attempts == 1 &&
              (next != Kind::Rays || (it->second.fields.size() == 5 &&
                                      it->second.fields.capacity() <= 8)));
        ++a.cursor;
      }
      if (c.mode >= 5) {
        ++a.actions;
        if (!c.snapshot.quiet) {
          const double duration = now() - t;
          a.busy += duration;
          a.longest = std::max(a.longest, duration);
        }
      }
      if (a.cursor < a.pending.size())
        return {c,
                generation,
                tile,
                tile,
                a.cursor,
                static_cast<size_t>(next),
                Kind::ContinueBatch};
      if (c.mode >= 5) {
        if (!c.snapshot.quiet) {
          std::ostringstream tid;
          tid << std::this_thread::get_id();
          std::printf(
              "RUN,%zu,%d,%s,%d,%zu,%zu,%.12f,%.12f,%.12g,%.12g,%zu,%zu,%zu,%"
              "zu\n",
              tile, pe, tid.str().c_str(), int(next), a.cursor, a.actions,
              a.started, now(), a.busy, a.longest, a.records.size(),
              sizeof(Record), a.pending.capacity(),
              a.mask ? a.mask->bytes().capacity() : size_t{0});
        }
        a.longest = a.busy = 0.;
        a.actions = 0;
      }
      Message done{c, generation, tile,           0,  static_cast<size_t>(next),
                   0, Kind::Done, Stream::Direct, pe, node};
      if (next == Kind::Rays) {
        check(a.cursor == a.records.size() && a.cursor == a.mask->count());
        done.count = a.cursor;
        if (c.snapshot.image) {
          done.decisions = a.mask->bytes();
          done.checksum = a.mask->checksum(c.frame, generation);
        }
      }
      if (!c.snapshot.quiet)
        sample(*this, tile, "batch");
      a.cursor = 0;
      Ids{}.swap(a.pending);
      if (next == Kind::Rays)
        a.replay.reset();
      next = next == Kind::Centers ? Kind::Publish : Kind::Correct;
      if (file && next == Kind::Publish) {
        check(pe >= 0);
        file->save(*this, tile, static_cast<size_t>(pe));
        done.count = a.records.size();
      } else if (file && file->rays()) {
        check(pe >= 0);
        file->save_rays(*this, tile, static_cast<size_t>(pe));
      }
      if (!c.snapshot.quiet)
        sample(*this, tile, next == Kind::Publish ? "centers" : "ordinary");
      return done;
    }
    if (live && next == Kind::Release) {
      check(msg.kind == next && !work);
      live.reset();
      if (!c.snapshot.quiet)
        sample(*this, tile, "released");
      next = Kind::Prepare;
      Message done{
          c, generation, tile,           0,  static_cast<size_t>(Kind::Release),
          0, Kind::Done, Stream::Direct, pe, node};
      if (c.snapshot.region)
        done.ids = grouped::verify(c, tile, pe);
      return done;
    }
    if (live && msg.kind == Kind::More) {
      check(next == Kind::More && work && msg.ordinal == work->sent &&
            msg.source == 0);
      if (work->sent < work->scores.size())
        return work->send_scores(c, pe, node);
      next = Kind::Install;
      return {
          c, generation, tile,           0,  static_cast<size_t>(Kind::Render),
          0, Kind::Done, Stream::Direct, pe, node};
    }
    bool complete = false;
    if (msg.kind == Kind::Reply) {
      check(work != nullptr, "Unsolicited screen reply");
      if (msg.count && msg.data.empty() &&
          !(live && msg.stream == Stream::Direct)) {
        const auto& pending = work->current(c).route;
        throw std::runtime_error(
            "Missing screen peer " + std::to_string(pending.source) +
            " frame " + std::to_string(c.frame) + " pass " +
            std::to_string(static_cast<int>(work->stream)) + " chunk " +
            std::to_string(pending.chunk));
      }
      if (work->receive(msg, pe, node)) {
        work->close_pass();
        // Neither the matching route nor any reply field is borrowed.
        Ids{}.swap(msg.ids);
        std::vector<double>{}.swap(msg.data);
        std::vector<uint8_t>{}.swap(msg.decisions);
        switch (work->stream) {
          default:
            throw std::invalid_argument("Unknown screen continuation");
          case Stream::Boundary:
            work->publish(*this);
            if (!c.snapshot.quiet && measuring())
              std::printf("TEMP,%.12f,%zu,0,0\n", now(), tile);
            complete = true;
            next = Kind::Render;
            break;
          case Stream::Forward:
            work->forward(*this);
            if (!c.snapshot.quiet && measuring())
              std::printf("TEMP,%.12f,%zu,0,0\n", now(), tile);
            if (!c.snapshot.quiet && c.mode >= 5)
              std::printf("FORWARD,%zu,%.12f,%.12f,%.12f\n", tile, work->start,
                          t, now());
            work->discard_inputs();
            work->prepare(c, generation, Stream::Reverse,
                          std::move(work->halo));
            Ids{}.swap(work->halo);
            break;
          case Stream::Reverse: {
            if (!c.snapshot.quiet)
              sample(*this, tile, "transpose");
            const double transpose_start =
                !c.snapshot.quiet && measuring() ? now() : 0.;
            work->transpose();
            work->interval("transpose", transpose_start);
            work->discard_inputs();
            if (!c.snapshot.quiet)
              sample(*this, tile, "baseline");
            if (live) {
              const auto before_output = c.snapshot.quiet ? 0. : now();
              if (!c.snapshot.compact)
                work->baseline(generation, l.plane() && c.snapshot.operation ==
                                                            Operation::Render);
              if (!c.snapshot.quiet && c.mode >= 5)
                std::printf(
                    "REVERSE,%zu,%.12f,%.12f,%.12f,%zu,%zu,%zu,%zu,%zu,%zu,%"
                    "zu\n",
                    tile, t, before_output, now(), work->stats.storage,
                    work->geometry().storage(), work->halo.capacity(),
                    work->scores.capacity(), work->predictions.capacity(),
                    work->values.capacity(), work->keys.capacity());
              if (!c.snapshot.quiet)
                work->stats.compute += now() - t;
              std::vector<diffuse::Prediction>{}.swap(work->predictions);
              work->park(c.snapshot.rebuild_light());
              if (!c.snapshot.quiet)
                sample(*this, tile, "parked");
              if (live->plan.distributed) {
                next = Kind::Select;
                return {c,
                        generation,
                        tile,
                        0,
                        static_cast<size_t>(Kind::Render),
                        0,
                        Kind::Done,
                        Stream::Direct,
                        pe,
                        node};
              }
              next = Kind::More;
              return work->send_scores(c, pe, node);
            }
            std::vector<diffuse::Prediction>{}.swap(work->predictions);
            Ids selected;
            for (auto q : work->geometry().keys())
              if (provider.selected(c.mode, q))
                selected.push_back(q);
            work->prepare(c, generation, Stream::Direct, std::move(selected));
            break;
          }
          case Stream::Rebuild:
            check(live && next == Kind::Correct && c.snapshot.rebuild_light());
            work->predict_light(true, true, nullptr);
            work->discard_inputs();
            work->subscribe(c, generation, *live);
            break;
          case Stream::Direct: {
            const double begin = !c.snapshot.quiet && measuring() ? now() : 0.;
            work->finish(c, generation, provider, *this);
            work->interval("finish", begin);
            if (!c.snapshot.quiet && c.mode >= 5)
              std::printf("FILTER,%zu,%.12f,%.12f,%zu,%zu,%zu\n", tile, t,
                          now(), work->stats.storage,
                          work->geometry().storage(), live->served.size());
            complete = true;
            next = live ? Kind::Release : Kind::Prepare;
            break;
          }
        }
      }
    } else {
      if (live && next == Kind::Correct) {
        check(work && msg.kind == next && work->stream == Stream::Reverse);
        if (c.snapshot.rebuild_light()) {
          check(live->centers && msg.source == 0 && !msg.ordinal &&
                !msg.count && msg.ids.empty() && msg.data.empty());
        }
        work->restore(c.snapshot.rebuild_light());
        if (!c.snapshot.quiet)
          sample(*this, tile, "restored");
        if (c.snapshot.rebuild_light()) {
          work->prepare(c, generation, Stream::Rebuild, work->center_union());
          check(work->plan->requests().size() <= 11);
        } else {
          work->subscribe(c, generation, *live);
        }
      } else {
        check(msg.kind == next && !work &&
                  (next == Kind::Publish || next == Kind::Render),
              "Duplicate screen continuation");
        auto pix = l.pixels(tile);
        if (next == Kind::Publish) {
          auto r = l.rectangle(tile);
          for (auto p : pix) {
            auto x = p % c.width - r.x, y = p / c.width - r.y;
            if (x < 2 || x + 2 >= r.width || y < 2 || y + 2 >= r.height)
              boundary.push_back(p);
          }
          work =
              std::make_shared<Workspace>(c.snapshot.quiet, l, tile, boundary);
          work->prepare(c, generation, Stream::Boundary,
                        cells(work->geometry().keys()));
        } else {
          work = std::make_shared<Workspace>(c.snapshot.quiet, l, tile, pix,
                                             live != nullptr, c.policy);
          work->prepare(c, generation, Stream::Forward, work->center_union());
        }
        work->start = t;
      }
    }
    if (!c.snapshot.quiet)
      work->stats.compute += now() - t;
    if (!complete) {
      if (!c.snapshot.quiet && !work->cursor)
        sample(*this, tile,
               work->stream == Stream::Rebuild   ? "rebuild"
               : work->stream == Stream::Forward ? "render"
               : work->stream == Stream::Reverse ? "reverse"
               : work->stream == Stream::Direct  ? "direct"
                                                 : "publish");
      auto request = work->request(c, generation, pe, node);
      return request;
    }
  }
  Message done{c,          generation,       tile, 0,   0, 0,
               Kind::Done, Stream::Boundary, pe,   node};
  if (work) {
    done.ordinal =
        static_cast<size_t>(work->stream == Stream::Boundary ? Kind::Publish
                            : live                           ? Kind::Correct
                                                             : Kind::Render);
    done.stream = work->stream;
    check(!work->plan, "Pending screen receipt");
    done.totals = work->stats;
    if (!c.snapshot.quiet)
      done.totals.elapsed = now() - work->start;
    work.reset();
    if (!c.snapshot.quiet)
      sample(*this, tile, next == Kind::Render ? "strip" : "drained");
  }
  return done;
}
std::vector<Message> Controller::begin(const Config& c, size_t workers,
                                       size_t tiles, const Ids& reserved,
                                       bool report_startup) {
  check(c.upcoming.empty(), "Transfer pending events before begin");
  c.check_binding();
  if (c.snapshot.frame) {
    const auto& s = c.snapshot;
    const auto& f = *s.frame;
    const auto actual =
        c.validate(workers, true, reserved.size(), pending.capacity());
    if (report_startup)
      std::printf("PHYSICAL,1,%lu,%lu,%lu,%zu,%zu,%zu\n", f.trajectory(),
                  f.sampling(), c.frame, f.centers(), c.direct.limit(c.keys()),
                  actual);
    if (report_startup && s.image && s.quiet &&
        (s.operation == Operation::Render ||
         s.operation == Operation::Validate))
      std::printf("ScreenTiles admitted renderer bound=%zu bytes\n", actual);
    if (report_startup && f.horizontal != 0.) {
      std::printf("PERSPECTIVE,%s,%.17g,%s\n",
                  s.operation == Operation::Render      ? "Render"
                  : s.operation == Operation::Synthetic ? "Synthetic"
                                                        : "Validate",
                  f.horizontal, f.margin ? "Margin" : "Clip");
      const auto k = c.direct.limit(c.keys());
      std::printf("EligibleV1,%zu,%zu,%zu,%zu,%zu\n", f.centers(),
                  8 * f.centers(), c.keys(), k, f.centers() + k);
    }
    if (s.operation == Operation::Validate) {
      check(tiles == 1 && owners.empty());
      auto planned = s.planning_workers ? c.validate(s.planning_workers, true,
                                                     0, pending.capacity())
                                        : actual;
      // Validate has no NextFrame. Recheck every pending plan against the
      // actual allocation here. Execution rechecks as each frame becomes
      // active.
      if (!pending.empty()) {
        Config prior = c;
        for (auto i = pending.rbegin(); i != pending.rend(); ++i) {
          Config next = prior;
          next.snapshot = *i;
          check(i->frame != nullptr, "Missing pending frame");
          ++next.generation;
          next.frame = i->frame->decision(next.direct.limit(next.keys()));
          prior.check_successor(next);
          const auto required =
              next.validate(workers, true, reserved.size(), pending.capacity());
          const auto estimate = s.planning_workers
                                    ? next.validate(s.planning_workers, true, 0,
                                                    pending.capacity())
                                    : required;
          planned = std::max(planned, estimate);
          prior = std::move(next);
        }
      }
      if (s.image) {
        std::printf("IMAGE_PLAN,%zu,%zu,%zu\n", c.layout().count(), f.centers(),
                    s.image->slots);
      } else if (s.compact) {
        auto estimate =
            compact_image::plan(c.width, c.height, c.side,
                                s.planning_workers ? s.planning_workers
                                                   : workers - reserved.size());
        if (s.region)
          estimate =
              grouped::plan(c.width, c.height, c.side, s.region,
                            s.planning_workers ? s.planning_workers
                                               : workers - reserved.size());
        std::printf("COMPACT_PLAN,%zu,%zu,%zu,%zu\n", estimate.disk,
                    estimate.memory, estimate.slot, estimate.tiles);
      }
      std::printf("VALIDATED,%zu,%zu,%zu,%zu,%zu\n", c.width, c.height, planned,
                  c.layout().cells() > (1UL << 24) ? 2UL : 1UL,
                  s.compact || c.width * c.height <= 196608 ? 1UL : 0UL);
      return {};
    }
    if (s.region) {
      if (!grouped::begin(c))
        return {};
    } else if (s.image) {
      check(!output, "Duplicate HDF5 observation");
      if (s.operation == Operation::Replay)
        check_outputs(c);
    } else if (s.compact)
      compact_image::begin(c);
    else
      check_outputs(c);
  }
  check(tiles == Partition(c.width, c.height, c.side).count() &&
        owners.empty());
  const auto plan = c.mode >= 4 ? FramePlan::read(c) : FramePlan{};
  auto budget = c.validate(workers, plan.distributed, reserved.size(),
                           pending.capacity());
  if (report_startup && c.mode >= 4) {
    std::printf("BUDGET,C8-r0-v%zu,%s,%zu,%zu,%zu,%zu,%s\n",
                c.layout().cells() > (1UL << 24) ? 2UL : 1UL,
                c.direct.kind == DirectBudget::Kind::Legacy     ? "Legacy"
                : c.direct.kind == DirectBudget::Kind::Absolute ? "Absolute"
                                                                : "Fraction",
                c.direct.value, c.direct.denominator, c.direct.limit(c.keys()),
                plan.count,
                c.snapshot.frame   ? "PhysicalFrame"
                : plan.expected    ? "Radix1"
                : plan.distributed ? "Replay"
                                   : "Legacy");
  }
  excluded = reserved;
  if (report_startup) {
    std::printf("STENCIL,%s,%zu\n",
                c.policy == StencilPolicy::Retain ? "Retain" : "Regenerate",
                workers - excluded.size());
    std::printf("START,%zu,%zu,%zu,%zu,%zu,%zu\n", c.width, c.height, c.side,
                workers, tiles, budget);
    if (!c.snapshot.quiet && c.mode >= 5)
      std::printf("BEGIN,%.12f\n", now());
  }
  if (plan.distributed)
    selection = std::make_shared<Selection>(c.frame, c.generation, c.keys(),
                                            plan.count, plan.expected);
  else if (c.mode >= 4)
    ranking = std::make_shared<FrameRanking>(plan);
  generation = c.generation;
  owners.resize(tiles, workers);
  slots.resize(workers, tiles);
  seen.resize(tiles);
  results.resize(tiles);
  if (!c.snapshot.quiet && measuring())
    std::printf("CONTROL_BYTES,%.12f,%zu,%zu,%zu\n", now(),
                (owners.capacity() + slots.capacity() + seen.capacity()) *
                        sizeof(size_t) +
                    results.capacity() * sizeof(Totals),
                sizeof(Totals), sizeof(Selection));
  start = now();
  std::vector<Message> out;
  for (size_t i = 0; i < std::min(tiles, workers - excluded.size()); ++i)
    out.push_back({c, generation, 0, i});
  return out;
}
std::vector<Message> Controller::accept(const Config& c, const Message& msg,
                                        FrameSink& finish) {
  const size_t n = owners.size(), id = msg.source,
               pe = static_cast<size_t>(msg.pe);
  check(stage != Kind::Select);
  if (c.mode >= 5 && msg.kind == Kind::Done) {
    // Message::pup checks the owner mask even in Quiet mode.
    const auto bytes = msg.bytes();
    if (!c.snapshot.quiet)
      std::printf("ACK,%zu,%d,%zu,%.12f\n", id, int(stage), bytes, now());
  }
  if (msg.kind == Kind::Scores) {
    check(ranking && msg.config == c && generation == msg.generation &&
          stage == Kind::Render && id < n && owners[id] == pe &&
          slots.at(pe) == id && !seen[id]);
    auto ack = ranking->collect(msg);
    const auto score_bytes = msg.bytes();
    const auto ack_bytes = ack.bytes();
    if (!c.snapshot.quiet)
      std::printf("SCORES,%zu,%zu,%zu,%zu,%zu\n", generation, id, msg.ordinal,
                  score_bytes, ack_bytes);
    return {ack};
  }
  check(msg.config == c && msg.ordinal == static_cast<size_t>(stage) &&
            msg.kind == Kind::Done && msg.generation == generation && id < n &&
            pe < slots.size() && seen[id] == 0,
        "Stale or duplicate screen completion");
  if (stage == Kind::Prepare) {
    check(id < completed + slots.size() - excluded.size());
    check(owners[id] == slots.size() || owners[id] == pe);
    owners[id] = pe;
  } else {
    check(owners[id] == pe && slots[pe] == id &&
          msg.stream ==
              (stage == Kind::Publish ? Stream::Boundary : Stream::Direct));
    if (stage == Kind::Centers && checkpoint::current()) {
      check(msg.node == 0 && msg.count == c.layout().owned(id).size(),
            "Invalid completed center set");
    }
    if (stage == Kind::Install)
      check(ranking && msg.destination == 0 && msg.ids.empty() &&
            msg.data.empty() && msg.decisions.empty() &&
            msg.count == results[id].selected &&
            msg.checksum == results[id].geometry);
    if (stage == Kind::Rays) {
      check(selected_target && committed <= *selected_target &&
                msg.count <= *selected_target - committed &&
                msg.count <= 8 * OwnerMask::payload_size(c.layout(), id),
            "Direct commits exceed frame or owner population");
      if (c.snapshot.image)
        collect_mask(c, msg, choices);
      committed += msg.count;
    }
    if (stage == Kind::Release && c.snapshot.region)
      grouped::accept(c, id, msg.ids);
    slots[pe] = n;
    const auto& t = msg.totals;
    if (stage == Kind::Render && ranking)
      check(ranking->received.at(id) == 8 * c.side * c.side);
    if (stage == (c.mode >= 4 ? Kind::Correct : Kind::Render)) {
      auto r = Partition(c.width, c.height, c.side).rectangle(id);
      if (c.mode != 3)
        check(t.pixels == r.width * r.height &&
              (c.layout().plane() ? t.keys >= 8 * t.pixels
                                  : t.keys == 8 * t.pixels));
      if (ranking)
        check(t.selected == results[id].selected);
      results[id] = t;
    }
    if (!c.snapshot.quiet) {
      std::printf("TILE,%zu,%zu,%d,%d,%d,%.9g,%.9g,%zu,%zu,%zu,%lx,%lx,%.9g\n",
                  generation, id, msg.pe, msg.node, int(stage), t.compute,
                  t.elapsed, t.storage, t.request_buffers, t.pixels, t.image,
                  t.geometry, t.service);
      for (size_t j = 0; j < t.packets.size(); ++j)
        if (t.packets[j])
          std::printf("FLOW,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%zu\n",
                      generation, id, j, t.packets[j], t.records[j], t.bytes[j],
                      t.remote[j], t.inactive[j], t.cross_packets[j],
                      t.cross_bytes[j]);
    }
  }
  seen[id] = 1;
  std::vector<Message> out;
  if (++completed == n) {
    if (!c.snapshot.quiet && c.mode >= 5)
      std::printf("END,%d,%.12f\n", int(stage), now());
    for (auto i : slots)
      check(i == n);
    if (stage == Kind::Centers && checkpoint::current() &&
        checkpoint::current()->restarting())
      std::printf("CENTERS_RESTORED_TOTAL,%zu\n", c.layout().cells());
    if (stage == Kind::Rays)
      check(selected_target && committed == *selected_target);
    using Gate = checkpoint::Deadline::Gate;
    if ((stage == Kind::Centers && checkpoint::stop_at(Gate::Centers, *this)) ||
        (stage == Kind::Rays && checkpoint::stop_at(Gate::Rays, *this)))
      return {};
    completed = 0;
    std::fill(seen.begin(), seen.end(), 0);
    if (stage == (c.mode >= 3 ? Kind::Release : Kind::Render)) {
      if (selected_target) {
        size_t count = 0;
        for (const auto& result : results)
          count += result.selected;
        check(count == *selected_target);
        selected_target.reset();
        ranking.reset();
      }
      finish(c, generation, results, now() - start);
      if (++generation == c.generation + c.frames)
        return out;
      stage = Kind::Prepare;
      start = now();
      for (size_t i = 0; i < std::min(n, slots.size() - excluded.size()); ++i)
        out.push_back({c, generation, 0, i});
      return out;
    }
    if ((ranking || selection) && stage == Kind::Prepare) {
      check(owners == c.placement(slots.size(), excluded));
      if (!c.snapshot.quiet)
        for (size_t i = 0; i < n; ++i)
          std::printf("PLACEMENT,%zu,%zu,%zu,%zu\n", generation, c.seed, i,
                      owners[i]);
      std::fflush(stdout);
      stage = Kind::Centers;
    } else if (selection && stage == Kind::Render) {
      stage = Kind::Select;
      if (!c.snapshot.quiet)
        std::printf("SELECT_BEGIN,%zu,%.12f,%zu,%zu,%zu\n", generation, now(),
                    sizeof(Selection), sizeof(Round), sizeof(Histogram));
      return {};
    } else if (ranking && stage == Kind::Render) {
      ranking->freeze(generation);
      std::vector<Score>{}.swap(ranking->scores);
      Ids{}.swap(ranking->received);
      if (!c.snapshot.quiet && c.mode >= 5)
        std::printf("SORTED,%.12f\n", now());
      stage = Kind::Install;
    } else if (stage == Kind::Install) {
      size_t installed = 0;
      for (const auto& r : results)
        installed += r.selected;
      check(installed == ranking->plan.count);
      Ids{}.swap(ranking->mask);
      selected_target = installed;
      stage = Kind::Rays;
    } else if (stage == Kind::Rays) {
      if (c.snapshot.image && c.snapshot.operation == Operation::Replay)
        std::printf("REPLAY_DENIED,%zu,%zu,0\n", c.snapshot.frame->centers(),
                    committed);
      const auto* file = checkpoint::current();
      const bool restored = file && file->restoring_rays();
      std::printf("%s,%zu,%zu\n",
                  restored ? "DIRECT_RESTORED" : "DIRECT_COMMITTED", generation,
                  committed);
      if (c.snapshot.image)
        output = std::make_shared<ImageFlow>(c);
      stage = Kind::Correct;
    } else if (stage == Kind::Correct) {
      if (c.snapshot.region)
        grouped::seal(c);
      stage = Kind::Release;
    } else
      stage = stage == Kind::Publish  ? Kind::Render
              : stage == Kind::Render ? Kind::Release
                                      : Kind::Publish;
  } else if (stage == Kind::Prepare) {
    const size_t next = completed + slots.size() - excluded.size() - 1;
    if (next < n)
      out.push_back({c, generation, 0, next});
    return out;
  }
  return schedule(c);
}

std::vector<Message> Controller::reduce(const Config& c, const Histogram& sum) {
  check(stage == Kind::Select && selection && generation == c.generation &&
        sum.round.frame == c.frame);
  selection->accept(sum, owners.size());
  if (!c.snapshot.quiet)
    std::printf("ROUND,%zu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%lu,%.12f\n", generation,
                sum.round.digit, sum.contributors, sum.examined,
                sum.round.matches, selection->round.residual, sum.bins[0],
                sum.bins[1], sum.selected, now());
  if (!selection->complete)
    return {};
  c.direct.check_request(sum.round.population, sum.selected);
  std::printf("BOUNDARY_MISSED,%zu,%lu\n", generation, sum.missed_boundary);
  selected_target = selection->round.target;
  selection.reset();
  if (checkpoint::stop_at(checkpoint::Deadline::Gate::Selected, *this))
    return {};
  stage = Kind::Rays;
  if (!c.snapshot.quiet) {
    std::ostringstream key;
    for (auto byte : sum.round.prefix)
      key << ',' << static_cast<unsigned int>(byte);
    std::printf("KEY,%zu%s\n", generation, key.str().c_str());
  }
  std::printf("CUTOFF,%zu,%lu,%lu,%.12f\n", generation, sum.decisions,
              sum.fields, now());
  return schedule(c);
}

std::vector<Message> Controller::schedule(const Config& c) {
  const auto n = owners.size();
  std::vector<Message> out;
  std::array<bool, 64> busy{};
  const bool writing = c.snapshot.image && stage == Kind::Correct;
  if (writing)
    for (size_t pe = 0; pe < slots.size(); ++pe)
      if (slots[pe] != n)
        busy[pe % 64] = true;
  for (size_t i = 0; i < n; ++i)
    if (!seen[i] && slots.at(owners[i]) == n &&
        (!writing || !busy[owners[i] % 64])) {
      if (writing)
        busy[owners[i] % 64] = true;
      slots[owners[i]] = i;
      const auto* file = checkpoint::current();
      const auto command = stage == Kind::Rays && file && file->restoring_rays()
                               ? Kind::RestoreRays
                               : stage;
      out.push_back({c, generation, 0, i, 0, 0, command});
      if (stage == Kind::Install) {
        const Partition layout(c.width, c.height, c.side);
        OwnerMask local(layout, i,
                        OwnerMask::extract(layout, i, ranking->mask));
        auto& msg_out = out.back();
        msg_out.stream = Stream::Direct;
        // Retain only the expected receipt until Correct replaces this
        // entry with the corresponding final tile statistics.
        results[i].selected = msg_out.count = local.count();
        results[i].geometry = msg_out.checksum =
            local.checksum(c.frame, generation);
        msg_out.decisions = std::move(local).take();
        const auto mask_bytes = msg_out.bytes();
        if (!c.snapshot.quiet)
          std::printf("MASK,%zu,%zu,%zu,%zu,%zu,%zu,%lu\n", generation, i,
                      mask_bytes, msg_out.decisions.size(),
                      msg_out.decisions.capacity(), msg_out.count,
                      msg_out.checksum);
      }
    }
  return out;
}
}  // namespace screen_tiles
