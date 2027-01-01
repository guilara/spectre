// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/PhysicalFrame.hpp"

#include <bit>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <pup_stl.h>
#include <stdexcept>
#include <unistd.h>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"
#include "ParallelAlgorithms/RayTracer/EventDispatch.hpp"
#include "ParallelAlgorithms/RayTracer/RaySources/Camera.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/AnalyticLaunch.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"

namespace screen_tiles {
namespace {
uint64_t combine(uint64_t h, uint64_t v) { return (h ^ v) * 1099511628211ULL; }
void check_background(const PhysicalFrame& f) {
  if (!(std::isfinite(f.mass) && f.mass > 0. && std::abs(f.spin) < 1.))
    throw std::invalid_argument(
        "Expected positive finite Kerr mass and |SpinZ| < 1");
  const auto& x = f.event.position;
  if (!(std::isfinite(std::hypot(x[0], x[1], x[2])) &&
        (x[2] != 0. || std::hypot(x[0], x[1]) > std::abs(f.mass * f.spin))))
    throw std::invalid_argument("Invalid position or singular Kerr disk");
}
}  // namespace
uint64_t PhysicalFrame::trajectory() const {
  // v1 fixes centered Kerr, Internal tangent derivatives and no restart.
  uint64_t h = 0x4b6572725631ULL;
  for (double x : {mass, spin, event.epoch, target, duration, energy, escape,
                   absolute, relative})
    h = combine(h, std::bit_cast<uint64_t>(x));
  for (auto x : event.position)
    h = combine(h, std::bit_cast<uint64_t>(x));
  for (auto leg : {event.four_velocity, event.forward, event.up, event.right})
    for (double x : leg)
      h = combine(h, std::bit_cast<uint64_t>(x));
  return combine(combine(combine(h, trials), queries), roots);
}
uint64_t PhysicalFrame::sampling() const {
  if (horizontal != 0.)
    return combine(
        combine(combine(combine(trajectory(), 0x50433801ULL), width), height),
        std::bit_cast<uint64_t>(horizontal));
  return combine(combine(combine(trajectory(), width), height),
                 width * height > (1UL << 24) ? 2 : 1);
}
uint64_t PhysicalFrame::decision(size_t count) const {
  // Perspective Gaussian angular measure, EligibleV1 and AM-Sigma v1.
  if (horizontal != 0.)
    return combine(
        combine(combine(combine(sampling(), 0x50474101ULL), margin), eligible),
        count);
  return combine(combine(sampling(), 0x414d5331ULL), count);
}
void PhysicalFrame::pup(PUP::er& p) {
  p | event.epoch;
  p | event.position;
  p | event.four_velocity;
  p | event.forward;
  p | event.up;
  p | event.right;
  p | mass;
  p | spin;
  p | target;
  p | duration;
  p | energy;
  p | escape;
  p | absolute;
  p | relative;
  p | trials;
  p | queries;
  p | roots;
  p | width;
  p | height;
  p | horizontal;
  p | margin;
  p | eligible;
}
void ImageOptions::pup(PUP::er& p) {
  p | directory;
  p | run;
  p | camera;
  p | sequence;
  p | frame;
  p | slots;
  bool has_clock = proper_time.has_value();
  p | has_clock;
  if (has_clock) {
    double value = proper_time.value_or(0.);
    p | value;
    proper_time = value;
  } else
    proper_time.reset();
  p | clock_origin;
  p | rendering.mask;
  rendering.validate();
}
RetentionPlan RetentionPlan::bind(const ImageOptions& image,
                                  Operation operation, uint64_t decision,
                                  uint64_t mask) {
  if (mask > 7)
    throw std::invalid_argument("Unknown retention field bits");
  RetentionPlan plan;
  plan.descriptor_ = 0x10100 | mask;
  plan.frame_ = image.frame;
  plan.decision_ = decision;
  // Domain v1 fixes instant exposure and corrected pass. This is an
  // association check, independent of the existing physical hashes.
  uint64_t h = combine(0x52455441494e01ULL, plan.descriptor_);
  for (const auto* label :
       {&image.run, &image.camera, &image.sequence, &image.clock_origin}) {
    h = combine(h, label->size());
    for (unsigned char ch : *label)
      h = combine(h, ch);
  }
  h = combine(h, image.proper_time.has_value());
  if (image.proper_time)
    h = combine(h, std::bit_cast<uint64_t>(*image.proper_time));
  h = combine(h, operation == Operation::Synthetic);
  h = combine(h, image.rendering.mask);
  plan.binding_ = combine(combine(h, image.frame), decision);
  return plan;
}

void RetentionPlan::pup(PUP::er& p) {
  p | descriptor_;
  p | frame_;
  p | decision_;
  p | binding_;
  if (descriptor_ != (0x10100 | (descriptor_ & 7)))
    throw std::invalid_argument("Invalid retention version, image or mask");
}

void Snapshot::check_retention(uint64_t decision) const {
  if (image)
    image->rendering.validate();
  if (image ? !frame ||
                  retention != RetentionPlan::bind(*image, operation, decision,
                                                   retention.mask())
            : retention != RetentionPlan{})
    throw std::invalid_argument("Mismatched frame retention plan");
  if (retention.mask() && operation != Operation::Validate)
    throw std::invalid_argument("Diagnostics require Task: Validate");
}

bool Snapshot::operator==(const Snapshot& other) const {
  return light_storage == other.light_storage && retention == other.retention &&
         quiet == other.quiet && image == other.image &&
         region == other.region && attempt == other.attempt &&
         recover == other.recover && compact == other.compact &&
         archive_token == other.archive_token && operation == other.operation &&
         batch == other.batch && planning_workers == other.planning_workers &&
         (frame == other.frame ||
          (frame && other.frame &&
           frame->decision(0) == other.frame->decision(0)));
}
void Snapshot::pup(PUP::er& p) {
  // Preserve the physical tag and carry verbosity even without a frame.
  uint8_t present = frame ? 1 : (quiet ? 0 : 2);
  p | present;
  if (present > 2)
    throw std::invalid_argument("Invalid snapshot tag");
  if (present != 1) {
    if (p.isUnpacking()) {
      *this = Snapshot{};
      quiet = present == 0;
    }
    return;
  }
  PhysicalFrame value{};
  if (!p.isUnpacking())
    value = *frame;
  p | value;
  p | operation;
  p | batch;
  p | planning_workers;
  p | archive_token;
  // Share the existing compact flag byte. Comparison retains values 0/1.
  uint8_t flags =
      uint8_t(compact) | (uint8_t(quiet) << 1) | (uint8_t(light_storage) << 2);
  p | flags;
  if (p.isUnpacking()) {
    if (flags > 7)
      throw std::invalid_argument("Invalid snapshot flags");
    compact = (flags & 1) != 0;
    quiet = (flags & 2) != 0;
    light_storage = static_cast<PredictedLightStorage>(flags >> 2);
  }
  p | region;
  p | attempt;
  p | recover;
  bool enabled = image.has_value();
  p | enabled;
  if (enabled) {
    if (p.isUnpacking())
      image.emplace();
    p | *image;
    p | retention;
  } else if (p.isUnpacking()) {
    image.reset();
    retention = {};
  }
  if (p.isUnpacking())
    frame = std::make_shared<const PhysicalFrame>(value);
}
std::array<double, 3> orbit_velocity(const PhysicalFrame& f, bool prograde) {
  check_background(f);
  const auto& x = f.event.position;
  // Same constant-radius Kerr-Schild orbit as equatorial_orbit_velocity.
  const double a = f.mass * f.spin;
  const double r = std::sqrt(x[0] * x[0] + x[1] * x[1] - a * a);
  const double s = (prograde == (f.spin >= 0.)) ? 1. : -1.;
  if (x[2] != 0. || !std::isfinite(r) ||
      !((r - 3 * f.mass) * std::sqrt(r) + 2 * s * a * std::sqrt(f.mass) > 0.))
    throw std::invalid_argument("Expected timelike equatorial circular orbit");
  const double w =
      s * std::sqrt(f.mass) / (r * std::sqrt(r) + s * a * std::sqrt(f.mass));
  return {-w * x[1], w * x[0], 0.};
}
void orient(PhysicalFrame& f, const std::array<double, 3>& focus,
            const std::array<double, 3>& up,
            const std::array<double, 3>& velocity) {
  check_background(f);
  using namespace ray_tracing;
  WrappedGr<gr::Solutions::KerrSchild> bg{
      gr::Solutions::KerrSchild{f.mass, {0., 0., f.spin}, {}}};
  Camera camera(f.event.position, focus, up, SphericalProjection{{360., 180.}},
                {f.width, f.height}, true, f.event.epoch, 0., 1, f.duration,
                false, velocity);
  bg.initialize(camera.time_bounds(0));
  camera.initialize(0, bg);
  f.event = camera.observer_state();
}
void validate_physical(const Config& c) {
  const auto& f = *c.snapshot.frame;
  check_background(f);
  const auto layout = c.layout();
  if (layout.plane()) {
    if ((c.snapshot.operation != Operation::Validate &&
         c.snapshot.operation != Operation::Synthetic &&
         c.snapshot.operation != Operation::Render) ||
        f.eligible != layout.plane()->eligible())
      throw std::invalid_argument("Invalid Perspective action or population");
  } else if (f.eligible || f.margin)
    throw std::invalid_argument("Unexpected panorama extension");
  const auto n =
      layout.plane()
          ? f.eligible
          : ray_tracing::screen::C8{c.width, c.height, true, 0.}.size();
  if ((c.snapshot.compact && !c.snapshot.image &&
       c.snapshot.operation == Operation::Replay) ||
      (c.snapshot.operation == Operation::Replay) !=
          (c.snapshot.archive_token != 0) ||
      f.width != c.width || f.height != c.height ||
      c.direct.kind == DirectBudget::Kind::Legacy ||
      c.frame != f.decision(c.direct.limit(n)) || !c.snapshot.batch ||
      c.snapshot.batch > 64 ||
      (c.snapshot.planning_workers &&
       c.snapshot.operation != Operation::Validate) ||
      c.snapshot.operation > Operation::Render ||
      c.mode != (c.snapshot.operation == Operation::Replay ? 5UL : 6UL))
    throw std::invalid_argument(
        "Invalid physical frame identity, budget or execution");
  for (double x : {f.target, f.duration, f.absolute, f.relative, f.energy})
    if (!(std::isfinite(x) && x > 0.))
      throw std::invalid_argument("Invalid positive solver setting");
  const auto& x = f.event.position;
  if (!(std::hypot(x[0], x[1], x[2]) < f.target && std::isfinite(f.escape) &&
        f.escape >= 0. && f.event.epoch - f.duration < f.event.epoch &&
        f.trials && f.queries && f.roots))
    throw std::invalid_argument(
        "Check target, lookback, escape and work limits");
  ray_tracing::EventDispatch denied(false);
  denied.start = -1.;
  const auto cells = f.centers();
  const auto edge = std::min(c.width - 1, c.side);
  for (size_t id : {size_t{0}, edge, c.width - 1, cells - 1, cells,
                    cells + 8 * edge, 9 * cells - 1}) {
    auto data = initial_data(f, id);
    for (double v : data)
      if (!std::isfinite(v))
        throw std::invalid_argument("Invalid launch");
    if (!c.snapshot.quiet)
      std::printf("LAUNCH,%zu,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n", id,
                  data[0], data[1], data[11], data[12], data[13], data[14]);
  }
  if (denied.start != -1. || denied.end != 0.)
    throw std::logic_error("Unexpected validation dispatch");
}
void check_outputs(const Config& c) {
  namespace fs = std::filesystem;
  const auto count = c.layout().count();
  const bool replay = c.snapshot.operation == Operation::Replay;
  const auto bytes =
      sizeof(double) * (152 * c.width * c.height +
                        (replay ? 91 * (c.width * c.height +
                                        c.direct.limit(8 * c.width * c.height))
                                : 0));
  if (access(".", W_OK) != 0 || fs::space(".").available < bytes)
    throw std::runtime_error("Insufficient output space or permissions");
  for (size_t t = 0; t < count; ++t) {
    auto suffix = std::to_string(c.generation) + "_" + std::to_string(t);
    const std::string prefix = c.snapshot.frame &&
                                       c.snapshot.frame->horizontal != 0. &&
                                       c.snapshot.operation == Operation::Render
                                   ? "render_"
                                   : "";
    for (auto path : {prefix + "tile_" + suffix, prefix + "baseline_" + suffix,
                      "restored_" + std::to_string(t)})
      if (fs::exists(fs::symlink_status(path)))
        throw std::runtime_error("Output collision: " + path);
    if (replay && !fs::is_regular_file("events_" + std::to_string(t)))
      throw std::runtime_error("Missing replay input");
  }
}
}  // namespace screen_tiles
