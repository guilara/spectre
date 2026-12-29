// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "ParallelAlgorithms/RayTracer/RaySources/CameraSequence.hpp"

#include "ParallelAlgorithms/RayTracer/PerspectiveFilter.hpp"
#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"

namespace screen_tiles::OptionTags {
namespace {
struct Background {
  static constexpr Options::String help{"Physical frame Background settings."};
};
struct Mass {
  using group = Background;
  using type = double;
  static constexpr Options::String help{"Positive mass in geometric units."};
};
struct SpinZ {
  using group = Background;
  using type = double;
  static constexpr Options::String help{"Signed dimensionless spin along z."};
};
struct Observer {
  static constexpr Options::String help{"Physical frame Observer settings."};
};
struct Epoch {
  using group = Observer;
  using type = double;
  static constexpr Options::String help{"Coordinate time."};
};
struct Position {
  using group = Observer;
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Cartesian Kerr-Schild event."};
};
struct Motion {
  using group = Observer;
  using type = std::string;
  static constexpr Options::String help{
      "Static, Velocity, Prograde, Retrograde or Tetrad."};
};
struct LookAt {
  using group = Observer;
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Cartesian target point."};
};
struct Up {
  using group = Observer;
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Coordinate up reference."};
};
struct Velocity {
  using group = Observer;
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Coordinate dx/dt."};
};
struct FourVelocity {
  using group = Observer;
  using type = std::array<double, 4>;
  static constexpr Options::String help{"Future unit timelike leg."};
};
struct Forward {
  using group = Observer;
  using type = std::array<double, 4>;
  static constexpr Options::String help{"Spatial view leg."};
};
struct Top {
  using group = Observer;
  using type = std::array<double, 4>;
  static constexpr Options::String help{"Spatial up leg."};
};
struct Right {
  using group = Observer;
  using type = std::array<double, 4>;
  static constexpr Options::String help{"Spatial right leg."};
};
struct Solver {
  static constexpr Options::String help{"Physical frame Solver settings."};
};
struct TargetRadius {
  using group = Solver;
  using type = double;
  static constexpr Options::String help{"Coordinate radius of source sphere."};
};
struct Lookback {
  using group = Solver;
  using type = double;
  static constexpr Options::String help{
      "Positive coordinate integration time."};
};
struct EnergyLimit {
  using group = Solver;
  using type = double;
  static constexpr Options::String help{
      "Logarithmic launch-relative energy threshold."};
};
struct EscapeRadius {
  using group = Solver;
  using type = double;
  static constexpr Options::String help{
      "Optional outward cutoff, zero disables."};
};
struct AbsoluteTolerance {
  using group = Solver;
  using type = double;
  static constexpr Options::String help{"Positive absolute tolerance."};
};
struct RelativeTolerance {
  using group = Solver;
  using type = double;
  static constexpr Options::String help{"Positive relative tolerance."};
};
struct MaxTrials {
  using group = Solver;
  using type = size_t;
  static constexpr Options::String help{"Trial ceiling per member."};
};
struct MaxQueries {
  using group = Solver;
  using type = size_t;
  static constexpr Options::String help{"Query ceiling per member."};
};
struct MaxRootWork {
  using group = Solver;
  using type = size_t;
  static constexpr Options::String help{"Root work ceiling per member."};
};
struct Execution {
  static constexpr Options::String help{"Physical frame Execution settings."};
};
struct Action {
  using group = Execution;
  using type = std::string;
  static constexpr Options::String help{
      "Validate, Synthetic, Replay or Render."};
};
struct Output {
  using group = Execution;
  using type = std::string;
  static constexpr Options::String help{
      "Comparison (default), Compact, Grouped or HDF5."};
};
struct Directory {
  using type = std::string;
  static constexpr Options::String help{"Private observation directory."};
};
struct Run {
  using type = std::string;
  static constexpr Options::String help{"Run identifier."};
};
struct Camera {
  using type = std::string;
  static constexpr Options::String help{"Camera identifier."};
};
struct Sequence {
  using type = std::string;
  static constexpr Options::String help{"Sequence identifier."};
};
struct Frame {
  using type = size_t;
  static constexpr Options::String help{"Global frame number."};
};
struct RegionSide {
  using group = Execution;
  using type = size_t;
  static constexpr Options::String help{
      "Grouped output side in pixels, 1 to 512."};
};
struct Attempt {
  using group = Execution;
  using type = size_t;
  static constexpr Options::String help{
      "Exclusive positive Grouped or HDF5 attempt number."};
};
struct RecoverFrom {
  using group = Execution;
  using type = size_t;
  static constexpr Options::String help{
      "Earlier synthetic attempt or zero for fresh output."};
};
struct Batch {
  using group = Execution;
  using type = size_t;
  static constexpr Options::String help{"Members per action, 1 to 64."};
};
struct PlanningWorkers {
  using group = Execution;
  using type = size_t;
  static constexpr Options::String help{
      "Zero uses runtime, positive models eligible workers in Validate."};
};
struct ArchiveToken {
  using type = size_t;
  static constexpr Options::String help{
      "Optional verified request token for replay only."};
};
struct Perspective {
  static constexpr Options::String help{"Centered square pixels."};
};
struct HorizontalDegrees {
  using group = Perspective;
  using type = double;
  static constexpr Options::String help{"Horizontal full angle in degrees."};
};
struct Boundary {
  using group = Perspective;
  using type = std::string;
  static constexpr Options::String help{"Margin (default) or Clip."};
};
struct Projection {
  using type = std::string;
  static constexpr Options::String help{"FullSphere or a Perspective group."};
};
using Base =
    tmpl::list<Projection, Width, Height, Generation, DirectBudget, Side, Chunk,
               Capacity, StencilPolicy, Seed, Shuffle, Mass, SpinZ, Epoch,
               Position, Motion, TargetRadius, Lookback, EnergyLimit,
               EscapeRadius, AbsoluteTolerance, RelativeTolerance, MaxTrials,
               MaxQueries, MaxRootWork, Action, Output, RegionSide, Attempt,
               RecoverFrom, Batch, PlanningWorkers>;

template <class... Legs>
Config parse(const Options::Option& option) {
  Options::Parser<tmpl::push_back<Base, ArchiveToken, Legs...>> p(
      ScreenTiles::help);
  auto copy = YAML::Clone(option.node());
  PhysicalFrame f{};
  std::optional<ImageOptions> image;
  auto execution = copy["Execution"];
  if (execution.IsMap() && execution["Output"].IsScalar() &&
      execution["Output"].Scalar() == "HDF5") {
    if (!execution["Image"].IsMap() || execution["RegionSide"].IsDefined() ||
        execution["RecoverFrom"].IsDefined())
      throw std::invalid_argument(
          "HDF5 requires Image and excludes RegionSide and RecoverFrom");
    Options::Parser<tmpl::list<Directory, Run, Camera, Sequence, Frame>> fields(
        ScreenTiles::help);
    auto group = execution["Image"];
    std::optional<double> clock;
    std::string origin;
    if (group["ProperTime"].IsDefined() || group["ClockOrigin"].IsDefined()) {
      if (!group["ProperTime"].IsScalar() || !group["ClockOrigin"].IsScalar())
        throw std::invalid_argument(
            "Supply ProperTime and ClockOrigin together");
      Options::Option time_option{group["ProperTime"], option.context()};
      clock = time_option.parse_as<double>();
      origin = group["ClockOrigin"].Scalar();
      validate_clock(*clock, origin);
      group.remove("ProperTime");
      group.remove("ClockOrigin");
    }
    fields.parse(Options::Option{execution["Image"], option.context()});
    image = ImageOptions{fields.get<Directory>(), fields.get<Run>(),
                         fields.get<Camera>(), fields.get<Sequence>(),
                         fields.get<Frame>()};
    image->proper_time = clock;
    image->clock_origin = origin;
    execution.remove("Image");
    if (execution["WriterSlots"].IsDefined()) {
      Options::Option slots{execution["WriterSlots"], option.context()};
      image->slots = slots.parse_as<size_t>();
      execution.remove("WriterSlots");
    }
  }
  const bool plane = copy["Projection"].IsMap();
  if (plane) {
    auto node = copy["Projection"];
    if (!node["Perspective"].IsMap())
      throw std::invalid_argument("Expected Perspective group");
    if (!node["Perspective"]["Boundary"].IsDefined())
      node["Perspective"]["Boundary"] = "Margin";
    Options::Parser<tmpl::list<HorizontalDegrees, Boundary>> group(
        ScreenTiles::help);
    group.parse(Options::Option{node, option.context()});
    f.horizontal = group.get<HorizontalDegrees>();
    const auto boundary = group.get<Boundary>();
    if (boundary != "Margin" && boundary != "Clip")
      throw std::invalid_argument("Expected Margin or Clip");
    f.margin = boundary == "Margin";
    copy["Projection"] = "Perspective";
  }
  // Default only execution details, never the live action or its budget.
  if (copy["Execution"].IsMap() &&
      !copy["Execution"]["PlanningWorkers"].IsDefined())
    copy["Execution"]["PlanningWorkers"] = 0;
  if (copy["Execution"].IsMap() && !copy["Execution"]["RegionSide"].IsDefined())
    copy["Execution"]["RegionSide"] = 256;
  if (copy["Execution"].IsMap() && !copy["Execution"]["Attempt"].IsDefined())
    copy["Execution"]["Attempt"] = 1;
  if (copy["Execution"].IsMap() &&
      !copy["Execution"]["RecoverFrom"].IsDefined())
    copy["Execution"]["RecoverFrom"] = 0;
  if (copy["Execution"].IsMap() && !copy["Execution"]["Output"].IsDefined())
    copy["Execution"]["Output"] = "Comparison";
  if (!copy["Shuffle"].IsDefined())
    copy["Shuffle"] = 0;
  if (!copy["Seed"].IsDefined())
    copy["Seed"] = 113;
  if (!copy["ArchiveToken"].IsDefined())
    copy["ArchiveToken"] = 0;
  p.parse(Options::Option{copy, option.context()});
  auto get = [&p]<class Tag>(Tag) { return p.template get<Tag>(); };
  if (get(Projection{}) != (plane ? "Perspective" : "FullSphere"))
    throw std::invalid_argument("Expected FullSphere or grouped Perspective");
  Config c{};
  c.width = get(Width{});
  c.height = get(Height{});
  c.side = get(Side{});
  c.chunk = get(Chunk{});
  c.generation = get(Generation{});
  c.frames = 1;
  c.capacity = get(Capacity{});
  c.seed = get(Seed{});
  c.shuffle = get(Shuffle{});
  auto budget = get(DirectBudget{});
  if (plane) {
    using namespace ray_tracing::screen;
    f.eligible = PerspectiveFilter(c.width, c.height, f.horizontal,
                                   f.margin ? PerspectiveBoundary::Margin
                                            : PerspectiveBoundary::Clip)
                     .eligible();
    if (!budget.starts_with("EligibleV1 "))
      throw std::invalid_argument("Perspective requires EligibleV1");
    budget.replace(0, 10, "CountV1");
  }
  const auto n =
      plane ? f.eligible
            : ray_tracing::screen::C8{c.width, c.height, true, 0.}.size();
  c.direct = screen_tiles::DirectBudget::parse(budget);
  const auto stencil = get(StencilPolicy{});
  if (stencil != "Regenerate" && stencil != "Retain")
    throw std::invalid_argument("Unknown StencilPolicy");
  c.policy = stencil == "Regenerate" ? screen_tiles::StencilPolicy::Regenerate
                                     : screen_tiles::StencilPolicy::Retain;
  auto& s = c.snapshot;
  const auto action = get(Action{});
  if (action == "Render")
    s.operation = Operation::Render;
  else if (action == "Replay")
    s.operation = Operation::Replay;
  else if (action == "Synthetic")
    s.operation = Operation::Synthetic;
  else if (action != "Validate")
    throw std::invalid_argument("Unknown physical action");
  const auto output = get(Output{});
  s.image = image;
  s.compact = image.has_value() || output == "Compact" || output == "Grouped";
  s.attempt = get(Attempt{});
  s.recover = get(RecoverFrom{});
  if (output == "Grouped") {
    s.region = get(RegionSide{});
    if (!s.region)
      throw std::invalid_argument("Empty Grouped region");
  } else if (!image &&
             (get(RegionSide{}) != 256 || s.attempt != 1 || s.recover))
    throw std::invalid_argument("Expected Grouped output");
  if (!s.compact && output != "Comparison")
    throw std::invalid_argument("Unknown physical Output");
  if (s.compact && !image && s.operation == Operation::Replay)
    throw std::invalid_argument("Compact Replay is unsupported");
  c.mode = s.operation == Operation::Replay ? 5 : 6;
  c.verify = s.operation != Operation::Validate;
  s.archive_token = get(ArchiveToken{});
  s.batch = get(Batch{});
  s.planning_workers = get(PlanningWorkers{});
  if (plane && s.operation == Operation::Replay)
    throw std::invalid_argument("Perspective Replay is unsupported");
  f.width = c.width;
  f.height = c.height;
  f.mass = get(Mass{});
  f.spin = get(SpinZ{});
  f.event.epoch = get(Epoch{});
  f.event.position = get(Position{});
  f.target = get(TargetRadius{});
  f.duration = get(Lookback{});
  f.energy = get(EnergyLimit{});
  f.escape = get(EscapeRadius{});
  f.absolute = get(AbsoluteTolerance{});
  f.relative = get(RelativeTolerance{});
  f.trials = get(MaxTrials{});
  f.queries = get(MaxQueries{});
  f.roots = get(MaxRootWork{});
  const auto motion = get(Motion{});
  if constexpr (sizeof...(Legs) == 4) {
    f.event.four_velocity = get(FourVelocity{});
    f.event.forward = get(Forward{});
    f.event.up = get(Top{});
    f.event.right = get(Right{});
  } else {
    std::array<double, 3> v{};
    if constexpr (sizeof...(Legs) == 3)
      v = get(Velocity{});
    else if (motion == "Prograde" || motion == "Retrograde")
      v = orbit_velocity(f, motion == "Prograde");
    else if (motion != "Static")
      throw std::invalid_argument(
          "Unknown motion. Supply an evolved event as Tetrad");
    orient(f, get(LookAt{}), get(Up{}), v);
  }
  c.frame = f.decision(c.direct.limit(n));
  s.frame = std::make_shared<const PhysicalFrame>(f);
  if (image)
    validate_image_options(c);
  return c;
}
}  // namespace
void validate_clock(double time, const std::string& origin) {
  if (!std::isfinite(time) || origin.empty() || origin.size() > 255 ||
      !std::all_of(origin.begin(), origin.end(),
                   [](char ch) { return ch >= 32 && ch <= 126; }))
    throw std::invalid_argument("Invalid Image proper time or clock origin");
}
void validate_image_options(const Config& c) {
  const auto& s = c.snapshot;

  const auto& i = s.image.value();
  if (!s.attempt || !i.slots || i.slots > 64 || !c.side || c.side > 32 ||
      i.directory.empty() || i.directory.size() > 3072 ||
      i.directory.find('\0') != std::string::npos)
    throw std::invalid_argument(
        "HDF5 requires Directory, positive Attempt, Side 1..32 and "
        "WriterSlots 1..64");
  for (const auto* label : {&i.run, &i.camera, &i.sequence})
    if (label->empty() || label->size() > 100 ||
        label->find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQ"
                                 "RSTUVWXYZ0123456789-_.") != std::string::npos)
      throw std::invalid_argument(
          "Image Run, Camera and Sequence require 1..100 identifier "
          "characters");
}
void validate_sequence(const PhysicalFrame& f,
                       std::vector<ray_tracing::ObserverState> events) {
  using namespace ray_tracing;
  const CameraProjection projection =
      f.horizontal == 0.
          ? CameraProjection{SphericalProjection{{360., 180.}}}
          : CameraProjection{screen::PerspectiveFilter(
                                 f.width, f.height, f.horizontal,
                                 f.margin ? screen::PerspectiveBoundary::Margin
                                          : screen::PerspectiveBoundary::Clip)
                                 .projection()};
  const CameraSequence prescribed(std::move(events), projection,
                                  {f.width, f.height}, true, f.duration);
}
Config parse_physical(const Options::Option& option) {
  using namespace ray_tracing;
  const auto root = option.node();
  if (root["Trajectory"].IsDefined()) {
    const auto group = root["Trajectory"];
    const auto image = root["Execution"]["Image"];
    if (!group.IsMap() || !group["Events"].IsSequence() ||
        !group["Events"].size() || root["Observer"].IsDefined() ||
        !image.IsMap() || image["Frame"].IsDefined() ||
        image["ProperTime"].IsDefined() || image["ClockOrigin"].IsDefined() ||
        root["Execution"]["Output"].Scalar() != "HDF5" ||
        root["Execution"]["Action"].Scalar() == "Replay") {
      throw std::invalid_argument(
          "Trajectory requires Events and HDF5 without Observer, Image clock, "
          "Frame or Replay");
    }
    const bool clock = group["ClockOrigin"].IsDefined();
    if (group.size() != 1 + size_t(clock)) {
      throw std::invalid_argument("Unknown Trajectory option");
    }
    Config first{};
    std::vector<ObserverState> events;
    size_t last = 0;
    double time = 0.;
    auto common = YAML::Clone(root);
    common.remove("Trajectory");
    for (const auto& item : group["Events"]) {
      auto event = YAML::Clone(item);
      if (!event.IsMap() || !event["Frame"].IsScalar() ||
          event["Motion"].Scalar() != "Tetrad" ||
          event["ProperTime"].IsDefined() != clock) {
        throw std::invalid_argument(
            "Each event requires Frame, Tetrad and a consistent clock");
      }
      auto frame = YAML::Clone(common);
      auto settings = frame["Execution"]["Image"];
      settings["Frame"] = event["Frame"];
      event.remove("Frame");
      if (clock) {
        settings["ClockOrigin"] = group["ClockOrigin"];
        settings["ProperTime"] = event["ProperTime"];
        event.remove("ProperTime");
      }
      frame["Observer"] = event;
      auto c = parse<FourVelocity, Forward, Top, Right>(
          Options::Option{frame, option.context()});
      const auto& id = c.snapshot.image.value();
      if (c.generation >
              std::numeric_limits<size_t>::max() - group["Events"].size() ||
          (!events.empty() &&
           (id.frame <= last || (clock && *id.proper_time <= time)))) {
        throw std::invalid_argument(
            "Check increasing frame IDs, proper times and available "
            "generations");
      }
      last = id.frame;
      time = id.proper_time.value_or(0.);
      const auto& f = *c.snapshot.frame;
      if (!std::isfinite(f.event.epoch - f.duration)) {
        throw std::invalid_argument("Invalid trajectory time bound");
      }
      c.validate(1, true);
      events.push_back(f.event);
      if (events.size() == 1) {
        first = std::move(c);
      } else {
        first.upcoming.push_back(std::move(c.snapshot));
      }
    }
    const auto& f = *first.snapshot.frame;
    validate_sequence(f, std::move(events));
    std::reverse(first.upcoming.begin(), first.upcoming.end());
    return first;
  }
  const auto node = option.node()["Observer"]["Motion"];
  if (node.Scalar() == "Tetrad")
    return parse<FourVelocity, Forward, Top, Right>(option);
  if (node.Scalar() == "Velocity")
    return parse<LookAt, Up, Velocity>(option);
  return parse<LookAt, Up>(option);
}
}  // namespace screen_tiles::OptionTags
