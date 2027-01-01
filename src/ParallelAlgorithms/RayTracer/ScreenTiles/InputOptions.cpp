// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/OptionTags.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "Options/Auto.hpp"
#include "Options/ParseError.hpp"
#include "ParallelAlgorithms/RayTracer/PerspectiveFilter.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Admission.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/CentersCheckpoint.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Retention.hpp"

namespace screen_tiles::input {
struct Decimal {
  uint64_t value;
};
}  // namespace screen_tiles::input

namespace Options {
template <>
struct create_from_yaml<screen_tiles::input::Decimal> {
  template <typename Metavariables>
  static screen_tiles::input::Decimal create(const Option& option) {
    const auto& node = option.node();
    const auto& text = node.Scalar();
    uint64_t value = 0;
    const auto* end = text.data() + text.size();
    const auto result = std::from_chars(text.data(), end, value, 10);
    if (!node.IsScalar() ||
        !(node.Tag().empty() || node.Tag() == "?" ||
          node.Tag() == "tag:yaml.org,2002:int") ||
        (text.size() > 1 && text.front() == '0') || result.ec != std::errc{} ||
        result.ptr != end)
      PARSE_ERROR(option.context(), "Expected an unsigned decimal uint64");
    return {value};
  }
};
}  // namespace Options

namespace screen_tiles::input {
namespace {
static_assert(sizeof(size_t) >= sizeof(uint64_t));
using namespace Options;
using tmpl::list;

struct Task {
  using type = std::string;
  static constexpr Options::String help{
      "Render integrates photons. Validate only plans."};
};
struct Diagnostic {
  using type = std::string;
  static constexpr Options::String help{
      "Synthetic runs the tile protocol without integration."};
};
struct Mass {
  using type = double;
  static constexpr Options::String help{"Positive mass in geometric units."};
};
struct SpinZ {
  using type = double;
  static constexpr Options::String help{"Signed dimensionless spin along z."};
};
struct Resolution {
  using type = std::array<size_t, 2>;
  static constexpr Options::String help{"Visible width and height in pixels."};
};
struct HorizontalDegrees {
  using type = double;
  static constexpr Options::String help{
      "Full horizontal opening, strictly between 0 and 180 degrees."};
};
struct Boundary {
  using type = std::string;
  static constexpr Options::String help{
      "Margin adds two cells per edge. Clip uses only visible cells."};
};
struct Frame {
  using type = Decimal;
  static constexpr Options::String help{
      "Global unsigned index independent of epoch and placement."};
};
struct Epoch {
  using type = double;
  static constexpr Options::String help{
      "Coordinate time in Kerr-Schild coordinates."};
};
struct Position {
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Cartesian Kerr-Schild position."};
};
struct LookAt {
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Cartesian point on the optical axis."};
};
struct Up {
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Coordinate up vector to fix roll."};
};
struct CoordinateVelocity {
  using type = std::array<double, 3>;
  static constexpr Options::String help{"Coordinate velocity dx/dt."};
};
struct FourVelocity {
  using type = std::array<double, 4>;
  static constexpr Options::String help{
      "Future timelike unit leg in t,x,y,z order."};
};
struct Forward {
  using type = std::array<double, 4>;
  static constexpr Options::String help{"Spatial view leg."};
};
struct Top {
  using type = std::array<double, 4>;
  static constexpr Options::String help{"Spatial up leg."};
};
struct Right {
  using type = std::array<double, 4>;
  static constexpr Options::String help{"Spatial right leg."};
};
struct ProperTime {
  using type = double;
  static constexpr Options::String help{
      "Proper time from the shared clock origin."};
};
struct ClockOrigin {
  using type = std::string;
  static constexpr Options::String help{
      "Common proper-time origin for the supplied events."};
};
struct Count {
  using type = size_t;
  static constexpr Options::String help{"Number of ordinary launches."};
};
struct Fraction {
  using type = std::array<size_t, 2>;
  static constexpr Options::String help{
      "Numerator and denominator of the eligible C8 key fraction."};
};
struct SourceRadius {
  using type = double;
  static constexpr Options::String help{
      "Radius of the diffuse sky sphere enclosing the observer."};
};
struct Lookback {
  using type = double;
  static constexpr Options::String help{
      "Positive duration in coordinate time."};
};
struct EnergyLimit {
  using type = double;
  static constexpr Options::String help{"Positive log energy ratio bound."};
};
struct EscapeRadius {
  using type = Options::Auto<double, Options::AutoLabel::None>;
  static constexpr Options::String help{
      "Positive outward stopping radius or None."};
};
struct AbsoluteTolerance {
  using type = double;
  static constexpr Options::String help{"Positive absolute solver tolerance."};
};
struct RelativeTolerance {
  using type = double;
  static constexpr Options::String help{"Positive relative solver tolerance."};
};
struct MaxTrials {
  using type = size_t;
  static constexpr Options::String help{"Positive trial ceiling per member."};
};
struct MaxQueries {
  using type = size_t;
  static constexpr Options::String help{"Positive query ceiling per member."};
};
struct MaxRootWork {
  using type = size_t;
  static constexpr Options::String help{
      "Positive root search limit per member."};
};
struct Directory {
  using type = std::string;
  static constexpr Options::String help{
      "Private root for exclusive HDF5 publication."};
};
struct Run {
  using type = std::string;
  static constexpr Options::String help{"Run identifier."};
};
struct Sequence {
  using type = std::string;
  static constexpr Options::String help{"Scientific sequence identifier."};
};
struct TileSide {
  using type = size_t;
  static constexpr Options::String help{"Tile edge in pixels, 1 to 32."};
};
struct MaxRecordsPerMessage {
  using type = size_t;
  static constexpr Options::String help{
      "Communication packet limit, 1 to 512 records."};
};
struct MaxTrajectoriesPerAction {
  using type = size_t;
  static constexpr Options::String help{
      "Work before yielding to Charm++, 1 to 64."};
};
struct RendererMemoryLimitMiB {
  using type = size_t;
  static constexpr Options::String help{
      "Aggregate renderer admission budget across process PEs, not RSS."};
};
struct RendererMemoryLimitBytes {
  using type = size_t;
  static constexpr Options::String help{
      "Exact aggregate byte budget when integer MiB cannot represent it."};
};
struct StencilPolicy {
  using type = std::string;
  static constexpr Options::String help{
      "Regenerate or Retain reconstruction stencils."};
};
struct Placement {
  using type = std::string;
  static constexpr Options::String help{
      "Cyclic, Shuffled or Block tile placement."};
};
struct Seed {
  using type = size_t;
  static constexpr Options::String help{
      "Placement seed used only by Shuffled. Never changes sampling."};
};
struct WriterSlots {
  using type = size_t;
  static constexpr Options::String help{"Concurrent tile grants, 1 to 64."};
};
struct PlanningWorkers {
  using type = Options::Auto<size_t>;
  static constexpr Options::String help{
      "Auto uses runtime workers. Positive override only for Validate."};
};
struct Generation {
  using type = size_t;
  static constexpr Options::String help{"Positive first execution generation."};
};
struct Attempt {
  using type = size_t;
  static constexpr Options::String help{
      "Positive staging attempt. Never overwrites a winner."};
};

struct KerrSchild {
  using type = KerrSchild;
  using options = list<Mass, SpinZ>;
  static constexpr Options::String help{
      "Centered, unboosted Kerr-Schild black hole."};
  double mass, spin;
};
struct Background {
  using type = Background;
  using options = list<KerrSchild>;
  static constexpr Options::String help{"Analytic background."};
  KerrSchild hole;
};
struct Perspective {
  using type = Perspective;
  using options = list<HorizontalDegrees, Boundary>;
  static constexpr Options::String help{"Centered square-pixel camera."};
  double angle;
  std::string boundary;
};
struct Lens {
  using options = list<Perspective>;
  static constexpr Options::String help{"Perspective projection."};
  Perspective perspective;
};
struct Projection {
  using type = std::variant<std::string, Lens>;
  static constexpr Options::String help{"FullSphere or Perspective."};
};
struct Boost {
  using options = list<CoordinateVelocity>;
  static constexpr Options::String help{
      "Supply the coordinate three-velocity."};
  CoordinateVelocity::type velocity;
};
struct Motion {
  using type = std::variant<std::string, Boost>;
  static constexpr Options::String help{
      "Static, Prograde, Retrograde or CoordinateVelocity."};
};
struct Event {
  using options =
      list<Frame, Epoch, Position, FourVelocity, Forward, Top, Right>;
  static constexpr Options::String help{
      "Resolved tetrad at one observer event."};
  Decimal frame;
  double epoch;
  Position::type position;
  FourVelocity::type velocity, forward, top, right;
};
struct TimedEvent {
  using options = tmpl::push_back<Event::options, ProperTime>;
  static constexpr Options::String help{"Event with proper time."};
  TimedEvent() = default;
  TimedEvent(Decimal frame, double epoch, Position::type x,
             FourVelocity::type u, Forward::type view, Top::type up,
             Right::type right, double time)
      : event{frame, epoch, x, u, view, up, right}, proper(time) {}
  Event event;
  double proper;
};
struct Events {
  using type = std::vector<Event>;
  static constexpr Options::String help{
      "Ordered observer tetrads without proper times."};
};
struct TimedEvents {
  using type = std::vector<TimedEvent>;
  static constexpr Options::String help{
      "Ordered tetrads including proper times."};
};
struct Trajectory {
  using type = Trajectory;
  using options =
      list<Alternatives<list<Events>, list<ClockOrigin, TimedEvents>>>;
  static constexpr Options::String help{
      "Events or ClockOrigin and TimedEvents."};
  Trajectory() = default;
  explicit Trajectory(Events::type items) : events(std::move(items)) {}
  Trajectory(std::string clock, TimedEvents::type items)
      : origin(std::move(clock)) {
    for (const auto& item : items) {
      events.push_back(item.event);
      times.push_back(item.proper);
    }
  }
  std::vector<Event> events{};
  std::optional<std::string> origin{};
  std::vector<double> times{};
};
struct Aim {
  Motion::type motion;
  LookAt::type target, up;
};
struct Observer {
  using type = Observer;
  using options = list<Frame, Epoch, Position,
                       Alternatives<list<Motion, LookAt, Up>,
                                    list<FourVelocity, Forward, Top, Right>>>;
  static constexpr Options::String help{
      "Aim with Motion or supply all four tetrad legs."};
  Observer() = default;
  Observer(Decimal frame, double epoch, Position::type x, Motion::type motion,
           LookAt::type at, Up::type up)
      : event{frame, epoch, x, {}, {}, {}, {}},
        aim(Aim{std::move(motion), at, up}) {}
  Observer(Decimal frame, double epoch, Position::type x, FourVelocity::type u,
           Forward::type view, Top::type up, Right::type right)
      : event{frame, epoch, x, u, view, up, right} {}
  Event event;
  std::optional<Aim> aim{};
};
struct Camera {
  using type = Camera;
  using options = list<Projection, Resolution,
                       Alternatives<list<Observer>, list<Trajectory>>>;
  static constexpr Options::String help{
      "Fixed optics and an Observer or Trajectory."};
  Projection::type projection;
  Resolution::type size;
  std::variant<Observer, Trajectory> source;
};
struct SharedSamples {
  using type = SharedSamples;
  using options = list<Alternatives<list<Fraction>, list<Count>>>;
  static constexpr Options::String help{"Exact budget for shared C8 samples."};
  SharedSamples() = default;
  explicit SharedSamples(Fraction::type fraction)
      : budget{DirectBudget::Kind::Fraction, fraction[0], fraction[1]} {}
  explicit SharedSamples(size_t count)
      : budget{DirectBudget::Kind::Absolute, count, 1} {}
  DirectBudget budget;
};
struct Refinement {
  using type = Refinement;
  using options = list<SharedSamples>;
  static constexpr Options::String help{
      "One tangent center per cell plus SharedSamples."};
  SharedSamples samples;
};
struct Custom {
  using type = Custom;
  using options = list<AbsoluteTolerance, RelativeTolerance, MaxTrials,
                       MaxQueries, MaxRootWork>;
  static constexpr Options::String help{
      "Explicit per-trajectory solver controls."};
  double absolute, relative;
  size_t trials, queries, roots;
};
struct Controls {
  using options = list<Custom>;
  static constexpr Options::String help{"Custom tolerances and ceilings."};
  Custom values;
};
struct Numerics {
  using type = std::variant<std::string, Controls>;
  static constexpr Options::String help{"Standard (v1) or Custom."};
};
struct Integration {
  using type = Integration;
  using options =
      list<SourceRadius, Lookback, EnergyLimit, EscapeRadius, Numerics>;
  static constexpr Options::String help{
      "Physical termination and solver policy."};
  double radius, duration, energy;
  EscapeRadius::type escape;
  Numerics::type numerics;
};
struct Interval {
  using type = Decimal;
  static constexpr Options::String help{"Positive global frame stride."};
};
struct Offset {
  using type = Decimal;
  static constexpr Options::String help{"First eligible global frame."};
};
struct Period {
  using options = list<Interval, Offset>;
  static constexpr Options::String help{"Periodic global frame selector."};
  Decimal interval, offset;
};
struct Every {
  using type = Options::Auto<Period, Options::AutoLabel::None>;
  static constexpr Options::String help{"Select at and after Offset."};
};
struct Frames {
  using type = Options::Auto<std::vector<Decimal>, Options::AutoLabel::None>;
  static constexpr Options::String help{"Explicit global frame IDs."};
};
struct DiagnosticRule {
  struct Fields {
    using type = std::vector<std::string>;
    static constexpr Options::String help{"Beam, Refinement or Endpoints."};
  };
  using options = list<Fields, Every, Frames>;
  static constexpr Options::String help{"Union of Every and Frames."};
  Fields::type fields;
  std::optional<Period> every;
  std::optional<std::vector<Decimal>> frames;

  retention::Rule rule() const {
    std::optional<retention::Period> period;
    if (every)
      period = {every->interval.value, every->offset.value};
    std::optional<std::vector<uint64_t>> ids;
    if (frames) {
      ids.emplace();
      for (auto id : *frames)
        ids->push_back(id.value);
    }
    return {fields, period, std::move(ids)};
  }
};
struct Diagnostics {
  using type = std::vector<DiagnosticRule>;
  static constexpr Options::String help{"Validation-only retention rules."};
};
struct Logging {
  using type = std::string;
  static constexpr Options::String help{"Quiet (default) or Comparison."};
};
struct Output {
  struct Camera {
    using type = std::string;
    static constexpr Options::String help{"Camera identifier."};
  };
  using type = Output;
  using options = list<Directory, Run, Camera, Sequence, Diagnostics, Logging>;
  static constexpr Options::String help{"Verified HDF5 Image 2.0."};
  std::string directory, run, camera, sequence;
  Diagnostics::type diagnostics;
  std::string logging;
};
struct Parallelization {
  using type = Parallelization;
  using options = list<TileSide, MaxRecordsPerMessage, MaxTrajectoriesPerAction,
                       Alternatives<list<RendererMemoryLimitMiB>,
                                    list<RendererMemoryLimitBytes>>,
                       StencilPolicy, Placement, Seed, WriterSlots,
                       PlanningWorkers, Generation, Attempt>;
  static constexpr Options::String help{"Execution limits and staging policy."};
  size_t side, chunk, batch, memory;
  std::string stencil, placement;
  size_t seed, slots;
  PlanningWorkers::type workers;
  size_t generation, attempt;
};

struct Backgrounds {
  using type = std::vector<std::string>;
  static constexpr Options::String help{
      "Select UniformWhite, CelestialDirection, BlackWhiteCheckerboard, "
      "AnalyticGalacticPlane or ColoredCheckerboard once each."};
};
struct PredictedLightStorage {
  using type = std::string;
  static constexpr Options::String help{
      "Retain or Regenerate predicted C8 light after selection."};
};
struct Rendering {
  using type = Rendering;
  using options = list<Backgrounds, PredictedLightStorage>;
  static constexpr Options::String help{"Linear analytic backgrounds."};
  std::vector<std::string> names;
  std::string storage;
  screen_tiles::Rendering selection() const {
    screen_tiles::Rendering result{};
    for (const auto& name : names) {
      const auto it =
          std::find_if(backgrounds.begin(), backgrounds.end(),
                       [&](const auto& bg) { return bg.name == name; });
      if (it == backgrounds.end() || result.contains(it->sky))
        throw std::invalid_argument(
            "Unknown or duplicate "
            "ScreenTiles.Rendering.Backgrounds entry: " +
            name);
      result.mask |= static_cast<uint8_t>(it->sky);
    }
    result.validate();
    return result;
  }
};

using Fields =
    list<Alternatives<list<Task, Rendering>, list<Diagnostic>>, Background,
         Camera, Refinement, Integration, Output, Parallelization>;

void require(bool ok, const std::string& why) {
  if (!ok)
    throw std::invalid_argument(why);
}

// None is an internal placeholder only. Check supplied selector shapes
// before filling absent leaves required by the native Options parser.
YAML::Node output_defaults(const YAML::Node& node) {
  require(node.IsMap(), "Output must be a map");
  auto out = YAML::Clone(node);
  if (!out["Logging"].IsDefined())
    out["Logging"] = "Quiet";
  if (!out["Diagnostics"].IsDefined())
    out["Diagnostics"] = YAML::Node(YAML::NodeType::Sequence);
  auto rules = out["Diagnostics"];
  require(rules.IsSequence(), "Diagnostics must be a list");
  for (size_t i = 0; i < rules.size(); ++i) {
    auto rule = rules[i];
    require(rule.IsMap(), "Diagnostics entries must be maps");
    if (!rule["Frames"].IsDefined())
      rule["Frames"] = "None";
    else
      require(rule["Frames"].IsSequence(), "Frames must be a list");
    if (!rule["Every"].IsDefined())
      rule["Every"] = "None";
    else {
      require(rule["Every"].IsMap(), "Every must be a map");
      if (!rule["Every"]["Offset"].IsDefined())
        rule["Every"]["Offset"] = 0;
    }
  }
  return out;
}
YAML::Node defaults(const Options::Option& option) {
  // Reuse the original YAML nodes so native errors retain source locations.
  // Rebuild only maps with defaults. force_insert preserves duplicate keys.
  const auto& root = option.node();
  if (root["Task"].IsDefined()) {
    const auto block = root["Rendering"];
    constexpr auto example =
        "Require ScreenTiles.Rendering.Backgrounds, "
        "for example Rendering: {Backgrounds: [UniformWhite], "
        "PredictedLightStorage: Retain} or use PredictedLightStorage: "
        "Regenerate";
    require(block.IsDefined() && block.IsMap() && block.size() == 2 &&
                block["PredictedLightStorage"].IsDefined() &&
                block["PredictedLightStorage"].IsScalar() &&
                (block["PredictedLightStorage"].Scalar() == "Retain" ||
                 block["PredictedLightStorage"].Scalar() == "Regenerate") &&
                block["Backgrounds"].IsDefined() &&
                block["Backgrounds"].IsSequence() &&
                block["Backgrounds"].size() > 0,
            example);
    for (const auto& entry : block["Backgrounds"]) {
      if ((entry.IsMap() && entry["StarCatalog"].IsDefined()) ||
          (entry.IsScalar() && entry.Scalar() == "StarCatalog"))
        throw std::invalid_argument(
            "ScreenTiles.Rendering.Backgrounds: "
            "StarCatalog requires File and is not supported yet");
      require(entry.IsScalar(), example);
    }
  }
  YAML::Node copy(YAML::NodeType::Map);
  YAML::Node p(YAML::NodeType::Map);
  bool supplied = false;
  for (const auto& field : option.node()) {
    if (field.first.IsScalar() && field.first.Scalar() == "Parallelization") {
      require(!supplied, "Duplicate Parallelization");
      supplied = true;
      require(field.second.IsMap(), "Parallelization must be a map");
      for (const auto& item : field.second) {
        p.force_insert(item.first, item.second);
      }
    } else if (field.first.IsScalar() && field.first.Scalar() == "Output") {
      copy.force_insert(field.first, output_defaults(field.second));
    } else {
      copy.force_insert(field.first, field.second);
    }
  }
  auto fill = [&](const char* key, auto value) {
    if (!p[key].IsDefined())
      p[key] = value;
  };
  fill("TileSide", 32);
  fill("MaxRecordsPerMessage", 512);
  fill("MaxTrajectoriesPerAction", 16);
  if (!p["RendererMemoryLimitBytes"].IsDefined())
    fill("RendererMemoryLimitMiB", 2048);
  fill("StencilPolicy", "Regenerate");
  fill("Placement", "Cyclic");
  fill("Seed", 113);
  fill("WriterSlots", 1);
  fill("PlanningWorkers", "Auto");
  fill("Generation", 1);
  fill("Attempt", 1);
  copy["Parallelization"] = p;
  return copy;
}

void configure(Config& c, const Parallelization& p, bool bytes) {
  constexpr size_t mib = 1048576;
  require(p.memory > 0, "Renderer memory limit must be positive");
  require(bytes || p.memory <= std::numeric_limits<size_t>::max() / mib,
          "RendererMemoryLimitMiB must be positive and fit in bytes");
  require(p.chunk && p.chunk <= 512, "MaxRecordsPerMessage must be 1..512");
  require(p.batch && p.batch <= 64, "MaxTrajectoriesPerAction must be 1..64");
  require(p.side && p.side <= 32, "TileSide must be 1..32");
  require(p.stencil == "Retain" || p.stencil == "Regenerate",
          "StencilPolicy requires Retain or Regenerate");
  require(p.placement == "Cyclic" || p.placement == "Shuffled" ||
              p.placement == "Block",
          "Placement requires Cyclic, Shuffled or Block");
  const std::optional<size_t>& workers = p.workers;
  require(!workers ||
              (*workers > 0 && *workers <= std::numeric_limits<int>::max() &&
               c.snapshot.operation == Operation::Validate),
          "PlanningWorkers requires Auto or a positive Validate worker count");
  c.capacity = bytes ? p.memory : p.memory * mib;
  c.side = p.side;
  c.chunk = p.chunk;
  c.generation = p.generation;
  c.seed = p.seed;
  c.shuffle = p.placement == "Block" ? 2 : p.placement == "Shuffled" ? 1 : 0;
  c.policy = p.stencil == "Retain" ? screen_tiles::StencilPolicy::Retain
                                   : screen_tiles::StencilPolicy::Regenerate;
  c.snapshot.batch = p.batch;
  c.snapshot.attempt = p.attempt;
  c.snapshot.planning_workers = workers.value_or(0);
}

PhysicalFrame scene(const Camera& camera, const Background& bg,
                    const Integration& physics) {
  PhysicalFrame f{};
  f.mass = bg.hole.mass;
  f.spin = bg.hole.spin;
  f.width = camera.size[0];
  f.height = camera.size[1];
  require(f.width && f.height && f.width <= 65536 && f.height <= 65536 &&
              f.width * f.height <= image::max_visible_keys / 8,
          "Camera.Resolution exceeds Image limits or is empty");
  if (const auto* lens = std::get_if<Lens>(&camera.projection)) {
    const auto& view = lens->perspective;
    require(view.boundary == "Margin" || view.boundary == "Clip",
            "Perspective.Boundary requires Margin or Clip");
    f.horizontal = view.angle;
    f.margin = view.boundary == "Margin";
    using namespace ray_tracing::screen;
    f.eligible = PerspectiveFilter(f.width, f.height, f.horizontal,
                                   f.margin ? PerspectiveBoundary::Margin
                                            : PerspectiveBoundary::Clip)
                     .eligible();
  } else {
    require(std::get<std::string>(camera.projection) == "FullSphere",
            "Camera.Projection requires FullSphere or Perspective");
    require(f.width >= 4 && f.width % 2 == 0 && f.height >= 2,
            "FullSphere requires even width >=4 and height >=2");
  }
  f.target = physics.radius;
  f.duration = physics.duration;
  f.energy = physics.energy;
  const std::optional<double>& escape = physics.escape;
  require(!escape || (*escape > 0. && std::isfinite(*escape)),
          "EscapeRadius requires None or a positive finite radius");
  f.escape = escape.value_or(0.);
  Custom values{1.e-9, 1.e-9, 12000, 90000, 150000};
  if (const auto* controls = std::get_if<Controls>(&physics.numerics)) {
    values = controls->values;
  } else {
    require(std::get<std::string>(physics.numerics) == "Standard",
            "Numerics requires Standard or Custom");
  }
  f.absolute = values.absolute;
  f.relative = values.relative;
  f.trials = values.trials;
  f.queries = values.queries;
  f.roots = values.roots;
  return f;
}

void point(PhysicalFrame& f, const Aim& aim) {
  std::array<double, 3> velocity{};
  if (const auto* boost = std::get_if<Boost>(&aim.motion)) {
    velocity = boost->velocity;
  } else {
    const auto& name = std::get<std::string>(aim.motion);
    if (name == "Prograde" || name == "Retrograde") {
      velocity = orbit_velocity(f, name == "Prograde");
    } else {
      require(
          name == "Static",
          "Motion requires Static, Prograde, Retrograde or CoordinateVelocity. "
          "For a tetrad supply FourVelocity, Forward, Top and Right instead.");
    }
  }
  orient(f, aim.target, aim.up, velocity);
}

Config resolve(const Parser<Fields>& parser, bool diagnostic, bool bytes,
               bool emit) {
  Config c{};
  c.mode = 6;
  c.frames = 1;
  auto& s = c.snapshot;
  const auto task = diagnostic ? parser.get<Diagnostic>() : parser.get<Task>();
  require(
      diagnostic ? task == "Synthetic" : task == "Render" || task == "Validate",
      "Specify Task: Render or Validate, or Diagnostic: Synthetic");
  s.operation = diagnostic         ? Operation::Synthetic
                : task == "Render" ? Operation::Render
                                   : Operation::Validate;
  s.compact = true;
  if (!diagnostic)
    s.light_storage = parser.get<Rendering>().storage == "Regenerate"
                          ? screen_tiles::PredictedLightStorage::Regenerate
                          : screen_tiles::PredictedLightStorage::Retain;
  c.verify = s.operation != Operation::Validate;
  const auto rendering =
      diagnostic ? historical : parser.get<Rendering>().selection();
  const auto parallel = parser.get<Parallelization>();
  configure(c, parallel, bytes);
  auto camera = parser.get<Camera>();
  const auto integration = parser.get<Integration>();
  auto f = scene(camera, parser.get<Background>(), integration);
  c.width = f.width;
  c.height = f.height;
  c.direct = parser.get<Refinement>().samples.budget;
  require(c.direct.denominator > 0 &&
              (c.direct.kind != DirectBudget::Kind::Fraction ||
               c.direct.value <= c.direct.denominator),
          "SharedSamples.Fraction requires 0 <= A <= B and B > 0");
  require(c.direct.kind != DirectBudget::Kind::Absolute ||
              c.direct.value <= f.keys(),
          "SharedSamples.Count exceeds eligible population " +
              std::to_string(f.keys()));
  const auto k = c.direct.limit(f.keys());
  const auto output = parser.get<Output>();
  require(output.logging == "Quiet" || output.logging == "Comparison",
          "Output.Logging must be Quiet or Comparison");
  // Standalone parsers still validate every representative launch.
  // Apply the requested execution setting to each outgoing snapshot.
  const bool quiet = output.logging == "Quiet";
  s.quiet = !emit || quiet;
  retention::Policy policy;
  std::set<uint64_t> unmatched;
  for (const auto& item : output.diagnostics) {
    policy.rules.push_back(item.rule());
    const auto& ids = policy.rules.back().ids();
    unmatched.insert(ids.begin(), ids.end());
  }
  require(policy.rules.empty() || s.operation == Operation::Validate,
          "Output.Diagnostics is planning only. Use Task: Validate or "
          "remove Diagnostics to write an image.");
  const auto* still = std::get_if<Observer>(&camera.source);
  auto timeline = still ? Trajectory(Events::type{still->event})
                        : std::get<Trajectory>(std::move(camera.source));
  const auto count = timeline.events.size();
  require(count > 0, "Trajectory requires at least one event");
  require(c.generation > 0 &&
              c.generation <= std::numeric_limits<size_t>::max() - count,
          "Generation must be positive and leave space for all events");
  std::ostringstream report;
  report << std::setprecision(17)
         << "ScreenTiles input v2 defaults v1 (before admission) " << task
         << (diagnostic ? " SYNTHETIC NO INTEGRATIONS" : "")
         << "\nKerrSchild G=c=1 Mass=" << f.mass << " SpinZ=" << f.spin
         << " lengths and times in common geometric units, Cartesian "
            "Kerr-Schild\nCamera "
         << (f.horizontal == 0. ? "FullSphere"
             : f.margin         ? "Perspective Margin"
                                : "Perspective Clip")
         << " HorizontalDegrees=" << (f.horizontal == 0. ? 360. : f.horizontal)
         << " Resolution=" << f.width << "x" << f.height
         << " traced=" << f.width + 4 * f.margin << "x"
         << f.height + 4 * f.margin << "\nSharedSamples "
         << (f.horizontal == 0. ? "CountV1" : "EligibleV1")
         << (c.direct.kind == DirectBudget::Kind::Fraction ? " Fraction "
                                                           : " Count ")
         << c.direct.value;
  if (c.direct.kind == DirectBudget::Kind::Fraction)
    report << "/" << c.direct.denominator;
  report << " N=" << f.keys() << " K=" << k << " centers=" << f.centers()
         << "\nIntegration SourceRadius=" << f.target
         << " Lookback=" << f.duration << " EnergyLimit=" << f.energy
         << " EscapeRadius=" << integration.escape << " Numerics="
         << (std::holds_alternative<Controls>(integration.numerics)
                 ? "Custom"
                 : "Standard-v1")
         << " AbsoluteTolerance=" << f.absolute
         << " RelativeTolerance=" << f.relative << " MaxTrials=" << f.trials
         << " MaxQueries=" << f.queries << " MaxRootWork=" << f.roots
         << "\nParallelization TileSide=" << c.side
         << " MaxRecordsPerMessage=" << c.chunk
         << " MaxTrajectoriesPerAction=" << s.batch
         << (bytes ? " RendererMemoryLimitBytes=" : " RendererMemoryLimitMiB=")
         << parallel.memory << " aggregate bytes=" << c.capacity
         << " StencilPolicy=" << parallel.stencil
         << (diagnostic          ? ""
             : s.rebuild_light() ? " PredictedLightStorage=Regenerate"
                                 : " PredictedLightStorage=Retain")
         << " Placement=" << parallel.placement << " Seed=" << c.seed
         << " WriterSlots=" << parallel.slots
         << " PlanningWorkers=" << parallel.workers
         << " Generation=" << c.generation << " Attempt=" << s.attempt
         << "\nOutput HDF5 Image 2.0"
         << " instant corrected "
         << (diagnostic ? "Diffuse-Synthetic-v1" : "Diffuse-Kerr-v1")
         << " Directory=" << output.directory << " Run=" << output.run
         << " Camera=" << output.camera << " Sequence=" << output.sequence
         << "\n";
  if (!diagnostic) {
    report << "Backgrounds";
    for (const auto& bg : backgrounds)
      if (rendering.contains(bg.sky))
        report << " " << bg.name;
    report << "\n";
  }
  report << "Logging=" << output.logging << "\n";
  const bool planning = s.operation == Operation::Validate;
  if (planning)
    report << "Retention v1 mandatory Image 2.0"
           << " exposure=instant pass=corrected "
              "mask Beam=1 Refinement=2 Endpoints=4\n"
              "Estimated uncompressed bytes: image="
           << (50 + 8 * rendering.count())
           << "/pixel choices=1/center "
              "Beam=120/center Refinement=25/eligible Endpoints=136/(center or "
              "direct). "
              "File overhead and companion writer RAM unknown. "
              "Only renderer memory enforced.\n";
  uint64_t total = 0;
  std::vector<ray_tracing::ObserverState> states;
  std::vector<Snapshot> frames;
  c.upcoming.reserve(count - 1);
  for (size_t i = 0; i < count; ++i) {
    const auto& event = timeline.events[i];
    try {
      require(!i || event.frame.value > timeline.events[i - 1].frame.value,
              "Frame indices must strictly increase");
      f.event = {event.epoch,   event.position, event.velocity,
                 event.forward, event.top,      event.right};
      require(std::isfinite(event.epoch) &&
                  std::isfinite(event.epoch - f.duration) &&
                  (!i || event.epoch > timeline.events[i - 1].epoch),
              "Epoch must strictly increase with finite time bounds");
      if (still && still->aim)
        point(f, *still->aim);
      ImageOptions id{output.directory, output.run,        output.camera,
                      output.sequence,  event.frame.value, parallel.slots};
      id.rendering = rendering;
      if (timeline.origin) {
        id.clock_origin = *timeline.origin;
        id.proper_time = timeline.times[i];
        require(!i || timeline.times[i] > timeline.times[i - 1],
                "ProperTime must strictly increase");
        OptionTags::validate_clock(*id.proper_time, id.clock_origin);
      }
      s.image = id;
      s.frame = std::make_shared<const PhysicalFrame>(f);
      c.frame = f.decision(k);
      OptionTags::validate_image_options(c);
      const auto mask = policy.resolve(event.frame.value);
      s.retention = RetentionPlan::bind(id, s.operation, c.frame, mask);
      unmatched.erase(event.frame.value);
      const auto cost = retention::estimate(
          mask, f.width, f.height, f.centers(), f.keys(), k, rendering.count());
      total = retention::add(total, cost.total());
      const auto workers = s.planning_workers ? s.planning_workers : 1;
      LaneStorage lane;
      const auto admitted = c.validate(workers, true, 0, 0, &lane);
      if (planning)
        report << "Lane id=" << id.frame << " binding=" << s.retention.binding()
               << " planBytes=" << lane.plans << " captureArena=" << lane.arena
               << " credits=" << lane.credits
               << " scratch/flight centers=" << lane.centers.scratch << "/"
               << lane.centers.flight
               << " priorities=" << lane.priorities.scratch << "/"
               << lane.priorities.flight
               << " endpoints=" << lane.endpoints.scratch << "/"
               << lane.endpoints.flight
               << " stageBytes=" << lane.centers.bytes() << "/"
               << lane.priorities.bytes() << "/" << lane.endpoints.bytes()
               << " companion=unqualified\n";
      if (planning)
        report << "Retention id=" << event.frame.value << " mask=" << mask
               << " image=" << cost.image << " choices=" << cost.choices
               << " Beam=" << cost.beam << " Refinement=" << cost.refinement
               << " Endpoints=" << cost.endpoints
               << " estimated=" << cost.total() << " rendererBytes=" << admitted
               << " workers=" << workers << "\n";
      states.push_back(f.event);
      frames.push_back(s);
      frames.back().quiet = quiet;
      report << "Frame=" << event.frame.value
             << " generation=" << c.generation + i << " Epoch=" << event.epoch
             << " ProperTime=";
      if (id.proper_time)
        report << *id.proper_time << " ClockOrigin=" << id.clock_origin;
      else
        report << "absent";
      if (emit && !s.quiet) {
        auto show = [&report](const char* name, const auto& a) {
          report << " " << name << "=[";
          for (size_t j = 0; j < a.size(); ++j)
            report << (j ? "," : "") << a[j];
          report << "]";
        };
        show("Position", f.event.position);
        show("FourVelocity", f.event.four_velocity);
        show("Forward", f.event.forward);
        show("Top", f.event.up);
        show("Right", f.event.right);
      }
      report << " trajectory=" << f.trajectory() << " sampling=" << f.sampling()
             << " decision=" << c.frame << " path="
             << image::manifest_path(id.directory, image_identity(id)).string()
             << "\n";
    } catch (const std::exception& error) {
      throw std::invalid_argument(
          "Camera event " + std::to_string(i) + " Frame " +
          std::to_string(event.frame.value) + ": " + error.what());
    }
  }
  OptionTags::validate_sequence(f, std::move(states));
  if (planning) {
    report << "Retention estimatedBytes=" << total << " unmatchedInInput=";
    if (s.quiet && unmatched.size() > 8)
      report << unmatched.size() << " entries, first " << *unmatched.begin();
    else
      for (auto id : unmatched)
        report << " " << id;
    report << "\n";
  }
  s = std::move(frames.front());
  c.frame = s.frame->decision(k);
  for (size_t i = count - 1; i > 0; --i)
    c.upcoming.push_back(std::move(frames[i]));
  if (emit)
    std::printf("%s", report.str().c_str());
  return c;
}
}  // namespace
}  // namespace screen_tiles::input

namespace screen_tiles::OptionTags {
Config parse_input(const Options::Option& option, bool report) {
  try {
#ifdef SPECTRE_SCREEN_STELLAR
    const auto& root = option.node();
    if (root.IsMap() && root["Rendering"].IsDefined() &&
        root["Rendering"].IsMap() &&
        root["Rendering"]["PredictedLightStorage"].IsDefined() &&
        root["Rendering"]["Backgrounds"].IsDefined()) {
      const auto entries = root["Rendering"]["Backgrounds"];
      if (entries.IsSequence() && entries.size() == 1 && entries[0].IsMap() &&
          entries[0]["StarCatalog"].IsDefined()) {
        Config result{};
        result.stellar_request = stars::parse(root);
        result.policy = screen_tiles::StencilPolicy::Regenerate;
        result.seed = 113;
        result.chunk = 512;
        result.generation = 1;
        result.side = 32;
        result.capacity = result.stellar_request->budget;
        result.frames = 1;
        result.width = result.stellar_request->detector.width;
        result.height = result.stellar_request->detector.height;
        result.check_binding();
        if (report && !result.stellar_request->detector.full)
          std::puts(!result.stellar_request->inventory.empty()
                        ? "Gaia D1 resident KD lookup validation only."
                        : "Experimental Camera A. Resident stellar catalogue. "
                          "2304 centers, 975 corrections. No "
                          "checkpoint or deadline.");
        return result;
      }
    }
#endif
    Options::Parser<input::Fields> p(
        "ScreenTiles physical observation or explicit synthetic diagnostic.");
    p.parse(Options::Option{input::defaults(option), option.context()});
    const auto settings = option.node()["Parallelization"];
    auto config =
        input::resolve(p, option.node()["Diagnostic"].IsDefined(),
                       settings.IsDefined() &&
                           settings["RendererMemoryLimitBytes"].IsDefined(),
                       report);
    if (report)
      checkpoint::inspect_recovery(config);
    return config;
  } catch (const Options::detail::propagate_context&) {
    throw;
  } catch (const std::exception& e) {
    PARSE_ERROR(option.context(), "ScreenTiles: " << e.what());
  }
}
}  // namespace screen_tiles::OptionTags
