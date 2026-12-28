// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/DiffuseRenderer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "Utilities/Kokkos/KokkosCore.hpp"

namespace ray_tracing::screen::diffuse {
namespace {
using A = SourceAssessment;
constexpr double pi = std::numbers::pi;
void check(bool condition) {
  if (not condition) {
    throw std::runtime_error("Diffuse renderer check failed");
  }
}
void near(double x, double y) { check(std::abs(x - y) < 1.e-12); }
template <class Error = std::invalid_argument, class F>
void rejects(F action) {
  try {
    action();
  } catch (const Error&) {
    return;
  }
  throw std::runtime_error("Expected renderer rejection");
}
void ordering() {
  const uint64_t last = std::numeric_limits<uint64_t>::max();
  check(allowance(last, 2, 4) == last / 2);
  rejects([] { allowance(1, 1, 0); });
  rejects([] { allowance(1, 3, 2); });
  const std::vector<size_t> j{2, 0, 1};
  const std::vector<uint64_t> q{9, 1, 0};
  auto r = select(j, q, 3, 8);
  check(r.keys == std::vector<size_t>{2} and r.spent == 0 and r.next == 9 and
        r.slack == 8);
  check(select(j, q, 3, 0).keys.size() == 1);
  check(select(j, q, 3, 9).spent == 9);
  check(select(j, q, 3, 10).keys == j);
  check(select(j, q, 0, std::nullopt).keys.empty());
  check(select(j, q, 1, std::nullopt).next == 9);
  check(select({}, {}, 0, 0).keys.empty());
  rejects([&] { select(j, q, 4, 2); });
  rejects([&] { select(std::vector<size_t>{2, 0, 2}, q, 3, 0); });
  rejects<std::overflow_error>(
      [&] { select(j, std::vector<uint64_t>{last, 1, 0}, 3, std::nullopt); });
  std::vector<Score> s(7);
  s[4].boundary = true;
  s[2].boundary = true;
  s[4].mixing = .1;
  s[5].sigma = 0.;
  s[1].sigma = 0.;
  s[0].severity = 1.;
  s[6].severity = 2.;
  s[3].influence = 1.;
  check(rank(s, Policy::AmSigma) == std::vector<size_t>{4, 2, 1, 5, 3, 0, 6});
  check(rank(s, Policy::AmGeom) == std::vector<size_t>{4, 2, 6, 3, 0, 1, 5});
  s[6].sigma = std::numeric_limits<double>::infinity();
  rejects([&] { rank(s, Policy::AmSigma); });
  near(stretch({}), 0.);
  near(stretch({{{3, 0, 0}, {4, 0, 0}}}), 5.);
  near(stretch({{{0, 1, 0}, {-1, 0, 0}}}), 1.);
  near(stretch({{{2, 1, 0}, {4, 3, 2}}}),
       std::sqrt((34. + std::hypot(24., 22.)) / 2.));
  near(stretch({{{1.e200, 0, 0}, {0, 1.e200, 0}}}) / 1.e200, 1.);
  rejects([] {
    stretch({{{std::numeric_limits<double>::quiet_NaN(), 0, 0}, {}}});
  });
}
Batch<Center> fixture(const Frame& f) {
  Batch<Center> b{{f.identity(), Kind::Center, 13, 4, {}}, {}};
  for (size_t p = 0; p < 8; ++p) {
    const double phi = pi * ((p % 4 + .5) / 2. - 1.),
                 t = pi * (p / 4 + .5) / 2.;
    Center c{};
    c.launch = {sin(t) * sin(phi), sin(t) * cos(phi), cos(t)};
    c.axes = {{{cos(phi), -sin(phi), 0.},
               {cos(t) * sin(phi), cos(t) * cos(phi), -sin(t)}}};
    c.result = {
        A::Crossing, PhotonStop::Source, {p % 2 == 0 ? 1. : -1., 0., 0.}};
    c.reason = DerivativeReason::Valid;
    b.request.keys.push_back(p);
    b.rows.push_back({p, {3, 1, 0}, Status::Completed, c});
  }
  return b;
}
// Enumerate chart images of every physical point independently, without
// folding cells, using a full period on each side of the target.
void oracle(const Renderer& renderer, const std::vector<Pixel>& pixels) {
  std::array<double, 64> w{}, m{};
  const auto& positions = renderer.layout().positions();
  bool duplicate = false;
  for (size_t p = 0; p < 8; ++p) {
    std::array<double, 64> row{};
    double sum = 0.;
    for (size_t q = 0; q < 64; ++q) {
      const auto [x, y] = positions[q];
      for (int i = -1; i <= 1; ++i) {
        for (int j = -1; j <= 1; ++j) {
          const double dx = x + 4 * i + (j == 0 ? 0. : 2.) - (p % 4 + .5);
          const double dy = (j == 0 ? y : j < 0 ? -y : 4. - y) - (p / 4 + .5);
          if (dx * dx + dy * dy <= 4.) {
            duplicate |= row[q] > 0.;
            const double u =
                std::exp(-dx * dx - dy * dy) * std::sin(pi * y / 2.);
            row[q] += u;
            sum += u;
          }
        }
      }
    }
    double missing = 0., red = 0.;
    for (size_t q = 0; q < 64; ++q) {
      row[q] /= sum;
      if (q < 8) {
        missing += row[q];
      } else {
        red += row[q] * (q / 8 % 2 == 0 ? .9 : .1);
      }
    }
    for (size_t q = 0; q < 64; ++q) {
      w[q] += pi / 2. * row[q];
      m[q] += pi / 2. * row[q] * 2. * missing * (1. - missing);
    }
    near(pixels[p].preview_zero[1], red);
    near(pixels[p].unknown, missing);
    near(pixels[p].denominator, sum * pi * pi / 32.);
    check(std::isnan(pixels[p].flux[0]));
  }
  check(duplicate);
  for (size_t q = 0; q < 64; ++q) {
    const auto& s = renderer.scores()[q];
    near(s.influence, w[q]);
    near(s.mixing, m[q]);
    check(s.boundary == (q / 8 <= 4));
  }
}
void frame_test() {
  const std::string fields =
      "Projection=Spherical(AngularExtent)\nProjectionParameter0=360\n"
      "ProjectionParameter1=180\nCenterRays=1\nOnlyUpperHalf=0\n"
      "ResolutionRight=4\nResolutionDown=2\nNumRays=8\nBackground=flat\n"
      "Epoch=0\nCameraPositionX=0\nCameraRightX=1\nTargetRadius=100\n"
      "Solver=fixture\nAbsTol=1e-9\nRelTol=1e-9\nIntegrationTime=1\n";
  const Frame f{
      4, 2,
      fields + "EventMethod=Tangent\nEvolution=DOPRI5/21\nRestartCenter=0\n",
      fields + "EventMethod=Ray\nEvolution=DOPRI5/7\n"};
  check(f.identity().starts_with("SphericalFilter-v1/C8-r0-v1/"));
  auto large = f;
  large.width = 8192;
  large.height = 6144;
  for (auto* key : {&large.tangent, &large.ordinary}) {
    key->replace(key->find("Right=4"), 7, "Right=8192");
    key->replace(key->find("Down=2"), 6, "Down=6144");
    key->replace(key->find("Rays=8"), 6, "Rays=50331648");
  }
  check(large.identity().starts_with("SphericalFilter-v1/C8-r0-v2/"));
  auto other = f;
  other.tangent += "BackgroundBoostX=1\n";
  rejects([&] { other.identity(); });
  other.ordinary += "BackgroundBoostX=1\n";
  check(f.identity() != other.identity());
  other.width = 6;
  rejects([&] { other.identity(); });
  check(event_pixel(f, Kind::Center, 6) == Point{2., 1.});
  const auto pos = event_pixel(f, Kind::Direct, 0);
  check(pos[0] >= -.5 and pos[0] < .5 and pos[1] >= -.5 and pos[1] < .5);
  rejects([&] { event_pixel(f, Kind::Direct, 64); });
  EventSample sample{};
  rejects([&] { direct_reply(0, sample); });
  sample.members.resize(1);
  auto& member = sample.members[0];
  member.result.evidence = SourceEvidence::Crossing;
  member.result.stop = PhotonStop::Source;
  member.result.queries = 5;
  member.attempts = 1;
  rejects([&] { direct_reply(0, sample); });
  member.sky = Vector{0, 0, 1};
  sample.reason = DerivativeReason::Valid;
  rejects([&] { center_reply(0, sample); });
  sample.jacobian = Basis{};
  const auto reply = center_reply(3, sample);
  member.sky.reset();
  check(reply.value.result.sky[2] == 1. and reply.key == 3 and
        reply.work.queries == 5);
  const std::array<Contribution, 2> footprint{
      {{1., Colors{1., 2.}}, {3., std::nullopt}}};
  const auto partial = filter_pixel(1., footprint);
  near(partial.preview_zero[1], .5);
  near(partial.unknown, .75);
  rejects([] { filter_pixel(1., {}); });
  rejects([] { Frame{3, 2, "t", "r"}.identity(); });
  rejects(
      [] { Renderer::storage_bytes(4, std::numeric_limits<size_t>::max()); });
  auto b = fixture(f);
  auto rotated = b;
  rotated.rows[0].value.columns = {{{0., 1., 0.}, {0., 0., 2.}}};
  auto rotated2 = rotated;
  auto& axis = rotated2.rows[0].value.axes;
  axis = {axis[1], {-axis[0][0], -axis[0][1], -axis[0][2]}};
  rotated2.rows[0].value.columns = {{{0., 0., 2.}, {0., -1., 0.}}};
  const Renderer one(f, b.request, rotated, 10000),
      two(f, b.request, rotated2, 10000);
  for (size_t k = 0; k < 8; ++k) {
    near(*one.scores()[k].sigma, 2.);
    near(*one.predictions()[k].excursion, *two.predictions()[k].excursion);
    for (size_t i = 0; i < 3; ++i) {
      near(one.predictions()[k].sky[i], two.predictions()[k].sky[i]);
    }
  }
  const size_t limit = Renderer::storage_bytes(4, 2);
  rejects([&] { Renderer bad(f, b.request, b, limit - 1); });
  const Renderer clean(f, b.request, b, limit);
  check(clean.tangent_work() == Work{24, 8, 0});
  Batch<Terminal> d{{f.identity(), Kind::Direct, 1, 2, {}}, {}};
  // A valid central crossing can lack angular columns.
  auto missing = b;
  missing.rows[0].value.reason = DerivativeReason::Grazing;
  const Renderer unresolved(f, b.request, missing, limit);
  check(not unresolved.scores()[0].sigma and
        not unresolved.scores()[0].boundary);
  check(unresolved.predictions()[0].assessment == A::Crossing and
        not unresolved.predictions()[0].excursion);
  check(unresolved.render(d.request, d, 0, 1)[0].unknown > 0.);
  for (auto& row : missing.rows) {
    row.value.reason = DerivativeReason::Missing;
    row.value.result = Terminal{};
  }
  missing.rows[0].value.result.stop = PhotonStop::TimeLimit;
  const Renderer unknown(f, b.request, missing, limit);
  check(not unknown.scores()[0].boundary);
  missing.rows[1].value.result.assessment = A::NumericalMiss;
  missing.rows[2].value.result.assessment = A::ModelAbsent;
  const Renderer classes(f, b.request, missing, limit);
  check(classes.scores()[0].boundary and classes.scores()[0].mixing > 0.);
  auto invalid = b;
  invalid.rows[0].value.result.sky = {};
  rejects([&] { Renderer bad(f, b.request, invalid, limit); });
  auto changed = b;
  changed.rows[0].work.queries = std::numeric_limits<uint64_t>::max();
  rejects<std::overflow_error>([&] { reconcile(f, b.request, changed); });
  check(clean.render(d.request, d, 8, 0).empty());
  rejects([&] { clean.render(d.request, d, 8, 1); });
  for (auto s : clean.scores()) {
    check(s.mixing == 0. and not s.boundary and s.sigma == 0.);
    near(*s.severity, pi / .001);
  }
  for (auto pixel : clean.render(d.request, d, 0, 8)) {
    near(pixel.intensity[0], 1.);
    near(pixel.flux[0], pi / 2.);
  }
  b.rows[0].value.result = Terminal{};
  b.rows[0].value.reason = DerivativeReason::Missing;
  const Renderer mixed(f, b.request, b, limit);
  oracle(mixed, mixed.render(d.request, d, 0, 8));
  const auto before = rank(mixed.scores(), Policy::AmSigma);
  std::reverse(b.rows.begin(), b.rows.end());
  const Renderer shuffled(f, b.request, b, limit);
  check(before == rank(shuffled.scores(), Policy::AmSigma));
  for (size_t q = 0; q < 8; ++q) {
    d.request.keys.push_back(q);
    d.rows.push_back({q,
                      {2, 1, 0},
                      Status::Completed,
                      {A::ModelAbsent, PhotonStop::SupportEnd, {}}});
  }
  check(reconcile(f, d.request, d) == Work{16, 8, 0});
  auto x = mixed.render(d.request, d, 0, 8);
  check(x[0].unknown == 0. and x[0].intensity[0] < 1.);
  std::reverse(d.rows.begin(), d.rows.end());
  check(x[5].flux == shuffled.render(d.request, d, 5, 1)[0].flux);
  d.rows[0].value = {A::Crossing, PhotonStop::Source, {0, 0, 1}};
  check(mixed.render(d.request, d, 0, 1)[0].intensity[0] > x[0].intensity[0]);
  d.rows[0].value = {A::NumericalMiss, PhotonStop::TimeLimit, {}};
  check(clean.render(d.request, d, 0, 1)[0].unknown > 0.);
  for (auto status : {Status::Aborted, Status::Failed}) {
    d.rows[0].status = status;
    check(clean.render(d.request, d, 0, 1)[0].unknown == 0.);
    check(reconcile(f, d.request, d).queries == 16);
  }
  d.rows[0].work.queries = 10;
  check(before == rank(mixed.scores(), Policy::AmSigma));
  d.request.reservation = 16;
  rejects([&] { reconcile(f, d.request, d); });
  d.request.reservation = 24;
  check(reconcile(f, d.request, d).queries == 24);
  auto expected = d.request;
  ++expected.generation;
  rejects([&] { reconcile(f, expected, d); });
  expected = d.request;
  expected.frame = "other";
  rejects([&] { reconcile(f, expected, d); });
  d.rows[0].key = d.rows[1].key;
  rejects([&] { reconcile(f, d.request, d); });
  d.rows.pop_back();
  rejects([&] { reconcile(f, d.request, d); });
  b.rows[0].status = Status::Failed;
  rejects([&] { Renderer bad(f, b.request, b, limit); });
  b.rows[0].status = Status::Completed;
  b.rows[0].key = 8;
  rejects([&] { Renderer bad(f, b.request, b, limit); });
}
}  // namespace
}  // namespace ray_tracing::screen::diffuse

int main() {
  if (Kokkos::is_initialized() or Kokkos::is_finalized()) {
    return 1;
  }
  ray_tracing::screen::diffuse::ordering();
  ray_tracing::screen::diffuse::frame_test();
  return Kokkos::is_initialized() or Kokkos::is_finalized();
}
