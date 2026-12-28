// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/DiffuseTile.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "Utilities/Kokkos/KokkosCore.hpp"

namespace ray_tracing::screen::diffuse {
namespace {
void check(bool condition) {
  if (not condition) {
    throw std::runtime_error("Tile invariant failed");
  }
}
template <class F>
void fails(F f) {
  try {
    f();
  } catch (const std::invalid_argument&) {
    return;
  }
  throw std::runtime_error("Invalid tile operation succeeded");
}
using Ids = std::vector<size_t>;
using A = SourceAssessment;
constexpr size_t maximum = std::numeric_limits<size_t>::max();
void layout_test() {
  fails([] { Partition l(1, 1, 0); });
  fails([] { Partition l(maximum, 2, 1); });
  const Partition rect(65, 33, 32);
  check(rect.count() == 6 and rect.rectangle(5).width == 1 and
        rect.rectangle(5).height == 1);
  check(rect.pixels(5) == Ids{2144} and rect.sample_owner(8 * 2144 + 7) == 5);
  fails([&] { rect.pixels(0, 1); });
  fails([&] { rect.owner(2145); });
  fails([&] { rect.rectangle(6); });
  fails([] { Partition(maximum, 1, 1).sample_owner(0); });
  const Partition l(66, 34, maximum);
  check(l.count() == 1 and l.pixels(0, 2).size() == l.cells());
  fails([&] { l.admission(0, 0); });
  check(l.admission(0, maximum) > 0);
  const Partition p(256, 128, 32);
  auto halo = p.pixels(0, 2);
  check(std::binary_search(halo.begin(), halo.end(), 128));
  check(p.owner(128) == 4 and p.owner(255) == 7);
  check(neighbors(p, 0) == std::array<size_t, 4>{255, 1, 128, 256});
  fails([&] { neighbors(p, p.cells()); });
}
void receipts_test() {
  const Partition l(8, 4, 2);
  const Route route{77, 3, Pass::Classes, 0, 0, 0};
  const Ids keys{0, 1, 3, 4, 5};
  Receipts inbox(l, route, keys, 2);
  check(not inbox.ready() and inbox.requests().size() == 3);
  const std::array<A, 2> values{A::Incomplete, A::ModelAbsent};
  auto data = std::as_bytes(std::span(values));
  std::array<A, 5> result{};
  auto out = std::as_writable_bytes(std::span(result));
  auto packet = Receipts::pack(inbox.requests()[2], data);
  check(packet.size() == sizeof(Route) + 2 * (sizeof(A) + sizeof(size_t)));
  auto stale = packet;
  stale.route.configuration++;
  fails([&] { inbox.accept(stale, out); });
  stale = packet;
  stale.bytes.pop_back();
  fails([&] { inbox.accept(stale, out); });
  stale = packet;
  stale.route.generation++;
  fails([&] { inbox.accept(stale, out); });
  stale = packet;
  stale.bytes[0] ^= std::byte{1};
  fails([&] { inbox.accept(stale, out); });
  fails([&] { inbox.accept(packet, {}); });
  inbox.accept(packet, out);
  fails([&] { inbox.accept(packet, out); });
  packet.bytes.back() ^= std::byte{1};
  fails([&] { inbox.accept(packet, out); });
  check(inbox.first_missing() == inbox.requests()[0].route);
  inbox.accept(Receipts::pack(inbox.requests()[0], data), out);
  check(not inbox.ready() and inbox.first_missing().source == 1);
  // With no delivery credit the caller can yield and retain just the inbox
  // and owned destination. The missing route stays available for diagnosis.
  const auto resume = [&](size_t credit) {
    if (credit == 0) {
      return false;
    }
    auto value = values[0];
    auto message = Receipts::pack(inbox.requests()[1],
                                  std::as_bytes(std::span(&value, 1)));
    value = A::ModelAbsent;
    inbox.accept(message, out);
    return inbox.ready();
  };
  check(not resume(0) and inbox.first_missing().source == 1);
  check(resume(1));
  check(inbox.ready() and
        result == std::array<A, 5>{values[0], values[1], values[0], values[0],
                                   values[1]});
  fails([&] { inbox.first_missing(); });
  fails([&] { Receipts i(l, route, keys, 0); });
  fails([&] { Receipts i(l, route, Ids{0, 0}, 1); });
  fails([&] { Receipts::pack(inbox.requests()[1], {}); });
  Receipts empty(l, route, {}, 1);
  const auto logical = sizeof(Chunk) + sizeof(Ids) + 1;
  check(empty.storage(false) == logical && empty.storage(true) >= logical);
  check(inbox.storage(false) == 3 * (sizeof(Chunk) + sizeof(Ids)) + 1 +
                                    2 * keys.size() * sizeof(size_t));
  check(inbox.storage(true) >= inbox.storage(false));
  empty.accept(Receipts::pack(empty.requests()[0], {}), {});
  check(empty.ready());
  for (auto pass : {Pass::Edges, Pass::Centers, Pass::Samples, Pass::Reverse,
                    Pass::Direct}) {
    Route r = route;
    r.pass = pass;
    Receipts i(l, r, Ids{16}, 1);
    check(i.first_missing().source ==
          (pass == Pass::Samples or pass == Pass::Direct ? 1 : 4));
  }
}
void packed_test() {
  std::array<SphericalOccurrence, 1> row{};
  for (size_t last : std::array<size_t, 3>{65535, 65536, 4294967295UL}) {
    row[0] = {last, -0.};
    const PackedTaps packed(row, last + 1);
    check(packed.bytes(false) == (last == 65535 ? 10 : 12));
    check(packed.bytes(true) >= packed.bytes(false));
    row[0] = {0, 1.};
    packed.unpack(0, row);
    check(row[0].key == last and std::signbit(row[0].weight));
    fails([&] { packed.unpack(1, row); });
    fails([&] { packed.unpack(maximum, row); });
    fails([&] { PackedTaps bad(row, last); });
  }
  fails([&] { PackedTaps bad({}, 4294967297UL); });
  const Partition l(18, 9, 7);
  for (size_t t = 0; t < l.count(); ++t) {
    const auto pixels = l.pixels(t);
    const Stencil reference(l, pixels);
    Stencil trial(l, pixels, true);
    check(trial.keys() == reference.keys() and trial.pixels() == pixels);
    check(trial.scratch_bytes() > reference.scratch_bytes());
    const size_t full = trial.storage();
    const auto conversion = trial.compact();
    check(conversion > 0 and trial.storage() < full and
          trial.logical_bytes() <= trial.storage());
    fails([&] { trial.compact(); });
    fails([&] { trial.taps(0); });
    fails([&] { trial.taps(0, {}); });
    fails([&] { trial.taps(pixels.size(), {}); });
    std::array<SphericalOccurrence, 200> scratch;
    std::vector<std::optional<Colors>> light(trial.keys().size(), Colors{1.});
    light.front().reset();
    for (size_t i = 0; i < pixels.size(); ++i) {
      auto a = reference.taps(i, scratch), b = trial.taps(i, scratch);
      check(a.size() == b.size() and
            footprint_denominator(a) == footprint_denominator(b));
      for (size_t j = 0; j < a.size(); ++j)
        check(a[j].key == b[j].key and
              std::bit_cast<uint64_t>(a[j].weight) ==
                  std::bit_cast<uint64_t>(b[j].weight));
      check(reference.filter(i, light).preview_zero ==
            trial.filter(i, light).preview_zero);
    }
  }
  fails([&] { Stencil bad(l, Ids{l.cells()}, true); });
}
void stencil_test() {
  const Partition l(4, 2, 2);
  const auto all = Partition(4, 2, 4).pixels(0);
  const Stencil st(l, all);
  const SphericalFilter serial(4, 2), uncached(4, 2, false);
  // Enumerate the 5 by 5 chart around the top left pixel by hand.
  // The first two and last rows are reflected and shifted by two.
  constexpr std::array<size_t, 25> cells{4, 5, 6, 7, 4, 0, 1, 2, 3, 0, 2, 3, 0,
                                         1, 2, 6, 7, 4, 5, 6, 4, 5, 6, 7, 4};
  size_t next = 0;
  auto row = st.taps(0);
  for (size_t j = 0; j < cells.size(); ++j) {
    const auto cell = cells[j];
    for (size_t q = 8 * cell; q < 8 * cell + 8; ++q) {
      auto [u, v] = serial.positions()[q];
      const double dx = static_cast<int>(j % 5) - 2 + (u - (cell % 4 + .5));
      const double dv = v - (cell / 4 + .5);
      const double dy =
          static_cast<int>(j / 5) - 2 + ((j < 10 || j >= 20) ? -dv : dv);
      if (dx * dx + dy * dy <= 4. && v > 0.) {
        check(next < row.size() && st.keys().at(row[next].key) == q);
        ++next;
      }
    }
  }
  check(next == row.size());
  check(uncached.positions().empty() and st.keys().size() == 64 and
        st.storage() > 0);
  std::vector<A> classes(64, A::Crossing);
  std::vector<std::optional<Colors>> light(64, Colors{1.});
  std::vector<Score> scores(32), other(32), restricted(32);
  restricted[0].boundary = true;
  size_t bytes = (all.size() * 2 + 1 + st.keys().size()) * sizeof(size_t);
  for (size_t i = 0; i < all.size(); ++i)
    bytes += st.taps(i).size_bytes();
  check(st.logical_bytes() == bytes && st.storage() >= bytes);
  bool duplicate = false;
  double mixed = 0.;
  for (size_t p : all) {
    check(st.mixture(p, classes).mixed == 0.);
    classes[0] = A::Incomplete;
    light[0].reset();
    const auto m = st.mixture(p, classes);
    auto taps = st.taps(p);
    auto original = serial.occurrences(p);
    check(taps.size() == original.size() and
          footprint_denominator(original) == m.denominator);
    size_t count = 0;
    for (size_t i = 0; i < taps.size(); ++i) {
      check(st.keys()[taps[i].key] == original[i].key and
            taps[i].weight == original[i].weight);
      count += original[i].key == 0;
    }
    duplicate |= count > 1;
    auto pixel = st.filter(p, light);
    check(std::abs(pixel.unknown + pixel.preview_zero[0] - 1.) < 1.e-14);
    check(std::abs(m.mixed - 2. * pixel.unknown * (1. - pixel.unknown)) <
          1.e-14);
    mixed += m.mixed * pixel.omega;
    transpose_row(l, 0, p, taps, st.keys(), m, scores, false);
    transpose_row(l, 1, p, taps, st.keys(), m, other, false);
    transpose_row(l, 0, p, taps, st.keys(), m, restricted, true);
    classes[0] = A::Crossing;
    light[0] = Colors{1.};
  }
  check(duplicate and mixed > 0. and scores[0].mixing == restricted[0].mixing);
  double mass = 0., total = 0.;
  for (size_t i = 0; i < 32; ++i) {
    check(scores[i].influence == restricted[i].influence);
    if (i > 0) {
      check(restricted[i].mixing == 0.);
    }
    mass += scores[i].influence + other[i].influence;
    total += scores[i].mixing + other[i].mixing;
  }
  check(std::abs(mass - 4 * std::numbers::pi) < 1.e-13 and
        std::abs(total - mixed) < 1.e-13);
  fails([&] { st.filter(8, light); });
  fails([&] { st.mixture(0, {}); });
  check(st.mixture(0, classes).mixed == 0.);
  fails([&] {
    transpose_row(l, 0, 0, st.taps(0), st.keys(), {0., 0.}, scores, false);
  });
  fails([&] { Stencil bad(l, Ids{2, 1}); });
  check(uncached.average(0, 1, std::vector<double>(64, 1.), 1)[0] == 1.);
}
void kernels_test() {
  Partition l(4, 2, 1);
  Center c{};
  c.result = {A::Crossing, PhotonStop::Source, {1., 0., 0.}};
  c.launch = {0., 0., 1.};
  c.axes = {{{1., 0., 0.}, {0., 1., 0.}}};
  c.reason = DerivativeReason::Valid;
  const auto x = reconstruct(l, 0, c);
  check(x.sky == c.result.sky and x.excursion == 0.);
  auto s = donor_score(c, {c, c, c, Center{}});
  check(s.boundary and s.sigma == 0. and s.severity == 0.);
  check(sort_key(s, 3, Policy::AmSigma) < sort_key(s, 7, Policy::AmSigma));
  check(sort_key(s, 7, Policy::AmGeom) < sort_key(Score{}, 1, Policy::AmGeom));
  Reply<Terminal> r{0, {}, Status::Completed, c.result};
  check(replacement(r) == diffuse_skies(c.result.sky));
  r.value.assessment = A::ModelAbsent;
  check(replacement(r) == Colors{});
  r.value.assessment = A::NumericalMiss;
  check(not replacement(r));
  r.status = Status::Aborted;
  fails([&] { replacement(r); });
  c.reason = DerivativeReason::Missing;
  check(not reconstruct(l, 0, c).excursion);
  c.reason = DerivativeReason::Valid;
  c.result.assessment = A::Incomplete;
  fails([&] { reconstruct(l, 0, c); });
  fails([&] { donor_score(c, {c, c, c, c}); });
}
}  // namespace
}  // namespace ray_tracing::screen::diffuse
int main() {
  using namespace ray_tracing::screen::diffuse;
  check(not Kokkos::is_initialized());
  layout_test();
  receipts_test();
  packed_test();
  stencil_test();
  kernels_test();
  return Kokkos::is_initialized() or Kokkos::is_finalized();
}
