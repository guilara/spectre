// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include "DataStructures/BoostMultiArray.hpp"

#include <algorithm>
#include <array>
#include <boost/numeric/odeint.hpp>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string>
#include <unistd.h>
#include <vector>
#include "Utilities/CleanupRoutine.hpp"

#include "../../../../../support/BeamVariation/BlockError.hpp"
#include "../../../../../support/BeamVariation/KerrJet.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "ParallelAlgorithms/RayTracer/IntegrateRay.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"

namespace ray_tracing::RayTracer_detail {
namespace {
namespace blocks {
#include "../../../../../support/BeamVariation/BlockController.inc"
}  // namespace blocks

namespace paired {
#include "../../../../../support/BeamVariation/Pair.inc"
}  // namespace paired

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.BlockController",
                  "[Unit][ParallelAlgorithms]") {
  std::array<double, 12> pairs{1., 0., 2., 0., 3., 0., 4., 0., 5., 0., 6., 0.};
  CHECK(blocks::configure_blocks(nullptr, 12) == 0);
  CHECK(blocks::configure_blocks(pairs.data(), 11) == 0);
  REQUIRE(blocks::configure_blocks(pairs.data(), 12) == 1);
  blocks::set_beam_index(3);
  CHECK(blocks::index_in_batch == 3);
  blocks::records[3] = {1., 2., 4.};
  std::array<double, 3> saved{};
  CHECK(blocks::block_record(3, nullptr) == 3);
  CHECK(blocks::block_record(3, saved.data()) == 3);
  CHECK(saved == std::array<double, 3>{{1., 2., 4.}});
  pairs[0] = -1.;
  CHECK(blocks::configure_blocks(pairs.data(), 12) == 0);
  CHECK(blocks::block_record(3, nullptr) == 3);
  blocks::result = {};
  const blocks::DriverError checker{1., 0.};
  beam_error::State state{}, error{};
  error[7] = 8.;
  error[20] = 3.;
  blocks::oi::array_algebra algebra{};
  CHECK(checker.error(algebra, state, state, error, -.5) == 2.);
  CHECK(error[20] == .5);
  CHECK(blocks::result.reject.winners[7] == 1.);
  CHECK(blocks::result.reject.hist[7][50] == 1.);
  CHECK(blocks::result.longest == 1);
  auto step = blocks::controller<beam_error::State>(1., 0.);
  step.initialize(state, 0., -.25);
  step.do_step([](const auto&, auto& rate, double) { rate.fill(2.); });
  CHECK(step.current_state()[0] == approx(-.5));
  CHECK(blocks::result.accept.counts[0] == 1.);
  CHECK(blocks::result.streak == 0);
}

SPECTRE_TEST_CASE("Unit.ParallelAlgorithms.RayTracer.VariationRates",
                  "[Unit][ParallelAlgorithms]") {
  // Schwarzschild at r=8 with mass one has lapse 1/sqrt(1+2/r).
  // Vary only the transverse momentum. Its transverse velocity derivative
  // is the lapse, because the transverse inverse metric entry is one.
  const std::array<double, 14> data{8., 0., 0., 1., 0., 0., 0.,
                                    0., 0., 0., 0., 1., 0., 0.};
  std::array<double, 143> values{};
  paired::local_rates(0., 1.e-5, data.data(), values.data());
  CHECK(values[21] == approx(std::sqrt(.8)));
  CHECK(values[8] == approx(std::sqrt(.8)));
  CHECK(values[15] == approx(std::sqrt(.8)));
  paired::local_rates(.999, 1.e-5, data.data(), values.data());
  // Compare all 61 fields and derivatives to the independent GR solution.
  for (size_t i = 21; i < values.size(); i += 2) {
    CAPTURE(i);
    CHECK(std::abs(values[i] - values[i + 1]) < 2.e-14);
  }
  const paired::Kerr kerr{
      gr::Solutions::KerrSchild{1., {0., 0., .999}, {0., 0., 0.}}};
  paired::Pair state{}, rates{};
  std::copy(data.begin(), data.end(), state.begin());
  state[25] = 1.;
  paired::result = {};
  const paired::Variational system{kerr, {100., 1.e-5, 4}, true};
  system(state, rates, 0.);
  CHECK(paired::result.calls == 1.);
  for (size_t i = 0; i < 7; ++i) {
    const double scale = i < 3 ? 100. : 1.;
    CHECK(rates[i] == approx(values[i]));
    CHECK(rates[i + 7] * scale == approx(values[i + 7]));
    // Centered differences at h=1e-5 incur roundoff of order eps/h.
    CHECK(std::abs((rates[i + 7] - rates[i + 21]) * scale) < 1.e-10);
  }
  // Check the private record layout in an isolated local directory.
  const std::string path =
      "Unit.RayTracer.VariationRates." + std::to_string(getpid());
  REQUIRE(std::filesystem::create_directory(path));
  const CleanupRoutine cleanup{[&path]() {
    std::error_code error{};
    std::filesystem::remove(path + "/7", error);
    std::filesystem::remove(path, error);
  }};
  const auto* old_path = std::getenv("BEAM_PATH");
  const std::optional<std::string> previous =
      old_path == nullptr ? std::nullopt : std::optional<std::string>{old_path};
  int restored = -1;
  {
    const CleanupRoutine restore{[&]() {
      restored = previous.has_value()
                     ? setenv("BEAM_PATH", previous->c_str(), 1)
                     : unsetenv("BEAM_PATH");
    }};
    REQUIRE(setenv("BEAM_PATH", path.c_str(), 1) == 0);
    paired::set_beam_index(7);
    state[7] = .125;
    paired::dump(state, kerr, -.25, 100., BeamVars{});
  }
  REQUIRE(restored == 0);
  std::ifstream file(path + "/7", std::ios::binary);
  std::array<double, 78> record{};
  REQUIRE(file.read(reinterpret_cast<char*>(record.data()), sizeof(record)));
  CHECK(file.peek() == std::char_traits<char>::eof());
  CHECK(record[7] == 1.);
  CHECK(record[9] == -.25);
  CHECK(record[38] == 8.);
  CHECK(record[46] == 12.5);
  file.close();
  std::filesystem::remove(path + "/7");
  std::filesystem::remove(path);
}
}  // namespace
}  // namespace ray_tracing::RayTracer_detail
