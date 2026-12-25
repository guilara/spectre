// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <atomic>
#include <cmath>
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"

namespace ray_tracing::test {
class FailureBackground : public WrappedGr<gr::Solutions::Minkowski<3>> {
 public:
  enum class Fault {
    None,
    Integration,
    Missing,
    Side,
    EarlySide,
    StageSide,
    Offset,
    Constraint,
    Rates,
    Allocation,
    Invariant,
    Event,
    All
  };
  // Only change the selected fault between synchronous submissions.
  std::shared_ptr<Fault> fault = std::make_shared<Fault>(Fault::None);
  std::shared_ptr<std::atomic<size_t>> starts =
      std::make_shared<std::atomic<size_t>>(0);
  std::shared_ptr<std::atomic<size_t>> hits =
      std::make_shared<std::atomic<size_t>>(0);

  std::unique_ptr<BackgroundSpacetime> get_clone() const override {
    return std::make_unique<FailureBackground>(*this);
  }

  std::optional<tuples::tagged_tuple_from_typelist<tags>> variables(
      const tnsr::I<double, 3, Frame>& x, const double time,
      const std::optional<gsl::not_null<std::vector<size_t>*>> order)
      const override {
    if (order and time == 0.) {
      // The first stage evaluates the center and each perturbed momentum
      // once at the origin. Sharing any live lists would repeat this tag.
      if (not(*order)->empty()) {
        throw std::logic_error("reused launch hint");
      }
      (*order)->push_back(42);
      ++*starts;
    }
    const bool axis = x.get(1) == 0. and x.get(2) == 0.;
    const bool crossing = std::abs(time + 20.) < 1.e-9 and axis;
    if (time < 0. and
        (*fault == Fault::All or (axis and *fault == Fault::Integration))) {
      throw std::runtime_error("integration");
    }
    if (time < 0. and axis and *fault == Fault::Missing) {
      return std::nullopt;
    }
    if (time < 0. and *fault == Fault::Allocation) {
      throw std::bad_alloc{};
    }
    if (time < 0. and *fault == Fault::Invariant) {
      throw std::overflow_error("derived runtime failure");
    }
    if (not axis and time < 0. and
        (*fault == Fault::EarlySide or
         (*fault == Fault::StageSide and time < -.04))) {
      ++*hits;
      throw std::runtime_error("injected stencil stage");
    }
    if ((*fault == Fault::Side and x.get(0) > 1. and not axis) or
        (*fault == Fault::Offset and x.get(0) > 1. and x.get(1) > 0. and
         x.get(1) < .001 * x.get(0)) or
        (*fault == Fault::Constraint and crossing and not order) or
        (*fault == Fault::Rates and crossing and order and (*order)->empty()) or
        (*fault == Fault::Event and crossing and order and
         not(*order)->empty())) {
      ++*hits;
      throw std::runtime_error("selected evaluation");
    }
    return WrappedGr::variables(x, time, order);
  }
};
using Fault = FailureBackground::Fault;
}  // namespace ray_tracing::test
