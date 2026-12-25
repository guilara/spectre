// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/NumericData.hpp"
#include "ParallelAlgorithms/RayTracer/BackgroundSpacetimes/WrappedGr.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/KerrSchild.hpp"
#include "PointwiseFunctions/AnalyticSolutions/GeneralRelativity/Minkowski.hpp"
#include "Utilities/TMPL.hpp"

namespace ray_tracing {

/// Specialize analytic dispatch. Other providers use the virtual interface.
using analytic_background_spacetimes =
    tmpl::list<WrappedGr<gr::Solutions::KerrSchild>,
               WrappedGr<gr::Solutions::Minkowski<3>>>;

/// Registered concrete types for factory creation and host dispatch.
using all_background_spacetimes =
    tmpl::list<WrappedGr<gr::Solutions::KerrSchild>,
               WrappedGr<gr::Solutions::Minkowski<3>>, NumericData>;

}  // namespace ray_tracing
