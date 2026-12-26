// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/Python/Spherical.hpp"

#include <algorithm>
#include <limits>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include "ParallelAlgorithms/RayTracer/SphericalFilter.hpp"

namespace ray_tracing {
namespace py = pybind11;
namespace {
using namespace screen;
using Matrix = py::array_t<double, py::array::c_style>;
Matrix reconstruct(const SphericalFilter& grid, const Matrix& data) {
  const auto n = static_cast<py::ssize_t>(grid.positions().size());
  if (data.ndim() != 2 or data.shape(0) != n / 8 or data.shape(1) != 19)
    throw py::value_error("Invalid donor matrix");
  Matrix result({n, py::ssize_t{7}});
  for (py::ssize_t k = 0; k < n; ++k) {
    const auto* row = data.data(k / 8, 0);
    auto* out = result.mutable_data(k, 0);
    const auto direction =
        grid.direction(grid.positions()[static_cast<size_t>(k)]);
    std::copy(direction.begin(), direction.end(), out);
    if (row[18] == 0.) {
      std::fill_n(out + 3, 4, std::numeric_limits<double>::quiet_NaN());
      continue;
    }
    const auto vector = [row](size_t j) {
      return Vector{row[j], row[j + 1], row[j + 2]};
    };
    const auto pred =
        predict_spherical(vector(0), direction, {vector(3), vector(6)},
                          vector(9), {vector(12), vector(15)});
    std::copy(pred.sky.begin(), pred.sky.end(), out + 3);
    out[6] = pred.excursion;
  }
  return result;
}
}  // namespace
void bind_spherical(py::module_& m) {
  py::class_<SphericalFilter>(m, "_SphericalFilter")
      .def(py::init<size_t, size_t>())
      .def("area", &SphericalFilter::area)
      .def("direction", &SphericalFilter::direction)
      .def("predict", &reconstruct)
      .def("positions",
           [](const SphericalFilter& g) {
             Matrix a({static_cast<py::ssize_t>(g.positions().size()),
                       py::ssize_t{2}});
             auto* p = a.mutable_data();
             for (const auto& x : g.positions())
               p = std::copy(x.begin(), x.end(), p);
             return a;
           })
      .def("occurrences",
           [](const SphericalFilter& g, size_t p) {
             std::vector<std::pair<size_t, double>> r;
             for (auto x : g.occurrences(p))
               r.emplace_back(x.key, x.weight);
             return r;
           })
      .def("average", [](const SphericalFilter& g, size_t first, size_t count,
                         const Matrix& a) {
        if (a.ndim() != 2 or
            a.shape(0) != static_cast<py::ssize_t>(g.positions().size()))
          throw py::value_error("Invalid node matrix");
        const auto values =
            g.average(first, count, {a.data(), static_cast<size_t>(a.size())},
                      static_cast<size_t>(a.shape(1)));
        Matrix result({static_cast<py::ssize_t>(count), a.shape(1)});
        std::copy(values.begin(), values.end(), result.mutable_data());
        return result;
      });
}
}  // namespace ray_tracing
