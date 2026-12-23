// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/Python/Screen.hpp"

#include <algorithm>
#include <cstdint>
#include <limits>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <utility>
#include <vector>

#include "ParallelAlgorithms/RayTracer/ScreenPolicy.hpp"

namespace ray_tracing {
namespace py = pybind11;
namespace {
using namespace screen;
template <typename T>
using Array = py::array_t<T, py::array::c_style>;
template <typename T>
void shape(const Array<T>& a, py::ssize_t n, py::ssize_t m) {
  if (a.ndim() != (m == 0 ? 1 : 2) or a.shape(0) != n or
      (m != 0 and a.shape(1) != m)) {
    throw py::value_error("Unexpected screen array shape");
  }
}
std::vector<Point> positions(const Array<double>& x) {
  if (x.ndim() != 2) {
    throw py::value_error("Expected pixel rows");
  }
  shape(x, x.shape(0), 2);
  std::vector<Point> p(static_cast<size_t>(x.shape(0)));
  for (size_t i = 0; i < p.size(); ++i) {
    p[i] = {x.at(i, 0), x.at(i, 1)};
  }
  return p;
}
Reconstruction make_screen(const std::string& scene, bool panorama,
                           size_t width, size_t height, double focal,
                           const Array<size_t>& ids, const Array<double>& sites,
                           const Array<size_t>& faces,
                           const Array<double>& nodes, size_t bins, bool dyadic,
                           int threads) {
  if (ids.ndim() != 1 or faces.ndim() != 2) {
    throw py::value_error("Expected site IDs and face rows");
  }
  const auto n = ids.size(), m = faces.shape(0);
  shape(sites, n, 3);
  shape(faces, m, 4);
  shape(nodes, n, 17);
  std::vector<Site> v(static_cast<size_t>(n));
  std::vector<Triangle> t(static_cast<size_t>(m));
  Nodes data{scene, panorama, {}};
  data.rows.reserve(v.size());
  for (size_t i = 0; i < static_cast<size_t>(n); ++i) {
    const double* a = nodes.data(i);
    if (not(a[0] == -1 or a[0] == 0 or a[0] == 1) or
        not(a[1] == 0 or a[1] == 1)) {
      throw py::value_error("Invalid visibility or validity");
    }
    Node node{
        static_cast<Visibility>(static_cast<int>(a[0])), a[1] != 0, {}, {}, {}};
    v[i].id = ids.at(i);
    for (size_t j = 0; j < 3; ++j) {
      v[i].q[j] = sites.at(i, j);
      node.direction[j] = a[2 + j];
      for (size_t k = 0; k < 2; ++k) {
        node.derivative[k][j] = a[5 + 2 * j + k];
        node.axes[k][j] = a[11 + 3 * k + j];
      }
    }
    data.rows.push_back(node);
  }
  for (size_t i = 0; i < t.size(); ++i) {
    t[i] = {{faces.at(i, 0), faces.at(i, 1), faces.at(i, 2)}, faces.at(i, 3)};
  }
  py::gil_scoped_release release;
  return Reconstruction(
      ScreenMesh({panorama, width, height, focal, scene, dyadic}, std::move(v),
                 t, bins),
      data, threads);
}
py::dict query(const Reconstruction& model, const Array<double>& pixels,
               const Array<uint64_t>& keys, bool derivatives, int threads,
               bool hermite) {
  const auto p = positions(pixels);
  const auto n = static_cast<py::ssize_t>(p.size());
  shape(keys, n, 0);
  std::vector<uint64_t> ids(keys.data(), keys.data() + n);
  Array<size_t> owner(n), child(n), count(n), chart(n);
  Array<double> local({n, py::ssize_t{2}});
  Array<double> directions({n, py::ssize_t{3}}),
      jets({derivatives ? n : 0, py::ssize_t{15}});
  Array<int> reasons(n);
  std::vector<Decision> decisions(p.size());
  Queue queue;
  auto* o = owner.mutable_data();
  auto* charts = chart.mutable_data();
  auto* coords = local.mutable_data();
  auto* c = child.mutable_data();
  auto* h = count.mutable_data();
  auto* d = directions.mutable_data();
  auto* j = jets.mutable_data();
  auto* r = reasons.mutable_data();
  {
    py::gil_scoped_release release;
    const auto locations = model.locate(p, threads);
#ifdef _OPENMP
#pragma omp parallel for num_threads(threads)
#endif
    for (size_t i = 0; i < static_cast<size_t>(n); ++i) {
      Differential diff;
      const auto y =
          model.predict(locations[i], derivatives ? &diff : nullptr, hermite);
      decisions[i] = y.decision;
      r[i] = static_cast<int>(y.decision);
      o[i] = locations[i].face;
      h[i] = locations[i].count;
      charts[i] = o[i] == absent ? absent : model.mesh().faces()[o[i]].chart;
      coords[2 * i] = locations[i].local[0];
      coords[2 * i + 1] = locations[i].local[1];
      c[i] = y.value.child;
      const double nan = std::numeric_limits<double>::quiet_NaN();
      for (size_t k = 0; k < 3; ++k) {
        d[3 * i + k] = y.value.valid ? y.value.direction[k] : nan;
      }
      if (derivatives) {
        auto* a = j + 15 * i;
        std::fill_n(a, 15, nan);
        if (diff.available) {
          for (size_t k = 0; k < 6; ++k) {
            a[k] = diff.angular[k % 2][k / 2];
            a[k + 6] = diff.pixel[k % 2][k / 2];
          }
          a[12] = diff.determinant;
          a[13] = diff.small;
          a[14] = diff.large;
        }
      }
    }
    queue = fallback(model.mesh().geometry().scene, ids, p, decisions);
  }
  Array<size_t> rows(static_cast<py::ssize_t>(queue.requests.size())),
      scatter(n);
  for (size_t i = p.size(); i > 0; --i) {
    const auto index = queue.scatter[i - 1];
    scatter.mutable_at(i - 1) = index;
    if (index != absent) {
      rows.mutable_at(index) = i - 1;
    }
  }
  py::dict out;
  out["owner"] = owner;
  out["child"] = child;
  out["count"] = count;
  out["local"] = local;
  out["chart"] = chart;
  out["direction"] = directions;
  out["decision"] = reasons;
  out["fallback_rows"] = rows;
  out["scatter"] = scatter;
  out["scene"] = queue.scene;
  if (derivatives) {
    out["jet"] = jets;
  }
  return out;
}
}  // namespace
void bind_screen(py::module_& m) {
  py::class_<screen::Reconstruction>(
      m, "BeamReconstruction",
      "Fixed screen copied from uintp IDs and (F,4) faces, float64 "
      "(N,3) sites and (N,17) nodes. Focal length is in image widths.")
      .def(py::init(&make_screen), py::arg("scene"), py::arg("panorama"),
           py::arg("width"), py::arg("height"), py::arg("focal"),
           py::arg("ids").noconvert(), py::arg("sites").noconvert(),
           py::arg("faces").noconvert(), py::arg("nodes").noconvert(),
           py::arg("bins") = 64, py::arg("dyadic") = false,
           py::arg("threads") = 1)
      .def("query", &query, py::arg("pixels").noconvert(),
           py::arg("keys").noconvert(), py::arg("derivatives") = false,
           py::arg("threads") = 1, py::arg("hermite") = false,
           "Query (N,2) float64 pixels with uint64 keys. Returns owned arrays "
           "including decision and direction (N,3). Optional jet (N,15) "
           "starts with angular and pixel derivatives. Approval is diffuse "
           "only.")
      .def(
          "diagnostics",
          [](const screen::Reconstruction& model) {
            Array<double> a({static_cast<py::ssize_t>(model.patches().size()),
                             py::ssize_t{12}});
            for (size_t i = 0; i < model.patches().size(); ++i) {
              const auto& p = model.patches()[i];
              const auto& d = model.diagnostics()[i];
              const std::array<double, 12> row{double(p.has_h),
                                               double(p.has_ct),
                                               double(p.mixed),
                                               double(p.dark),
                                               double(d.neighbor),
                                               p.travel,
                                               d.limit,
                                               d.eta,
                                               d.score,
                                               double(d.eligible),
                                               double(d.decision.native),
                                               double(d.decision.mask)};
              std::copy(row.begin(), row.end(), a.mutable_data(i));
            }
            return a;
          },
          "Return a copy with 12 columns per face ending in native and mask.");
}
}  // namespace ray_tracing
