// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/Python/Diffuse.hpp"

#include <algorithm>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"

namespace ray_tracing {
namespace py = pybind11;
namespace {
using namespace screen;
template <class T>
using Buffer = py::array_t<T, py::array::c_style>;
DirectionBlock block(const DirectionId& id, size_t first,
                     const Buffer<size_t>& owner, const Buffer<int>& decision,
                     const Buffer<uint8_t>& origin, const Buffer<double>& n) {
  const auto count = owner.size();
  if (owner.ndim() != 1 or decision.ndim() != 1 or origin.ndim() != 1 or
      n.ndim() != 2 or decision.size() != count or origin.size() != count or
      n.shape(0) != count or n.shape(1) != 3) {
    throw py::value_error("Invalid direction arrays");
  }
  DirectionBlock result{id, first, {}};
  result.rows.reserve(static_cast<size_t>(count));
  for (py::ssize_t i = 0; i < count; ++i) {
    result.rows.push_back({{n.at(i, 0), n.at(i, 1), n.at(i, 2)},
                           owner.at(i),
                           static_cast<Decision>(decision.at(i)),
                           static_cast<Origin>(origin.at(i))});
  }
  result.validate();
  return result;
}
py::dict filter(const DirectionId& id, const std::array<size_t, 4>& tile,
                const std::vector<const LightBlock*>& blocks, int threads,
                bool audit) {
  std::vector<FilteredPixel> pixels;
  {
    py::gil_scoped_release release;
    pixels = gather(id, {tile[0], tile[1], tile[2], tile[3]}, blocks, threads,
                    audit);
  }
  const py::ssize_t n = static_cast<py::ssize_t>(pixels.size());
  Buffer<double> values({n, py::ssize_t{8}}), flux({n, py::ssize_t{8}}),
      fractions({n, py::ssize_t{5}}), weight(n), omega(n);
  Buffer<uint64_t> counts(n), hashes(n);
  for (size_t i = 0; i < pixels.size(); ++i) {
    const auto& p = pixels[i];
    std::copy_n(p.intensity.data(), 8, values.mutable_data() + 8 * i);
    std::copy_n(p.flux.data(), 8, flux.mutable_data() + 8 * i);
    std::copy_n(p.fractions.data(), 5, fractions.mutable_data() + 5 * i);
    weight.mutable_at(i) = p.weight;
    omega.mutable_at(i) = p.omega;
    counts.mutable_at(i) = p.members;
    hashes.mutable_at(i) = p.membership;
  }
  py::dict out;
  out["intensity"] = values;
  out["flux"] = flux;
  out["fractions"] = fractions;
  out["Z"] = weight;
  out["omega"] = omega;
  out["members"] = counts;
  out["membership"] = hashes;
  return out;
}
}  // namespace
void bind_diffuse(py::module_& m) {
  using namespace screen;
  py::class_<C8>(m, "C8")
      .def(py::init<size_t, size_t, bool, double>())
      .def("positions", [](const C8& grid, uint64_t start, size_t count,
                           int threads) {
        const auto p = grid.positions(start, count, threads);
        Buffer<double> a({static_cast<py::ssize_t>(count), py::ssize_t{2}});
        for (size_t i = 0; i < count; ++i) {
          std::copy_n(p[i].data(), 2, a.mutable_data() + 2 * i);
        }
        return a;
      });
  py::class_<DirectionId>(m, "DirectionId")
      .def(py::init<C8, std::string, std::string, std::string, bool>())
      .def(
          "encode",
          [](const DirectionId& id, const Buffer<uint64_t>& keys, int threads) {
            if (keys.ndim() != 1) {
              throw py::value_error("Expected a vector of keys");
            }
            id.signature();
            LaunchEncoder enc{id.grid, id.primary, id.polar};
            const auto rows =
                enc.encode({keys.data(), keys.data() + keys.size()}, threads);
            Buffer<size_t> parents(keys.size());
            Buffer<uint8_t> roll(keys.size());
            Buffer<double> offsets({keys.size(), py::ssize_t{2}});
            for (size_t i = 0; i < rows.size(); ++i) {
              parents.mutable_at(i) = rows[i].parent;
              roll.mutable_at(i) = rows[i].rolled;
              std::copy_n(rows[i].offset.data(), 2,
                          offsets.mutable_data() + 2 * i);
            }
            return py::make_tuple(parents, offsets, roll);
          },
          py::arg("keys").noconvert(), py::arg("threads") = 1)
      .def("gather", &filter, py::arg("tile"), py::arg("blocks"),
           py::arg("threads") = 1, py::arg("audit") = false);
  py::class_<LightBlock>(m, "LightBlock");
  py::class_<DirectionBlock>(m, "DirectionBlock")
      .def(py::init(&block), py::arg("identity"), py::arg("row"),
           py::arg("owner").noconvert(), py::arg("decision").noconvert(),
           py::arg("origin").noconvert(), py::arg("direction").noconvert())
      .def("pack", [](const DirectionBlock& b) { return py::bytes(b.pack()); })
      .def_static("unpack", &DirectionBlock::unpack)
      .def(
          "shade",
          [](const DirectionBlock& b, int threads) {
            return shade(b, diffuse_skies, threads);
          },
          py::call_guard<py::gil_scoped_release>());
  m.def("diffuse_skies", [](const Buffer<double>& n) {
    if (n.ndim() != 2 or n.shape(1) != 3) {
      throw py::value_error("Expected direction rows");
    }
    Buffer<double> a({n.shape(0), py::ssize_t{8}});
    for (py::ssize_t i = 0; i < n.shape(0); ++i) {
      auto c = diffuse_skies({n.at(i, 0), n.at(i, 1), n.at(i, 2)});
      std::copy_n(c.data(), 8, a.mutable_data() + 8 * i);
    }
    return a;
  });
  m.def(
      "display_diffuse",
      [](const Buffer<double>& x, double exposure) {
        Buffer<uint8_t> a(x.request().shape);
        for (py::ssize_t i = 0; i < x.size(); ++i) {
          a.mutable_data()[i] = display_channel(x.data()[i], exposure);
        }
        return a;
      },
      py::arg("values"), py::arg("exposure") = 1.);
}
}  // namespace ray_tracing
