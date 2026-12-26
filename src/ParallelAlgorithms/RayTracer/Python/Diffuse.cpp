// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/Python/Diffuse.hpp"

#include <algorithm>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include "ParallelAlgorithms/RayTracer/DiffuseFilter.hpp"
#include "ParallelAlgorithms/RayTracer/Python/Spherical.hpp"
#include "ParallelAlgorithms/RayTracer/SourceFilter.hpp"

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
  bind_spherical(m);
  using namespace screen;
  m.def("_source_nodes", [](const C8& grid, size_t x, size_t y) {
    const double omega = grid.solid_angle(x, y);
    if (grid.panorama)
      throw py::value_error("Expected perspective grid");
    py::list nodes;
    for (size_t j = y - std::min(y, size_t{2});
         j < std::min(grid.height, y + 3); ++j) {
      for (size_t i = x - std::min(x, size_t{2});
           i < std::min(grid.width, x + 3); ++i) {
        const auto parent = j * grid.width + i;
        for (size_t k = 8 * parent; k < 8 * parent + 8; ++k) {
          const auto p = grid.position(k);
          const double w = gaussian_weight(p[0] - (x + .5), p[1] - (y + .5));
          if (w > 0.)
            nodes.append(
                py::make_tuple(parent, k, p[0] - (i + .5), p[1] - (j + .5), w));
        }
      }
    }
    return py::make_tuple(omega, nodes);
  });
  using Input =
      std::tuple<double, int, int, bool, Point, Vector, std::optional<Basis>>;
  m.def("_filter_sources", [](double omega, const std::vector<Input>& input,
                              bool preview_zero) {
    std::vector<SourceNode> nodes;
    for (const auto& [weight, evidence, stop, flagged, delta, n, d] : input) {
      nodes.push_back({weight, static_cast<SourceEvidence>(evidence),
                       static_cast<PhotonStop>(stop), flagged, delta, n, d});
    }
    const auto pixel = filter_sources(omega, nodes, preview_zero);
    py::list masks;
    for (const auto& a : pixel.nodes) {
      masks.append(py::make_tuple(a.fraction, static_cast<int>(a.evidence),
                                  a.usable, a.uncertain, a.missing));
    }
    return py::dict(
        py::arg("known") = pixel.known, py::arg("upper") = pixel.upper,
        py::arg("flux") = pixel.flux, py::arg("assessment") = pixel.assessment,
        py::arg("partition") = pixel.partition, py::arg("masks") = masks);
  });
  py::class_<C8>(m, "C8",
                 "Positional width, height, panorama and focal length in image "
                 "widths. Eight samples per pixel.")
      .def(py::init<size_t, size_t, bool, double>())
      .def(
          "positions",
          [](const C8& grid, uint64_t start, size_t count, int threads) {
            const auto p = grid.positions(start, count, threads);
            Buffer<double> a({static_cast<py::ssize_t>(count), py::ssize_t{2}});
            for (size_t i = 0; i < count; ++i) {
              std::copy_n(p[i].data(), 2, a.mutable_data() + 2 * i);
            }
            return a;
          },
          "Positional start key, count and threads. Returns owned (count,2) "
          "pixel coordinates.");
  py::class_<DirectionId>(m, "DirectionId",
                          "Positional grid, scene, primary key, polar key and "
                          "synthetic flag. The grid is copied.")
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
          py::arg("keys").noconvert(), py::arg("threads") = 1,
          "Map uint64 keys to (parent, pixel offset, rolled) arrays in input "
          "order. Offsets have shape (N,2).")
      .def("gather", &filter, py::arg("tile"), py::arg("blocks"),
           py::arg("threads") = 1, py::arg("audit") = false,
           "Gather tile (x,y,width,height) from shaded blocks. Owned intensity "
           "and flux arrays have eight linear channels per pixel.");
  py::class_<LightBlock>(
      m, "LightBlock", "Shaded source rows returned by DirectionBlock.shade.");
  py::class_<DirectionBlock>(
      m, "DirectionBlock",
      "Copied full rows starting at row. Supply uintp owners, int32 decisions, "
      "uint8 origins and float64 (N,3) directions.")
      .def(py::init(&block), py::arg("identity"), py::arg("row"),
           py::arg("owner").noconvert(), py::arg("decision").noconvert(),
           py::arg("origin").noconvert(), py::arg("direction").noconvert())
      .def(
          "pack", [](const DirectionBlock& b) { return py::bytes(b.pack()); },
          "Serialize this block to owned bytes.")
      .def_static("unpack", &DirectionBlock::unpack,
                  "Positional identity, first row and packed bytes. Reject "
                  "incompatible blocks.")
      .def(
          "shade",
          [](const DirectionBlock& b, int threads) {
            return shade(b, diffuse_skies, threads);
          },
          py::call_guard<py::gil_scoped_release>(),
          "Pass the thread count positionally. Return a new LightBlock.");
  m.def(
      "diffuse_skies",
      [](const Buffer<double>& n) {
        if (n.ndim() != 2 or n.shape(1) != 3) {
          throw py::value_error("Expected direction rows");
        }
        Buffer<double> a({n.shape(0), py::ssize_t{8}});
        for (py::ssize_t i = 0; i < n.shape(0); ++i) {
          auto c = diffuse_skies({n.at(i, 0), n.at(i, 1), n.at(i, 2)});
          std::copy_n(c.data(), 8, a.mutable_data() + 8 * i);
        }
        return a;
      },
      "Map positional (N,3) sky directions to (N,8) linear white, RGB, checker "
      "and bands.");
  m.def(
      "display_diffuse",
      [](const Buffer<double>& x, double exposure) {
        Buffer<uint8_t> a(x.request().shape);
        for (py::ssize_t i = 0; i < x.size(); ++i) {
          a.mutable_data()[i] = display_channel(x.data()[i], exposure);
        }
        return a;
      },
      py::arg("values"), py::arg("exposure") = 1.,
      "Apply exposure, clipping and square root to linear values. Return uint8 "
      "with the same shape.");
}
}  // namespace ray_tracing
