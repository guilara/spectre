// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/Python/Events.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <pybind11/stl.h>
#include <stdexcept>
#include <string>
#include <vector>

#include "ParallelAlgorithms/RayTracer/EventTrace.hpp"
#include "ParallelAlgorithms/RayTracer/TraceSession.hpp"

namespace ray_tracing {
namespace py = pybind11;
namespace {
py::dict member_data(const EventMember& member) {
  const auto& r = member.result;
  py::dict d{};
  d["Attempts"] = member.attempts;
  d["Probes"] = member.probes;
  d["Stop"] = static_cast<int>(r.stop);
  d["Visibility"] = static_cast<int>(r.visibility);
  d["Evidence"] = static_cast<int>(r.evidence);
  d["Assessment"] = static_cast<int>(assess_source(r));
  d["Outward"] = r.outward;
  d["Grazing"] = r.grazing;
  d["Ambiguous"] = r.ambiguous;
  d["AtSource"] = r.at_source;
  d["AtEnergy"] = r.at_energy;
  d["AtEscape"] = r.at_escape;
  d["AtSupportEnd"] = r.at_support_end;
  d["AtTimeLimit"] = r.at_time_limit;
  d["Boundary"] = member.boundary;
  d["Trials"] = r.trials;
  d["Accepted"] = r.accepted;
  d["Rejected"] = r.rejected;
  d["Queries"] = r.queries;
  d["RootWork"] = r.root_work;
  if (member.attempts) {
    d["Energy"] = member.energy;
    d["Launch"] = member.launch;
    d["Elapsed"] = r.elapsed;
    d["Uncertainty"] = r.time_uncertainty;
    d["Searched"] = r.searched;
  }
  d["DiagnosticEpoch"] = r.diagnostic_epoch;
  d["Sky"] = member.sky;
  if (r.safe) {
    d["Safe"] = r.safe->state;
    d["SafeEpoch"] = r.safe->epoch;
  }
  if (r.event) {
    d["Event"] = r.event->state;
    d["EventEpoch"] = r.event->epoch;
  }
  return d;
}
}  // namespace

void bind_events(py::module_& m) {
  py::enum_<EventMethod>(m, "EventMethod")
      .value("Ray", EventMethod::Ray)
      .value("Tangent", EventMethod::Tangent)
      .value("Fan", EventMethod::Fan);
  py::class_<EventPolicy>(m, "EventPolicy")
      .def(py::init<>())
      .def_readwrite("method", &EventPolicy::method)
      .def_readwrite("restart_center", &EventPolicy::restart_center)
      .def_readwrite("emission", &EventPolicy::emission)
      .def_readwrite("limit_energy", &EventPolicy::limit_energy)
      .def_readwrite("spacing", &EventPolicy::spacing)
      .def_readwrite("max_trials", &EventPolicy::max_trials)
      .def_readwrite("max_queries", &EventPolicy::max_queries)
      .def_readwrite("max_root_work", &EventPolicy::max_root_work);
  m.def("event_metadata",
        [](const TraceSession& session, const EventPolicy& policy) {
          auto meta = session.event_metadata(policy);
          auto d = py::cast(meta.numbers).cast<py::dict>();
          for (const auto& [k, v] : meta.text)
            d[py::str(k)] = v;
          return py::make_tuple(d, beam_cache_key(meta));
        });
  m.def("_event_rows", [](TraceSession& session, const EventPolicy& policy,
                          const std::string& key, size_t batch,
                          const std::vector<std::array<double, 4>>& identities,
                          size_t rank, size_t ranks) {
    EventRequest req{policy, key, batch};
    for (const auto& x : identities) {
      for (size_t i : {0u, 1u})
        if (!(x[i] >= 0. && x[i] < 9007199254740992. &&
              x[i] == std::floor(x[i])))
          throw std::invalid_argument("Invalid event sample index");
      req.samples.emplace_back(static_cast<size_t>(x[0]),
                               std::array{x[2], x[3]},
                               static_cast<size_t>(x[1]));
    }
    auto result = [&]() {
      const py::gil_scoped_release unlock{};
      return session.trace_events(req, rank, ranks);
    }();
    py::list rows{};
    for (const auto& row : result.rows) {
      py::dict d{};
      d["Reason"] = static_cast<int>(row.reason);
      d["Direction"] = row.screen.direction;
      d["Axes"] = row.screen.tangents;
      d["PixelJacobian"] = row.screen.pixel_jacobian;
      d["Jacobian"] = row.jacobian;
      d["SphereColumns"] = row.sphere_columns;
      d["TimeColumns"] = row.time_columns;
      py::list members{};
      for (const auto& r : row.members)
        members.append(member_data(r));
      rows.append(py::make_tuple(d, members));
    }
    return py::make_tuple(result.first, rows);
  });
}
}  // namespace ray_tracing
