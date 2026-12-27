// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

namespace ray_tracing {
/// Optional thread-local one-solve allowance for synchronous event clients.
/// A second member (including a center restart) fails before integration.
struct EventDispatch {
  explicit EventDispatch(bool tangent);
  ~EventDispatch();
  EventDispatch(const EventDispatch&) = delete;
  EventDispatch& operator=(const EventDispatch&) = delete;

  const bool coupled;
  double start = 0., end = 0.;
};
}  // namespace ray_tracing
