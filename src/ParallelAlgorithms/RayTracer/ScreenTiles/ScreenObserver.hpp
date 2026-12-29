// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <memory>
#include <mutex>
#include "IO/Observer/Actions/GetLockPointer.hpp"
#include "IO/Observer/Tags.hpp"
#include "Parallel/Local.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenMessages.hpp"

namespace screen_tiles::writer {
/// Bind after InitializeWriter and before creating the local service.
/// Guard may instrument the same critical section in integration tests.
template <class Guard = std::lock_guard<Parallel::NodeLock>, class Proxy>
void bind_observer(const Proxy& proxy) {
  detail::install([proxy]() {
    using Lookup =
        observers::Actions::GetLockPointer<observers::Tags::H5FileLock>;
    auto local_proxy = proxy;
    auto* branch = Parallel::local_branch(local_proxy);
    return std::make_shared<Guard>(
        *branch->template local_synchronous_action<Lookup>());
  });
}
}  // namespace screen_tiles::writer
