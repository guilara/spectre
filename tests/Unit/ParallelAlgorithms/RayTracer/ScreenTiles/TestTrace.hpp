// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstdlib>

namespace screen_tiles {
/// Private driver traces, independent of production input options.
inline bool test_trace() {
  static const bool enabled =
      std::getenv("SPECTRE_TEST_SCREEN_TRACE") != nullptr;
  return enabled;
}
}  // namespace screen_tiles
