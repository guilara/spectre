// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once

#include <string_view>

namespace stellar {
inline constexpr std::string_view manifest_pin =
    "5085757f1991a532947cf5e3e85f09ebc6b78a41757c032c44b16b149681e38b";
inline constexpr std::string_view payload_pin =
    "cc3551d6541dc9816ba12b10620a4c7fa1286ea862c85fe87f6584993d8f5dad";
// Only these authenticated manifests have the reviewed v2.1 row layout,
// block naming, recipe and inertial convention. Never mix the two products.
inline constexpr bool supported(std::string_view manifest,
                                std::string_view payload) {
  return (manifest == manifest_pin && payload == payload_pin) ||
         (manifest ==
              "2c52ae7c3395aecc3c413b0597220153f214aa786af95dc43e13b15443a4504"
              "e" &&
          payload ==
              "ef3118a2ba24bd893e8b2223328ed90ccf0345eb5d04fc08547da978db58693"
              "a");
}
}  // namespace stellar
