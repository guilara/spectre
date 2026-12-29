// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Pages.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>

namespace {
template <typename T>
void emit(const T value) {
  auto bytes = std::bit_cast<std::array<unsigned char, sizeof(T)>>(value);
  if constexpr (std::endian::native == std::endian::big) {
    std::reverse(bytes.begin(), bytes.end());
  }
  for (const auto byte : bytes) {
    std::printf("%02x", static_cast<unsigned>(byte));
  }
}
}  // namespace
int main(int argc, char** argv) {
  if (argc != 3 && argc != 4) {
    return 2;
  }
  try {
    auto rows =
        argc == 3
            ? star_catalog::read_local_pages(argv[1], argv[2])
            : star_catalog::read_observations(argv[1], argv[2], argv[3]).rows;
    if (argc == 4) {
      std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
        return a.source_id < b.source_id;
      });
    }
    for (const auto& row : rows) {
      emit(row.source_id);
      emit(row.position.ra);
      emit(row.position.dec);
      emit(row.magnitude);
      for (const auto rate : row.flux) {
        emit(rate);
      }
      emit(row.g_origin);
      emit(row.colour_origin);
      emit(row.nulls);
    }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
  return 0;
}
