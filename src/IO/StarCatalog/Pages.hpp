// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <filesystem>
#include <string>
#include <vector>

#include "IO/StarCatalog/ReadObservations.hpp"

namespace star_catalog {
/// Open only an externally pinned v3 offline-local-rank root (rank.json).
/// Python attests the TAP wire decoding. We hash the original responses
/// and independently verify their pinned canonical pages, controls and
/// every leaf reference before returning owned rows in source ID order.
/// No independent regional counts, archive snapshot or flux guarantee.
/// The cache must remain immutable while reading.
std::vector<Observation> read_local_pages(const std::filesystem::path& cache,
                                          const std::string& root_sha256);
}  // namespace star_catalog
