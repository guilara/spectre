// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <cstddef>

#include "Options/String.hpp"

namespace screen_tiles::OptionTags {
struct ScreenTiles {
  static constexpr Options::String help{
      "Width and Height set sampling. Mode selects synthetic corrections "
      "or analytic probes. Seed affects placement only. Chunk limits "
      "message records. The probe file sets solve batches. Verify and Fault "
      "control diagnostics. See the annotated ScreenTiles.yaml example."};
};
struct Width {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Panorama width in pixels, even and at least 4."};
};
struct Height {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Panorama height in pixels, at least 2."};
};
struct Side {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Tile side 1 to 64. Study modes also support 128."};
};
struct Frame {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Positive frame identifier. For modes 3 through 6 use the request file "
      "token."};
};
struct Generation {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Positive first generation number for message validation."};
};
struct Frames {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Number of successive generations (1 to 16)."};
};
struct Seed {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Seed for placement shuffling only. Sampling is unchanged."};
};
struct Shuffle {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "PE placement. 0 cyclic, 1 shuffled. Study modes add 2 blocks and 3 "
      "weighted."};
};
struct Chunk {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Records per message (1 to 512). The probe file sets the solve batch."};
};
struct Reverse {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Use 1 to reverse issue order or 0 for forward order."};
};
struct Capacity {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Aggregate renderer admission budget in bytes."};
};
struct Mode {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Synthetic corrections (0 none, 1 every 97th key starting at zero, 2 "
      "all), 3 sparse, 4 analytic, 5 replay or 6 timed analytic."};
};
struct Verify {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Write tile comparisons (1 up to 196608 pixels, 0 off)."};
};
struct Fault {
  using type = size_t;
  using group = ScreenTiles;
  static constexpr Options::String help{
      "Test injection. Use 0 normally, 1 for failure or 2 for a short reply."};
};
}  // namespace screen_tiles::OptionTags
