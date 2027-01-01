// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <bit>
#include <boost/json/object.hpp>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <string>
#include <string_view>
#include <type_traits>

namespace star_catalog::detail {
std::string canonical(const boost::json::value& value);
std::string hash(std::string_view data);
std::string read_file(const std::filesystem::path& path);
boost::json::object metadata(const std::string& bytes);
std::shared_ptr<const char> resident_copy(const std::filesystem::path&, size_t);
std::shared_ptr<const char> mapping(const std::filesystem::path& path,
                                    size_t size);

template <class T>
T little(const std::string_view data, const size_t offset) {
  using Bits = std::conditional_t<
      sizeof(T) == 8, uint64_t,
      std::conditional_t<sizeof(T) == 4, uint32_t, uint16_t>>;
  Bits bits = 0;
  for (size_t i = 0; i < sizeof(T); ++i) {
    bits |= static_cast<Bits>(static_cast<unsigned char>(data.at(offset + i)))
            << (8 * i);
  }
  return std::bit_cast<T>(bits);
}
}  // namespace star_catalog::detail
