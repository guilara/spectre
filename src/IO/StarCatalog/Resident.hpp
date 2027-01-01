// Distributed under the MIT License.
// See LICENSE.txt for details.
#pragma once
#include "IO/StarCatalog/Response.hpp"

namespace star_catalog {
struct Component {
  PinnedDirectory base, index, fits;
  size_t count;
};
/// ICRS degrees. Population 0 is Original, 1 Exterior. Stream in native
/// KD order. Each reader owns its callback and capacity counter.
class Resident {
 public:
  static size_t required(size_t original, size_t exterior);
  static size_t inspect(const std::filesystem::path& descriptor,
                        const std::string& inventory);
  static Resident open(const std::filesystem::path& descriptor,
                       const std::string& inventory, size_t budget);
  Resident(const std::vector<Component>& components,
           const std::filesystem::path& response, size_t budget);
  const Lookup& population(size_t i) const { return populations_.at(i); }
  bool visit(Cone cone, size_t capacity,
             const std::function<bool(size_t, const Star&)>& emit) const;

 private:
  std::vector<Lookup> populations_;
  std::optional<Response> response_;
};
}  // namespace star_catalog
