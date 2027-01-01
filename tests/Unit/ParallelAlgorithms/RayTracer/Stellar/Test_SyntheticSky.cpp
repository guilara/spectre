// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <bit>
#include <cmath>
#include <limits>
#include <stdexcept>
#include "SyntheticSky.hpp"
namespace {
using namespace stellar;
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("Unexpected synthetic result");
}
template <class F>
void rejects(F f) {
  try {
    f();
  } catch (const std::runtime_error&) {
    return;
  }
  check(false);
}
}  // namespace
int main() {
  std::array<unsigned char, 48> row{};
  auto put = [&]<class T>(int off, T value) {
    auto bits =
        std::bit_cast<std::conditional_t<sizeof(T) == 8, uint64_t, uint32_t>>(
            value);
    for (size_t i = 0; i < sizeof(T); ++i)
      row[off + i] = (bits >> (8 * i)) & 255;
  };
  put(0, Id{1} << 63);
  row[26] = 128;
  row[27] = 12;
  put(32, 3.f);
  put(36, 1.f);
  put(40, 2.f);
  put(44, 4.f);
  const auto value = decode_synthetic(row, 0);
  check(value.id == (Id{1} << 63) && value.xyz == Vector{1, 2, 4});
  for (double b : {-90., -33., 0., 90.}) {
    put(16, b);
    put(8, 180.);
    auto p = decode_synthetic(row, 0);
    put(8, -180.);
    auto q = decode_synthetic(row, 0);
    for (int k = 0; k < 3; ++k)
      check(std::abs(p.direction[k] - q.direction[k]) < 1.e-14);
  }
  put(8, -80.);
  put(16, -33.);
  auto anchor = decode_synthetic(row, 0);
  const double a = 81.28 * std::acos(-1.) / 180,
               b = -69.78 * std::acos(-1.) / 180;
  check(std::abs(anchor.direction[0] - (.03394881259706229 * cos(a) * cos(b) -
                                        .3535440081353463 * sin(a) * cos(b) +
                                        .9348016433633628 * sin(b))) < 1.e-14);
  rejects([&] { decode_synthetic(row, 1); });
  put(0, (Id{1} << 63) + 20000000);
  row[24] = 6;
  check(decode_synthetic(row, 2400000).id == (Id{1} << 63) + 20000000);
  for (size_t k : {24, 25, 26, 31, 35, 39, 43, 47}) {
    auto bad = row;
    bad[k] = 255;
    rejects([&] { decode_synthetic(bad, 2400000); });
  }
  put(16, std::numeric_limits<double>::quiet_NaN());
  rejects([&] { decode_synthetic(row, 2400000); });
  Settings s{3840,
             2160,
             1920 * std::sqrt(3.),
             {3734, 2054, 3766, 2086},
             {3730, 2050, 3770, 2090}};
  for (auto name : {"manifest.json", "/AllSky.yaml", "/../manifest.json"})
    rejects([&] { render_synthetic(name, s, {}, {}, 100); });
  rejects([&] { render_synthetic("/manifest.json", s, {}, {}, 100001); });
}
