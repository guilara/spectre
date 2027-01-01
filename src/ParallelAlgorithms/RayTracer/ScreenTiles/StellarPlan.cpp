// Distributed under the MIT License.
// See LICENSE.txt for details.
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarPlan.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Radix.hpp"

namespace screen_tiles::stars {
namespace {
using stellar::Box;
void require(bool ok) {
  if (!ok)
    throw std::invalid_argument("Invalid stellar detector or address");
}
size_t product(size_t a, size_t b) {
  require(!b || a <= SIZE_MAX / b);
  return a * b;
}
size_t area(Box b) {
  require(b.left < b.right && b.top < b.bottom);
  return product(size_t(int64_t(b.right) - b.left),
                 size_t(int64_t(b.bottom) - b.top));
}
bool inside(Box b, double x, double y) {
  return x >= b.left && x < b.right && y >= b.top && y < b.bottom;
}
size_t span(int lo, int hi, size_t side) {
  return size_t(hi - 1) / side - size_t(lo) / side + 1;
}
}  // namespace
SamplePlan::SamplePlan(Detector d, size_t side)
    : detector_(d), layout_(d.width, d.height, side, 60., true) {
  require(side <= 32 && (d.full || (d.width == 3840 && d.height == 2160)));
}
Box SamplePlan::output() const {
  return detector_.full ? Box{0, 0, int(layout_.width()), int(layout_.height())}
                        : stellar::crop;
}
Box SamplePlan::context() const {
  const auto b = output();
  const int pad = detector_.full ? 2 : 8;
  return {b.left - pad, b.top - pad, b.right + pad, b.bottom + pad};
}
Box SamplePlan::donors() const {
  if (detector_.full)
    return context();
  const auto b = stellar::stamps;
  return {b.left - 2, b.top - 2, b.right + 2, b.bottom + 2};
}
Counts SamplePlan::counts() const {
  const auto b = output();
  const auto side = layout_.side();
  const auto centers = area(context()), sites = product(area(donors()), 8);
  size_t eligible_count = 0;
  if (detector_.full)
    eligible_count = layout_.plane()->eligible();
  else
    visit(donors(), [&](int, int, auto p) {
      for (size_t i = 0; i < 8; ++i)
        eligible_count += eligible(8 * p.value() + i);
    });
  return {area(b),
          centers,
          sites,
          eligible_count,
          eligible_count / 10,
          product(span(b.left, b.right, side), span(b.top, b.bottom, side)),
          product(centers, sizeof(diffuse::Center)),
          product(sites, sizeof(stellar::Reply)),
          product(eligible_count / 10, sizeof(Ordinary) + sizeof(stellar::Id)),
          product(eligible_count / 10, sizeof(std::pair<Priority, size_t>)),
          product(product(side + 4, side + 4), 8 * sizeof(Score))};
}
Box SamplePlan::tile(size_t ordinal) const {
  const auto b = output();
  const size_t side = layout_.side(), cols = span(b.left, b.right, side);
  require(ordinal / cols < span(b.top, b.bottom, side));
  const int x = int((size_t(b.left) / side + ordinal % cols) * side);
  const int y = int((size_t(b.top) / side + ordinal / cols) * side);
  return {std::max(b.left, x), std::max(b.top, y),
          std::min(b.right, x + int(side)), std::min(b.bottom, y + int(side))};
}
std::array<double, 2> SamplePlan::position(size_t q) const {
  const auto [x, y] = layout_.plane()->center(q / 8);
  require(inside(donors(), x, y));
  const auto v = layout_.plane()->sample(q);
  return {v[0] + .5, v[1] + .5};
}
ray_tracing::ScreenDirection SamplePlan::direction(double x, double y) const {
  const auto b = context();
  require(x >= b.left && x <= b.right && y >= b.top && y <= b.bottom);
  return ray_tracing::screen_direction(
      layout_.plane()->projection(), {layout_.width(), layout_.height()}, true,
      {x - .5, y - .5}, {0., 1., 0.}, {1., 0., 0.}, {0., 0., 1.});
}
bool SamplePlan::eligible(size_t q) const {
  const auto [x, y] = position(q);
  const auto b = output();
  const double dx =
      x - .5 -
      std::clamp(std::round(x - .5), double(b.left), double(b.right - 1));
  const double dy =
      y - .5 -
      std::clamp(std::round(y - .5), double(b.top), double(b.bottom - 1));
  return dx * dx + dy * dy <= 4.;
}
size_t SamplePlan::site_rank(size_t q) const {
  const auto b = donors();
  const auto [x, y] = layout_.plane()->center(q / 8);
  require(inside(b, x, y));
  const size_t cell =
      size_t(y - b.top) * size_t(b.right - b.left) + size_t(x - b.left);
  return 8 * cell + q % 8;
}
size_t SamplePlan::site_key(size_t rank) const {
  const auto b = donors();
  require(rank / 8 < area(b));
  const auto width = size_t(b.right - b.left);
  return 8 * layout_.plane()->cell(b.left + int(rank / 8 % width),
                                   b.top + int(rank / 8 / width)) +
         rank % 8;
}
Address SamplePlan::address(size_t q) const {
  position(q);
  const auto owner = layout_.sample_owner(q);
  const auto cells = layout_.owned(owner);
  const auto it = std::lower_bound(cells.begin(), cells.end(), q / 8);
  require(it != cells.end() && *it == q / 8);
  return {owner, size_t(it - cells.begin()), q % 8};
}
size_t SamplePlan::key(Address a) const {
  require(a.slot < 8);
  const size_t q = 8 * layout_.owned(a.owner).at(a.local) + a.slot;
  position(q);
  return q;
}
void SamplePlan::visit(
    Box box,
    const std::function<void(int, int, std::optional<size_t>)>& receive) const {
  area(box);
  const auto b = context();
  for (int y = box.top; y < box.bottom; ++y)
    for (int x = box.left; x < box.right; ++x) {
      std::optional<size_t> p;
      if (inside(b, x, y))
        p = layout_.plane()->cell(x, y);
      receive(x, y, p);
    }
}
void SamplePlan::owned(
    size_t owner, const std::function<void(Address, size_t)>& receive) const {
  const auto cells = layout_.owned(owner);
  const auto b = donors();
  for (size_t i = 0; i < cells.size(); ++i) {
    const auto [x, y] = layout_.plane()->center(cells[i]);
    if (inside(b, x, y))
      for (size_t slot = 0; slot < 8; ++slot)
        receive({owner, i, slot}, 8 * cells[i] + slot);
  }
}
void SamplePlan::neighbors(
    std::span<const std::array<int, 2>> requests,
    const std::function<void(int, int, std::optional<size_t>)>& receive) const {
  require(requests.size() <= 512);
  std::vector<std::array<int, 2>> keys(requests.begin(), requests.end());
  std::sort(keys.begin(), keys.end());
  keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
  for (auto [x, y] : keys) {
    std::optional<size_t> p;
    if (inside(context(), x, y))
      p = layout_.plane()->cell(x, y);
    receive(x, y, p);
  }
}
size_t SamplePlan::grant_owner(size_t p) const {
  const auto [x, y] = layout_.plane()->center(p);
  const auto b = context();
  require(inside(b, x, y));
  if (detector_.full)
    return layout_.owner(p);
  const auto side = layout_.side();
  return size_t(x) / side - size_t(b.left) / side +
         span(b.left, b.right, side) *
             (size_t(y) / side - size_t(b.top) / side);
}
}  // namespace screen_tiles::stars
