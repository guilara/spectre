// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageOutput.hpp"

#include <bit>
#include <chrono>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/OwnerMask.hpp"

namespace screen_tiles {
namespace {
void require(bool valid) {
  if (!valid) {
    throw std::logic_error("Invalid HDF5 screen transition or mask");
  }
}
}  // namespace
std::string observation_path(const std::string& root, const image::Image& a) {
  auto encode = [](const std::string& id) {
    std::string result;
    constexpr char digits[] = "0123456789abcdef";
    for (unsigned char ch : id) {
      result += digits[ch >> 4];
      result += digits[ch & 15];
    }
    return result;
  };
  return (std::filesystem::path(root) / ("run-" + encode(a.run)) /
          ("camera-" + encode(a.camera)) / ("sequence-" + encode(a.sequence)) /
          ("frame-" + std::to_string(a.frame)) /
          ("exposure-" + encode(a.exposure)) / ("pass-" + encode(a.pass)))
      .string();
}
image::Plan image_plan(const Config& c, std::vector<uint8_t> choices) {
  const auto& f = *c.snapshot.frame;
  const auto& settings = c.snapshot.image.value();
  image::Plan p{};
  auto& a = p.image;
  a.width = c.width;
  a.height = c.height;
  a.run = settings.run;
  a.camera = settings.camera;
  a.sequence = settings.sequence;
  a.frame = settings.frame;
  a.epoch = f.event.epoch;
  a.proper_time = settings.proper_time;
  a.clock_origin = settings.clock_origin;
  a.exposure = "instant";
  a.pass = "corrected";
  a.config = "PhysicalFrame-v1/" + std::to_string(c.frame);
  a.observer = "KerrSchild-v1/" + std::to_string(f.trajectory());
  a.projection = std::string(f.horizontal == 0. ? "FullSphere/"
                             : f.margin         ? "Perspective/Margin/"
                                                : "Perspective/Clip/") +
                 std::to_string(f.sampling());
  const auto bits = [](const auto& values) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::hex << std::setfill('0');
    for (double v : values) {
      out << std::setw(16) << std::bit_cast<uint64_t>(v);
    }
    return out.str();
  };
  a.observer += "/" + bits(f.event.position) + bits(f.event.four_velocity);
  a.projection +=
      "/" + bits(f.event.forward) + bits(f.event.up) + bits(f.event.right);
  a.model = c.snapshot.operation == Operation::Synthetic
                ? "Diffuse-Synthetic-v1"
                : "Diffuse-Kerr-v1";
  a.selection = "C8-AM-Sigma-v1/" + std::to_string(c.frame);
  a.length_unit = "M";
  a.legacy = "PhysicalFrame-Diffuse-v1/" + std::to_string(c.frame);
  for (const char* name : {"white", "dirR", "dirG", "dirB", "checker", "bandR",
                           "bandG", "bandB"}) {
    a.channels.push_back({name, "model", "linear", "component"});
  }
  a.visible_keys = 8 * c.width * c.height;
  a.exterior_keys = 8 * f.centers() - a.visible_keys;
  a.choices = std::move(choices);
  p.generation = c.generation;
  p.attempt = c.snapshot.attempt;
  p.side = c.side;
  p.nodes = 1;
  p.owners.resize(c.layout().count());
  image::validate(p);
  return p;
}
void collect_mask(const Config& c, const Message& msg,
                  std::vector<uint8_t>& choices) {
  const auto layout = c.layout();
  OwnerMask mask(layout, msg.source, msg.decisions);
  require(mask.count() == msg.count &&
          mask.checksum(c.frame, c.generation) == msg.checksum);
  if (choices.empty()) {
    choices.resize(c.snapshot.frame->centers());
  }
  const auto owned = layout.owned(msg.source);
  require(owned.size() == msg.decisions.size());
  for (size_t i = 0; i < owned.size(); ++i) {
    choices.at(owned[i]) = msg.decisions[i];
  }
}
ImageFlow::ImageFlow(const Config& c)
    : ticket{0, c.generation, c.snapshot.attempt},
      slots_(c.snapshot.image.value().slots),
      total_(c.layout().count()) {}
void ImageFlow::ready() {
  require(phase_ == Phase::Opening);
  phase_ = Phase::Running;
}
void ImageFlow::enqueue(Message message, size_t pe) {
  const auto tile = message.destination;
  require((phase_ == Phase::Opening || phase_ == Phase::Running) &&
          message.kind == Kind::Correct &&
          message.generation == ticket.generation && tile < total_ &&
          entries_.size() < 64);
  for (const auto& [id, e] : entries_) {
    require(id != tile && e.request.producer != pe % 64);
  }
  entries_.emplace(tile, Entry{{ticket, 0, pe % 64, tile}, std::move(message)});
  entries_.at(tile).queued =
      std::chrono::duration<double>(
          std::chrono::steady_clock::now().time_since_epoch())
          .count();
  queue_.push_back(tile);
}
ImageFlow::Entry& ImageFlow::find(const writer::Request& request, State state) {
  auto& e = entries_.at(request.tile);
  require(phase_ == Phase::Running && e.request == request && e.state == state);
  return e;
}
std::optional<writer::Request> ImageFlow::reserve() {
  if (phase_ != Phase::Running || queue_.empty() ||
      outstanding_ >= slots_ + size_t(probe_)) {
    return {};
  }
  if (outstanding_ == slots_) {
    probe_ = false;
  }
  auto& e = entries_.at(queue_.front());
  queue_.pop_front();
  ++outstanding_;
  e.state = State::Requested;
  return e.request;
}
void ImageFlow::pressure(const writer::Request& r) {
  auto& e = find(r, State::Requested);
  e.state = State::Queued;
  --outstanding_;
  queue_.push_front(r.tile);
}
Message ImageFlow::grant(const writer::Request& r) {
  auto& e = find(r, State::Requested);
  e.state = State::Granted;
  if (!e.message.config.snapshot.quiet)
    std::printf("IMAGE_WAIT,%zu,%.9f\n", r.tile,
                std::chrono::duration<double>(
                    std::chrono::steady_clock::now().time_since_epoch())
                        .count() -
                    e.queued);
  return std::exchange(e.message, Message{});
}
std::optional<Message> ImageFlow::join(size_t tile) {
  auto& e = entries_.at(tile);
  if (e.state != State::Acknowledged || e.message.kind != Kind::Done) {
    return {};
  }
  auto result = std::move(e.message);
  entries_.erase(tile);
  ++completed_;
  return result;
}
std::optional<Message> ImageFlow::done(const Message& message) {
  auto& e = entries_.at(message.source);
  require(phase_ == Phase::Running && message.kind == Kind::Done &&
          message.ordinal == static_cast<size_t>(Kind::Correct) &&
          message.generation == ticket.generation && message.pe >= 0 &&
          size_t(message.pe) % 64 == e.request.producer &&
          (e.state == State::Granted || e.state == State::Acknowledged) &&
          e.message.kind != Kind::Done);
  e.message = message;
  return join(message.source);
}
std::optional<Message> ImageFlow::ack(const writer::Request& r) {
  auto& e = find(r, State::Granted);
  --outstanding_;
  e.state = State::Acknowledged;
  return join(r.tile);
}
void ImageFlow::finish() {
  require(phase_ == Phase::Running && completed_ == total_ &&
          entries_.empty() && !outstanding_ && queue_.empty());
  phase_ = Phase::Sealing;
}
void ImageFlow::sealed() {
  require(phase_ == Phase::Sealing);
  phase_ = Phase::Publishing;
}
void ImageFlow::published() {
  require(phase_ == Phase::Publishing);
  phase_ = Phase::Published;
}
void ImageFlow::failed() {
  require(!terminal());
  phase_ = Phase::Failed;
  entries_.clear();
  queue_.clear();
  outstanding_ = 0;
}
}  // namespace screen_tiles
