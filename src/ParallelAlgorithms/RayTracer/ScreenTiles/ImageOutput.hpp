// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <deque>
#include <map>
#include <optional>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenProtocol.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/WriterProtocol.hpp"

namespace screen_tiles {
std::string observation_path(const std::string& root,
                             const image::Image& observation);
image::Plan image_plan(const Config& c, std::vector<uint8_t> choices);
void collect_mask(const Config& c, const Message& msg,
                  std::vector<uint8_t>& choices);

/// FrameControl joins independent writer and renderer completions.
/// Only descriptors and final statistics reach this object.
class ImageFlow {
 public:
  explicit ImageFlow(const Config& c);
  void ready();
  void enqueue(Message message, size_t pe);
  std::optional<writer::Request> reserve();
  void pressure(const writer::Request& request);
  Message grant(const writer::Request& request);
  std::optional<Message> ack(const writer::Request& request);
  std::optional<Message> done(const Message& message);
  void finish();
  void sealed();
  void published();
  void failed();
  size_t outstanding() const { return outstanding_; }
  bool terminal() const {
    return phase_ == Phase::Published || phase_ == Phase::Failed;
  }
  const writer::Ticket ticket;

 private:
  enum class Phase { Opening, Running, Sealing, Publishing, Published, Failed };
  enum class State { Queued, Requested, Granted, Acknowledged };
  struct Entry {
    writer::Request request;
    Message message;
    State state = State::Queued;
    double queued = 0.;
  };
  Entry& find(const writer::Request& request, State state);
  std::optional<Message> join(size_t tile);
  Phase phase_ = Phase::Opening;
  size_t slots_, total_, completed_ = 0, outstanding_ = 0;
  std::map<size_t, Entry> entries_;
  std::deque<size_t> queue_;
  bool probe_ = true;
};
}  // namespace screen_tiles
