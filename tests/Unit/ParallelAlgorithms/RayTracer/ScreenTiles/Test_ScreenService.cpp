// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "TestTrace.hpp"

#include <algorithm>
#include <array>
#include <sys/resource.h>
#include <unistd.h>
#include <vector>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenMessages.hpp"
#include "ScreenService.decl.h"
#include "Test_ScreenService.decl.h"
#include "WriterFixture.hpp"

namespace {
using namespace screen_tiles::writer_fixture;
using namespace screen_tiles::writer;
Plan description(Id lane) {
  auto p = fixture(lane == 0 ? 32 : 7, lane == 1 ? 3 : 1, base + lane);
  if (lane == 2) {
    p.image.camera = "middle";
  }
  p.nodes = 1;
  std::fill(p.owners.begin(), p.owners.end(), 0);
  return p;
}
}  // namespace
class ImageProducer : public CBase_ImageProducer {
  const std::array<Plan, 3> plans_{description(0), description(1),
                                   description(2)};

 public:
  ImageProducer() = default;
  void produce(Request request, CProxy_ScreenWriter writer, bool delayed) {
    if (delayed) {
      thisProxy[CkMyPe()].produce(request, writer, false);
      return;
    }
    if (request.producer % static_cast<Id>(CkNumPes()) !=
        static_cast<Id>(CkMyPe())) {
      CkAbort("Wrong PE");
    }
    const auto& p = plans_.at(request.ticket.lane);
    Payload data{request, pixels(p, request.tile)};
    writer[0].submit(data);
  }
};
class ImageDriver : public CBase_ImageDriver {
  CProxy_ScreenWriter writer_;
  CProxy_ImageProducer producers_;
  CkCallback callback_;
  std::array<std::array<std::vector<Id>, 5>, 3> todo_;
  std::array<Id, 3> acks_{}, grants_{};
  std::array<Id, 3> totals_{};
  Id done_ = 0, callbacks_ = 0, other_pe_ = 0;
  std::string mode_;
  fs::path root_;
  bool cancelling_ = false;
  Limits limits_;
  Id wave_ = 0;
  bool waves_ = false;
  double started_ = CkWallTimer();
  std::array<std::optional<Request>, 3> held_{}, refused_{};
  std::array<bool, 3> ended_{};
  void end(Id lane) {
    if (std::exchange(ended_[lane], true)) {
      CkAbort("Duplicate terminal event");
    }
    if (++done_ == limits_.lanes) {
      CkStartQD(CkCallback(CkIndex_ImageDriver::quiet(), thisProxy));
    }
  }
  void retry_after_pressure(Id l) {
    if (held_[l] && refused_[l]) {
      writer_[0].submit(
          Payload{*held_[l], pixels(description(l), held_[l]->tile)});
      held_[l].reset();
    }
  }
  void request(Ticket t, Id pe) {
    auto& q = todo_[t.lane][pe];
    if (q.empty()) {
      return;
    }
    Request r{t, 0, pe, q.back()};
    q.pop_back();
    writer_[0].reserve(r, callback_);
  }

 public:
  explicit ImageDriver(CkArgMsg* msg) {
    if (msg->argc != 3) {
      CkAbort("Expected output directory and mode");
    }
    mode_ = msg->argv[2];
    root_ = msg->argv[1];
    callback_ = CkCallback(CkIndex_ImageDriver::reply(nullptr), thisProxy);
    waves_ = mode_ == "single" || mode_ == "multi";
    if (waves_) {
      limits_ = {3, 5, mode_ == "single" ? 1UL : 2UL, 4, 131072};
    }
    if (mode_ == "pressure") {
      limits_.pending = 0;
    }
    writer_ = CProxy_ScreenWriter::ckNew(limits_, true);
    producers_ = CProxy_ImageProducer::ckNew();
    CkPrintf("TOPOLOGY %d %d %d\n", CkNumPes(), CkNumNodes(), int(getpid()));
    delete msg;
    launch();
  }
  void launch() {
    done_ = 0;
    acks_ = {};
    grants_ = {};
    ended_ = {};
    for (Id lane = 0; lane < limits_.lanes; ++lane) {
      auto p = description(lane);
      p.generation += wave_;
      p.attempt += wave_ * 10;
      if (wave_ == 1) {
        p.image.sequence = "following";
      }
      totals_[lane] = p.owners.size();
      for (Id i = 0; i < p.owners.size(); ++i) {
        todo_[lane][waves_ ? i % 4 : (CkNumPes() == 2 && i % 5 == 0 ? 1 : 0)]
            .push_back(i);
      }
      Start start{
          lane, 131072,
          (root_ / (p.image.camera + (waves_ ? std::to_string(wave_) : "")))
              .string(),
          std::move(p)};
      if (mode_ == "zero") {
        start.capacity = 0;
      }
      writer_[0].open(start, callback_);
    }
  }
  void reply(CkDataMsg* msg) {
    ++callbacks_;
    auto response = Reply::take(msg);
    auto r = response.request;
    const Ticket t = r.ticket;
    const auto l = t.lane;
    switch (response.event) {
      case Event::Pressure:
        if (mode_ != "pressure" || refused_[l]) {
          CkAbort("Unexpected pressure");
        }
        refused_[l] = r;
        retry_after_pressure(l);
        break;
      case Event::Ready:
        if (mode_ == "early") {
          writer_[0].finish(t);
          break;
        }
        if (mode_ == "stale") {
          auto stale = r;
          ++stale.ticket.attempt;
          writer_[0].reserve(stale, callback_);
          break;
        }
        if (wave_ == 1) {
          Request late{{l, base + 1, base + l}, 0, 0, 0};
          writer_[0].submit(Payload{late, {}});
          writer_[0].cancel(late.ticket);
          writer_[0].reserve(late, callback_);
          late.ticket = t;
          --late.ticket.attempt;
          writer_[0].submit(Payload{late, {}});
          writer_[0].cancel(late.ticket);
          writer_[0].reserve(late, callback_);
          writer_[0].publish(Proof{late.ticket, {}});
          auto mismatch = description(l);
          mismatch.generation = t.generation;
          mismatch.attempt = t.attempt;
          mismatch.image.sequence = "forged";
          writer_[0].open(Start{l, 131072, (root_ / "forged").string(),
                                std::move(mismatch)},
                          callback_);
        }
        if (waves_) {
          for (Id i = 0; i < limits_.producers; ++i) {
            request(t, i);
          }
          break;
        }
        request(t, 0);
        if (mode_ != "timeout" && mode_ != "after") {
          request(t, 1);
        }
        break;
      case Event::Grant:
        ++grants_[l];
        if (waves_) {
          if (screen_tiles::test_trace())
            CkPrintf("WAIT %.9f\n", response.waited);
        }
        if (mode_ == "pressure" && grants_[l] == 1) {
          held_[l] = r;
          retry_after_pressure(l);
        } else if (mode_ == "timeout") {
          if (grants_[0] + grants_[1] == 2) {
            CcdCallFnAfter(
                [](void* arg, double) {
                  std::unique_ptr<CkCallback> cb(static_cast<CkCallback*>(arg));
                  cb->send();
                },
                new CkCallback(CkIndex_ImageDriver::quiet(), thisProxy), 10.);
          }
        } else {
          other_pe_ += r.producer;
          producers_[static_cast<int>(r.producer) % CkNumPes()].produce(
              r, writer_, grants_[l] == 1);
        }
        break;
      case Event::Ack:
        ++acks_[l];
        if (mode_ == "pressure") {
          if (refused_[l]) {
            writer_[0].reserve(*refused_[l], callback_);
            refused_[l].reset();
          } else {
            writer_[0].cancel(t);
          }
          break;
        }
        if (mode_ == "after") {
          writer_[0].cancel(t);
          break;
        }
        if (mode_ == "seal" && acks_[l] == totals_[l]) {
          auto dir = root_ / (l == 0 ? "left" : "right") /
                     ("attempt-" + std::to_string(t.attempt));
          fs::rename(dir / "pack-0.h5", dir / "detached.h5");
        }
        if (acks_[l] == totals_[l]) {
          writer_[0].finish(t);
        } else {
          request(t, r.producer);
        }
        break;
      case Event::Sealed: {
        Proof proof{t, response.receipt};
        if (waves_ && l == 2 && wave_ == 0) {
          fs::create_directory(root_ / "middle0" / "frame.h5");
        }
        if (mode_ == "publish") {
          auto dir = root_ / (l == 0 ? "left" : "right") /
                     ("attempt-" + std::to_string(t.attempt));
          fs::create_directory(dir / "pending.h5");
        }
        if (mode_ == "forge") {
          ++proof.receipt.checksum;
        }
        writer_[0].publish(proof);
        break;
      }
      case Event::Published:
        if ((mode_ != "ok" && !waves_) || (waves_ && wave_ == 0 && l == 2) ||
            grants_[l] != acks_[l] || acks_[l] != response.count ||
            response.peak > 131072) {
          CkAbort("Invalid writer completion");
        }
        if (response.depth > limits_.pending ||
            response.concurrency > limits_.slots) {
          CkAbort("Admission overflow");
        }
        if (screen_tiles::test_trace())
          CkPrintf("PEAK %lu %lu %lu %lu\n", wave_, l, response.concurrency,
                   response.depth);
        if (screen_tiles::test_trace())
          CkPrintf("LANE %llu %llu %llu %llu %.9f %.9f %.9f %.9f\n",
                   static_cast<unsigned long long>(l),
                   static_cast<unsigned long long>(response.count),
                   static_cast<unsigned long long>(response.peak),
                   static_cast<unsigned long long>(response.waits),
                   response.writing, response.closing, response.publication,
                   response.waited);
        end(l);
        break;
      case Event::Failed:
        if (mode_ == "stale" && t.attempt != base + l) {
          writer_[0].cancel({l, base + 1, base + l});
          break;
        }
        if (waves_ && wave_ == 1 &&
            (t.generation == base + 1 || t.attempt == base + l + 9 ||
             t.attempt == base + l + 10)) {
          if (screen_tiles::test_trace())
            CkPrintf("STALE %lu\n", l);
          break;
        }
        if ((waves_ && (l != 2 || wave_ != 0 || acks_[l] != totals_[l])) ||
            (mode_ == "pressure" && acks_[l] != 2) || mode_ == "ok") {
          CkAbort("Unexpected writer failure");
        }
        end(l);
        break;
    }
  }
  void quiet() {
    if (mode_ == "timeout" && !cancelling_) {
      cancelling_ = true;
      for (Id i = 0; i < 2; ++i) {
        Ticket t{i, base + 1, base + i};
        writer_[0].cancel(t);
      }
      return;
    }
    if (waves_ && wave_ == 0) {
      ++wave_;
      launch();
      return;
    }
    if (done_ != limits_.lanes) {
      CkAbort("Unfinished lanes");
    }
    CkPrintf("ELAPSED %.9f\n", CkWallTimer() - started_);
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    CkPrintf("DRAIN %s %llu %llu %ld\n", mode_.c_str(),
             static_cast<unsigned long long>(callbacks_),
             static_cast<unsigned long long>(other_pe_), usage.ru_maxrss);
    CkExit();
  }
};
#include "Test_ScreenService.def.h"
