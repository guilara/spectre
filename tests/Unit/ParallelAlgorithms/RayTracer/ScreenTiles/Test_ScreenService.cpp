// Distributed under the MIT License.
// See LICENSE.txt for details.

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
  auto p = fixture(lane == 0 ? 32 : 7, lane + lane + 1, base + lane);
  p.nodes = 1;
  std::fill(p.owners.begin(), p.owners.end(), 0);
  return p;
}
}  // namespace
class ImageProducer : public CBase_ImageProducer {
  const std::array<Plan, 2> plans_{description(0), description(1)};

 public:
  ImageProducer() = default;
  void produce(Request request, CProxy_ScreenWriter writer, bool delayed) {
    if (delayed) {
      thisProxy[CkMyPe()].produce(request, writer, false);
      return;
    }
    if (request.producer != static_cast<Id>(CkMyPe())) {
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
  std::array<std::array<std::vector<Id>, 2>, 2> todo_;
  std::array<Id, 2> acks_{}, grants_{};
  std::array<Id, 2> totals_{};
  Id done_ = 0, callbacks_ = 0, other_pe_ = 0;
  std::string mode_;
  fs::path root_;
  bool cancelling_ = false;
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
    writer_ = CProxy_ScreenWriter::ckNew(true);
    producers_ = CProxy_ImageProducer::ckNew();
    CkPrintf("TOPOLOGY %d %d %d\n", CkNumPes(), CkNumNodes(), int(getpid()));
    for (Id lane = 0; lane < 2; ++lane) {
      auto p = description(lane);
      totals_[lane] = p.owners.size();
      for (Id i = 0; i < p.owners.size(); ++i) {
        todo_[lane][CkNumPes() == 2 && i % 5 == 0 ? 1 : 0].push_back(i);
      }
      Start start{lane, 131072,
                  (fs::path(msg->argv[1]) / p.image.camera).string(), p};
      if (mode_ == "zero") {
        start.capacity = 0;
      }
      writer_[0].open(start, callback_);
    }
    delete msg;
  }
  void reply(CkDataMsg* msg) {
    ++callbacks_;
    auto response = Reply::take(msg);
    auto r = response.request;
    const Ticket t = r.ticket;
    const auto l = t.lane;
    switch (response.event) {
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
        request(t, 0);
        if (mode_ != "timeout" && mode_ != "after") {
          request(t, 1);
        }
        break;
      case Event::Grant:
        ++grants_[l];
        if (mode_ == "timeout") {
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
          producers_[static_cast<int>(r.producer)].produce(r, writer_,
                                                           grants_[l] == 1);
        }
        break;
      case Event::Ack:
        ++acks_[l];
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
        if (mode_ != "ok" || grants_[l] != acks_[l] ||
            acks_[l] != response.count || response.peak > 131072) {
          CkAbort("Invalid writer completion");
        }
        CkPrintf("LANE %llu %llu %llu %llu %.9f %.9f %.9f %.9f\n",
                 static_cast<unsigned long long>(l),
                 static_cast<unsigned long long>(response.count),
                 static_cast<unsigned long long>(response.peak),
                 static_cast<unsigned long long>(response.waits),
                 response.writing, response.closing, response.publication,
                 response.waited);
        if (++done_ == 2) {
          CkStartQD(CkCallback(CkIndex_ImageDriver::quiet(), thisProxy));
        }
        break;
      case Event::Failed:
        if (mode_ == "stale" && t.attempt != base + l) {
          writer_[0].cancel({l, base + 1, base + l});
          break;
        }
        if (mode_ == "ok") {
          CkAbort("Unexpected writer failure");
        }
        if (++done_ == 2) {
          CkStartQD(CkCallback(CkIndex_ImageDriver::quiet(), thisProxy));
        }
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
    if (done_ != 2) {
      CkAbort("Unfinished lanes");
    }
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    CkPrintf("DRAIN %s %llu %llu %ld\n", mode_.c_str(),
             static_cast<unsigned long long>(callbacks_),
             static_cast<unsigned long long>(other_pe_), usage.ru_maxrss);
    CkExit();
  }
};
#include "Test_ScreenService.def.h"
