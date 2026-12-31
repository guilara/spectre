// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "TestTrace.hpp"

#include <atomic>
#include <chrono>
#include <thread>
#include "IO/Observer/Actions/GetLockPointer.hpp"
#include "IO/Observer/ObserverComponent.hpp"
#include "IO/Observer/ReductionActions.hpp"
#include "Parallel/CharmMain.tpp"
#include "Parallel/InitializationFunctions.hpp"
#include "Parallel/Invoke.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenObserver.hpp"
#include "ScreenService.decl.h"
#include "WriterFixture.hpp"

namespace screen_probe {
using namespace screen_tiles::writer;
using namespace screen_tiles::writer_fixture;
using Lookup = observers::Actions::GetLockPointer<observers::Tags::H5FileLock>;
using Clock = std::chrono::steady_clock;
std::atomic<int> inside{0};
std::atomic<int> screens{0};
const auto origin = Clock::now();
static double now() {
  return std::chrono::duration<double>(Clock::now() - origin).count();
}
// Widen the contention window in this test only.
std::atomic<bool> interrupt{false}, transferring{false};
struct Section {
  bool screen;
  double arrival = screen_tiles::test_trace() ? now() : 0.;
  std::unique_lock<Parallel::NodeLock> guard;
  double entered = screen_tiles::test_trace() ? now() : 0.;
  Section(Parallel::NodeLock& lock, bool is_screen = true)
      : screen(is_screen), guard(lock) {
    if (++inside != 1) {
      std::terminate();
    }
    if (screen) {
      ++screens;
    }
    if (screen && interrupt.exchange(false)) {
      transferring = true;
      std::this_thread::sleep_for(std::chrono::milliseconds(50));
      transferring = false;
    } else {
      std::this_thread::sleep_for(std::chrono::milliseconds(4));
    }
  }
  ~Section() {
    --inside;
    const double end = screen_tiles::test_trace() ? now() : 0.;
    guard.unlock();
    if (screen_tiles::test_trace())
      CkPrintf("SECTION %d %.9f %.9f %.9f\n", int(screen), arrival, entered,
               end);
  }
};
struct Cancel {
  template <class Component, class Box, class M, class Index>
  static void apply(Box&, Parallel::GlobalCache<M>&, const Index&,
                    CProxy_ScreenWriter writer, Ticket t) {
    const auto deadline = now() + 2.;
    while (!transferring && now() < deadline) {
      std::this_thread::sleep_for(std::chrono::microseconds(100));
    }
    if (!transferring) {
      CkAbort("Missed cancellation window");
    }
    writer[0].cancel(t);
    if (screen_tiles::test_trace())
      CkPrintf("CANCEL %.9f\n", now());
  }
};
struct Rows {
  template <class Component, class Box, class M, class Index>
  static void apply(Box&, Parallel::GlobalCache<M>& cache, const Index&) {
    auto& proxy =
        Parallel::get_parallel_component<observers::ObserverWriter<M>>(cache);
    auto* local = Parallel::local_branch(proxy);
    for (int i = 0; i < 24; ++i) {
      {
        Section probe(*local->template local_synchronous_action<Lookup>(),
                      false);
      }
      const auto start = screen_tiles::test_trace() ? now() : 0.;
      local->template local_synchronous_action<
          observers::ThreadedActions::WriteReductionDataRow>(
          cache, std::string("/Probe"),
          std::vector<std::string>{"Time", "Value"},
          std::make_tuple(double(i), double(i * i)));
      if (screen_tiles::test_trace())
        CkPrintf("ROW %d %.9f %.9f\n", i, start, now());
    }
  }
};
struct Driver {
  CProxy_ScreenWriter service;
  std::function<void()> rows;
  std::function<void(CProxy_ScreenWriter, Ticket)> cancel;
  Id wave = 0;
  Plan plan = fixture(32, 1, base);
  void open() {
    plan.nodes = 1;
    std::fill(plan.owners.begin(), plan.owners.end(), 0);
    plan.attempt = base + wave;
    std::string path = "case" + std::to_string(wave);
    service[0].open(Start{0, 131072, path, plan}, CkCallback(reply, this));
  }
  static void reply(void* self, void* message) {
    static_cast<Driver*>(self)->receive(
        Reply::take(static_cast<CkDataMsg*>(message)));
  }
  void receive(Reply value) {
    auto r = value.request;
    auto t = r.ticket;
    if (t.attempt != base + wave) {
      CkAbort("Unexpected ticket");
    }
    switch (value.event) {
      case Event::Failed:
        if (wave >= 2) {
          CkAbort("Unexpected failure");
        }
        ++wave;
        open();
        break;
      case Event::Ready:
        if (wave == 2) {
          rows();
        }
        service[0].reserve(r, CkCallback(reply, this));
        break;
      case Event::Grant:
        if (wave == 1) {
          interrupt = true;
          cancel(service, t);
        }
        service[0].submit(Payload{r, pixels(plan, r.tile)});
        break;
      case Event::Ack:
        if (wave == 1) {
          if (screen_tiles::test_trace())
            CkPrintf("ACK BEFORE CANCEL\n");
          break;
        }
        if (++r.tile == plan.owners.size()) {
          service[0].finish(t);
        } else {
          service[0].reserve(r, CkCallback(reply, this));
        }
        break;
      case Event::Sealed:
        if (wave == 0) {
          fs::create_directory(fs::path("case0") /
                               ("attempt-" + std::to_string(base)) /
                               "pending.h5");
        }
        service[0].publish(Proof{t, value.receipt});
        break;
      case Event::Published:
        if (value.count != 6 || wave != 2) {
          CkAbort("Incorrect final count");
        }
        CkPrintf("OBSERVER DONE %d\n", screens.load());
        break;
      default:
        CkAbort("Unexpected pressure");
    }
  }
};
template <class M>
struct Control {
  using chare_type = Parallel::Algorithms::Group;
  using metavariables = M;
  static constexpr bool checkpoint_data = false;
  using simple_tags_from_options = tmpl::list<>;
  using phase_dependent_action_list = tmpl::list<
      Parallel::PhaseActions<Parallel::Phase::Execute, tmpl::list<>>>;
  static void execute_next_phase(Parallel::Phase phase,
                                 Parallel::CProxy_GlobalCache<M>& cache) {
    if (phase != Parallel::Phase::Execute) {
      return;
    }
    auto& local = *Parallel::local_branch(cache);
    auto proxy =
        Parallel::get_parallel_component<observers::ObserverWriter<M>>(local);
    bind_observer<Section>(proxy);
    static Driver driver;
    auto group = Parallel::get_parallel_component<Control<M>>(local);
    driver.cancel = [group](CProxy_ScreenWriter writer, Ticket t) {
      auto copy = group;
      Parallel::simple_action<Cancel>(copy[1], writer, t);
    };
    driver.rows = [group]() {
      auto copy = group;
      Parallel::simple_action<Rows>(copy[1]);
    };
    driver.service = CProxy_ScreenWriter::ckNew(Limits{}, false);
    driver.open();
  }
};
struct Meta {
  using observed_reduction_data_tags = tmpl::list<>;
  using component_list =
      tmpl::list<observers::ObserverWriter<Meta>, Control<Meta>>;
  static constexpr Options::String help{"Local screen and observer test"};
  static constexpr std::array<Parallel::Phase, 3> default_phase_order{
      {Parallel::Phase::Initialization, Parallel::Phase::Execute,
       Parallel::Phase::Exit}};
  void pup(PUP::er&) {}
};
}  // namespace screen_probe
extern "C" void CkRegisterMainModule() {
  _registerScreenService();
  Parallel::charmxx::register_main_module<screen_probe::Meta>();
  Parallel::charmxx::register_init_node_and_proc({}, {});
}
