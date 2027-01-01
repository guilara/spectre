// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <array>
#include <chrono>
#include <cstring>
#include <fstream>
#include <map>
#include <string>
#include <sys/resource.h>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarGeometry.hpp"
#include "ParallelAlgorithms/RayTracer/SharedSampling.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/SyntheticIndex.hpp"
#include "ParallelAlgorithms/RayTracer/Stellar/TileWork.hpp"
#include "Test_TileWork.decl.h"

void mesh_tests(int, char**);
namespace {
using namespace stellar;
using namespace stellar::tiles;
using namespace screen_tiles::stars;
namespace df = screen_tiles::stars::diffuse;
using A = ray_tracing::SourceAssessment;
struct Record {
  Id id, cell;
  double x, y, sign;
  Vector dir, xyz;
  double mu;
};
struct Pair {
  Id pixel, id, cell;
  double dx, dy, mu, w, res;
};
struct CenterRow {
  Id key;
  int assessment, stop;
  Vector sky, launch;
  std::array<Vector, 2> axes, columns;
  int reason;
};
static_assert(sizeof(Record) == 96 && sizeof(Pair) == 64 &&
              sizeof(CenterRow) == 168);
struct Data {
  std::atomic<bool> failed{false};
  int window = 0;
  std::string root, base, index;
  Detector detector{65, 33, true};
  Spatial::Handle sky;
  int lanes = 1;
  std::unique_ptr<SamplePlan> plan;
  Layout layout;
  std::vector<Box> boxes;
  Box output, coverage;
  std::vector<Site> sites;
  std::map<Id, Primary> centers;
  std::vector<Result> results;
  std::vector<std::vector<Pair>> pairs;
  std::vector<std::vector<Record>> records;
  std::unique_ptr<Work> work;
  Method method;
  Supply supply;
  double begin[2][6]{}, end[2][6]{};
  std::string dir() const {
    return root + "/" + std::to_string(window) + "full/";
  }
  void init(int epoch) {
    boxes.clear();
    sites.clear();
    centers.clear();
    supply = {};
    method = window ? (epoch % 2 ? Method::HybridBeam : Method::Triangulated)
                    : static_cast<Method>(epoch - 1);
    if (window) {
      window = (epoch + 1) / 2;
      int xs[] = {3734, 309, 1946, 1054}, ys[] = {2054, 906, 1641, 897};
      int x = xs[window - 1], y = ys[window - 1];
      output = {x, y, x + 32, y + 32};
      coverage = {x - 4, y - 4, x + 36, y + 36};
      for (int j = y; j < y + 32; j += 16)
        for (int i = x; i < x + 32; i += 16)
          boxes.push_back({i, j, i + 16, j + 16});
      layout = {{x - 6, y - 6, x + 38, y + 38},
                [=](Box b, const auto& emit) {
                  ray_tracing::screen::C8 grid{3840, 2160, false, 1.};
                  for (int j = b.top; j < b.bottom; ++j)
                    for (int i = b.left; i < b.right; ++i)
                      for (size_t k = 0; k < 8; ++k) {
                        auto xy = grid.position(8 * (3840 * j + i) + k);
                        emit({8 * size_t((j - y + 6) * 44 + i - x + 6) + k,
                              xy[0], xy[1]});
                      }
                },
                {{x, y}}};
      detector = {};
    } else {
      plan = std::make_unique<SamplePlan>(detector);
      layout = geometry_view(*plan);
      output = plan->output();
      coverage = plan->donors();
      const auto count = plan->counts();
      for (size_t i = 0; i < count.tiles; ++i)
        boxes.push_back(plan->tile(i));
    }
    results.assign(boxes.size(), {});
    pairs.assign(boxes.size(), {});
    records.assign(lanes, {});
    work = std::make_unique<Work>(epoch, layout, output, boxes, lanes, method,
                                  lanes == 2);
  }
  void archive() {
    std::ifstream input(dir() + "vertices");
    Site s{};
    int state, corr;
    Vector v;
    while (input >> s.id >> s.x >> s.y >> state >> corr >> v[0] >> v[1] >>
           v[2]) {
      s.prediction = {State(state), v};
      s.correction.reset();
      if (corr)
        s.correction = s.prediction;
      sites.push_back(s);
    }
    ensure(sites.size() == 15488);
    size_t purchases[] = {975, 974, 974, 976};
    ensure(size_t(std::count_if(sites.begin(), sites.end(), [](auto& site) {
             return bool(site.correction);
           })) == purchases[window - 1]);
    std::ifstream files(base + "/centers");
    std::string path;
    while (files >> path) {
      std::ifstream f(base + "/" + path, std::ios::binary);
      CenterRow a;
      while (f.read(reinterpret_cast<char*>(&a), sizeof a)) {
        int i = int(a.key % 3840) - output.left,
            j = int(a.key / 3840) - output.top;
        if (i >= -8 && i < 40 && j >= -8 && j < 40) {
          State st = a.assessment == 1                ? State::captured
                     : a.assessment == 0 && !a.reason ? State::valid
                                                      : State::unavailable;
          ensure(centers
                     .emplace(a.key,
                              Primary{{st, a.sky}, a.launch, a.axes, a.columns})
                     .second);
        }
      }
    }
    ensure(centers.size() == 2304);
    if (!sky)
      sky = SyntheticIndex::open(
          index,
          "c274efc1c91f37f016ed7f5fd8f4265e6d546053cc8dbd0754345b348e139f38",
          manifest_pin, payload_pin, 1664ul << 20);
    ensure(sky->startup().input.authentications == 1);
  }
  void generate() {
    std::map<size_t, df::Center> data;
    plan->visit(plan->context(), [&](int x, int y, auto key) {
      auto beam = plan->direction(x + .5, y + .5);
      auto& r = data[key.value()];
      r.result = {A::Crossing, ray_tracing::PhotonStop::Source, beam.direction};
      r.reason = ray_tracing::DerivativeReason::Valid;
      r.launch = beam.direction;
      r.columns = r.axes = beam.tangents;
      centers.emplace(*key, primary(r));
    });
    if (method != Method::EllipticalBeam) {
      Centers get = [&](size_t p) -> const df::Center& { return data.at(p); };
      auto mask = select(*plan, get);
      std::vector<Ordinary> direct;
      for (auto q : mask.keys) {
        auto xy = plan->position(q);
        direct.push_back({q,
                          {0, 1, 0},
                          df::Status::Completed,
                          {A::Crossing, ray_tracing::PhotonStop::Source,
                           plan->direction(xy[0], xy[1]).direction}});
      }
      direct.front().value = {};
      JoinedSamples joined(*plan, get, mask, direct);
      auto counts = plan->counts();
      size_t changes = 0;
      for (size_t i = 0; i < counts.sites; ++i) {
        auto s = joined.site(plan->site_key(i));
        changes += bool(s.correction);
        sites.push_back(s);
      }
      ensure(changes == counts.purchases &&
             joined.site(mask.keys.front()).correction->state != State::valid);
      if (detector.width == 256)
        ensure(counts.centers == 38480 && counts.sites == 307840 &&
               counts.eligible == 304440 && changes == 30444 &&
               boxes.size() == 40);
      CkPrintf("generated %zu %zu %zu %zu %zu\n", boxes.size(), data.size(),
               sites.size(), counts.eligible, changes);
    }
    if (!sky) {
      std::vector<Source> stars;
      for (double y = 1.125; y < output.bottom; y += 15)
        for (double x = 1.125; x < output.right; x += 7.75)
          stars.push_back({(Id(1) << 63) + stars.size(),
                           plan->direction(x, y).direction,
                           {.1, .2, .3}});
      sky = Spatial::fixture(stars);
    }
    supply.rotation = identity_rotation;
  }
  Settings settings(Box box) {
    Settings s{int(detector.width), int(detector.height),
               detector.width * .5 * std::sqrt(3.), box, coverage};
    if (method != Method::Triangulated)
      s.hybrid = HybridBeam{[this](Id id) { return centers.at(id); }};
    return s;
  }
  void ready() {
    if (window)
      archive();
    else
      generate();
    if (method != Method::EllipticalBeam) {
      size_t seen = 0;
      layout.enumerate(layout.domain, [&](Point p) {
        auto& s = sites.at(p.rank);
        ensure(p.x == s.x && p.y == s.y);
        ++seen;
      });
      ensure(seen == sites.size());
    }
    supply.sky = sky;
    CkPrintf("lease %ld %zu %zu\n", long(sky.use_count()),
             sky->startup().input.authentications,
             sky->startup().resident_bytes);
    supply.key = [this](size_t rank) {
      return window ? Id(8 * ((layout.domain.top + int(rank / 8 / 44)) * 3840 +
                              layout.domain.left + int(rank / 8 % 44)) +
                         rank % 8)
                    : Id(plan->site_key(rank));
    };
    supply.position = [this](size_t rank) {
      auto q = supply.key(rank);
      auto xy = window
                    ? ray_tracing::screen::C8{3840, 2160, false, 1.}.position(q)
                    : plan->position(q);
      return Point{rank, xy[0], xy[1]};
    };
    supply.answer = [this](size_t rank) { return sites.at(rank); };
    supply.server = [this](size_t rank) {
      return (window ? rank / 8 % 44 / 16
                     : plan->layout().sample_owner(plan->site_key(rank))) %
             lanes;
    };
    supply.settings = [this](size_t i) {
      auto s = settings(boxes.at(i));
      if (s.hybrid && window)
        s.hybrid->observe = [this, i](const Deposit& d) {
          pairs[i].push_back({d.pixel, d.source, d.cell, d.transfer.dx,
                              d.transfer.dy, d.transfer.mu, d.weight,
                              d.residual});
        };
      return s;
    };
    supply.record = [this](size_t pe, const Packet& packet) {
      auto& d = packet.light;
      records.at(pe).push_back({d.star.id, d.cell, d.x, d.y, double(d.parity),
                                d.star.direction, d.star.xyz, packet.image.mu});
    };
    supply.collect = [this](size_t i, Result&& r) {
      results.at(i) = std::move(r);
    };
  }
  void check() {
    work->finish();
    std::vector<Key> all;
    std::vector<Record> found;
    std::vector<Pair> accepted;
    std::array<size_t, 8> rejected{};
    std::array<size_t, 10> beam{};
    for (int pe = 0; pe < lanes; ++pe) {
      auto z = work->report(pe);
      CkPrintf(
          "lane %d %d %d %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu %zu\n",
          window, int(method), pe, z.cells, z.generated, z.peak, z.remote,
          z.queries.queries, z.queries.max_hits, z.images, z.routed, z.cross,
          z.pending, z.passes, z.queries.spilled_rows);
      CkPrintf("traffic %d %d %d %zu %zu %zu %zu %zu %zu\n", window,
               int(method), pe, z.light_cross, z.received, z.retained,
               z.queries.delivered, z.queries.examined, z.queries.merge_passes);
      if (lanes == 2 && detector.width == 256 &&
          method != Method::EllipticalBeam)
        ensure(z.light_cross > 0);
      if (lanes == 2 && method != Method::EllipticalBeam)
        ensure(z.remote && z.cross);
      for (size_t j = 0; j < 8; ++j)
        rejected[j] += z.rejected[j];
      found.insert(found.end(), records[pe].begin(), records[pe].end());
    }
    for (size_t i = 0; i < results.size(); ++i) {
      auto& r = results[i];
      for (size_t j = 0; j < 8; ++j)
        rejected[j] += r.rejected[j];
      for (size_t j = 0; j < 10; ++j)
        beam[j] += r.beam_counts[j];
      accepted.insert(accepted.end(), pairs[i].begin(), pairs[i].end());
      auto& keys = work->cells(i);
      all.insert(all.end(), keys.begin(), keys.end());
    }
    std::sort(all.begin(), all.end());
    std::sort(found.begin(), found.end(), [](auto& a, auto& b) {
      return std::tie(a.cell, a.id) < std::tie(b.cell, b.id);
    });
    std::sort(accepted.begin(), accepted.end(), [](auto& a, auto& b) {
      return std::tie(a.pixel, a.id, a.cell) < std::tie(b.pixel, b.id, b.cell);
    });
    Result ref;
    bool hb = method == Method::HybridBeam;
    if (window) {
      std::ifstream f(dir() + "triangles");
      Key k;
      size_t n = 0;
      Id id;
      while (f >> id >> k[0] >> k[1] >> k[2]) {
        ensure(id == n && all.at(n) == k);
        ++n;
      }
      ensure(n == all.size());
      auto compare = [&](std::string file, auto& rows, size_t bytes) {
        std::ifstream in(dir() + file, std::ios::binary);
        for (size_t i = 0; i < rows.size(); ++i) {
          auto z = rows[i];
          if (!in.read(reinterpret_cast<char*>(&z), sizeof(z)) ||
              std::memcmp(&z, &rows[i], bytes)) {
            CkPrintf("first mismatch %s %zu\n", file.c_str(), i);
            ensure(false);
          }
        }
        ensure(in.peek() == EOF);
      };
      compare("records", found, hb ? 88 : 96);
      if (window == 1) {
        size_t interior = 0, guard = 0;
        for (auto& row : found) {
          auto in = [&](Box box) {
            return row.x >= box.left && row.x < box.right && row.y >= box.top &&
                   row.y < box.bottom;
          };
          interior += in(output);
          guard += in(coverage);
        }
        CkPrintf("P1 guard %zu %zu\n", interior, guard - interior);
        ensure(interior == 13 && guard == 21);
      }
      if (hb)
        compare("pairs", accepted, 64);
      std::ifstream raster(dir() + (hb ? "hb" : "tri"));
      unsigned mask;
      Vector v;
      while (raster >> mask >> v[0] >> v[1] >> v[2]) {
        ref.pixels.push_back(v);
        ref.mask.push_back(mask);
      }
      size_t geo[] = {133, 126, 130, 131};
      ref.rejected[2] = geo[window - 1];
      if (window == 4) {
        ref.rejected[0] = 15421;
        ref.rejected[3] = 5940;
        if (hb) {
          ref.beam_counts[6] = 259;
          ref.beam_counts[7] = 342839;
        }
      }
      ref.beam_counts[0] = accepted.size();
    } else {
      auto s = settings(output);
      if (method == Method::EllipticalBeam) {
        auto receiver = *s.hybrid;
        s.hybrid.reset();
        ref =
            render_elliptical(*sky, s, receiver, 100000, supply.rotation).light;
        ensure(all.empty());
      } else {
        auto mesh = certify(layout, layout.domain, 0, sites.size());
        ensure(mesh.cells == all);
        std::vector<Cell> cells;
        for (auto k : all)
          cells.push_back({cells.size(), k});
        ref =
            render_synthetic(*sky, s, sites, cells, 100000, {}, supply.rotation)
                .light;
        ensure(ref.images == found.size() && !found.empty());
      }
    }
    for (size_t i = 0; i < results.size(); ++i) {
      auto b = boxes[i];
      size_t k = 0;
      for (int y = b.top; y < b.bottom; ++y)
        for (int x = b.left; x < b.right; ++x) {
          size_t j =
              (y - output.top) * (output.right - output.left) + x - output.left;
          if (results[i].mask.at(k) != ref.mask.at(j) ||
              std::memcmp(&results[i].pixels.at(k), &ref.pixels.at(j),
                          sizeof(Vector))) {
            CkPrintf("first pixel mismatch %d %d\n", x, y);
            ensure(false);
          }
          ++k;
        }
    }
    ensure(beam == ref.beam_counts && rejected == ref.rejected);
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    CkPrintf("verified %d %d %zu %zu %zu %zu %ld\n", window, int(method),
             all.size(), found.size(), beam[0], rejected[2], usage.ru_maxrss);
    for (int step = 0; step < 6; ++step) {
      double overlap = lanes == 2 ? std::min(end[0][step], end[1][step]) -
                                        std::max(begin[0][step], begin[1][step])
                                  : 0;
      CkPrintf("timing %d %.7f %.7f %.7f\n", step,
               end[0][step] - begin[0][step], end[1][step] - begin[1][step],
               overlap);
    }
    work.reset();
  }
};
std::unique_ptr<Data> node;
}  // namespace
class TileWorker : public CBase_TileWorker {
  CProxy_TileDriver driver_;
  int mask_ = 0, epoch_ = 1, stage_ = 0;

 public:
  explicit TileWorker(CProxy_TileDriver driver) : driver_(driver) {}
  void start(int epoch, int stage) {
    const int pe = CkMyPe();
    try {
      if (stage == 0) {
        if (!pe)
          node->init(epoch);
      } else if (stage == 2) {
        if (!pe)
          node->ready();
      } else if (stage == 8) {
        if (!pe)
          node->check();
      } else {
        int phase = stage == 1 ? 0 : stage - 2;
        node->begin[pe][phase] = CkWallTimer();
        node->work->run({size_t(epoch), size_t(phase), size_t(pe)},
                        node->supply);
        node->end[pe][phase] = CkWallTimer();
      }
    } catch (const std::exception& e) {
      CkPrintf("failure %d %d %d %s\n", epoch, stage, pe, e.what());
      node->failed = true;
    }
    thisProxy.offer(epoch, stage, pe);
  }
  void offer(int epoch, int stage, int sender) {
    if (epoch != epoch_ || stage != stage_ || sender < 0 ||
        sender >= CkNumPes() || (mask_ & (1 << sender))) {
      node->failed = true;
      return;
    }
    mask_ |= 1 << sender;
    if (mask_ == (1 << CkNumPes()) - 1) {
      mask_ = 0;
      if (++stage_ == 9) {
        stage_ = 0;
        ++epoch_;
      }
      driver_.done(epoch, stage, CkMyPe());
    }
  }
};
class TileDriver : public CBase_TileDriver {
  CProxy_TileWorker workers_;
  double started_ = 0;
  int epoch_ = 1, stage_ = 0, mask_ = 0, last_ = 3;

 public:
  explicit TileDriver(CkArgMsg* msg) {
    if (CkNumNodes() != 1 || CkNumPes() > 2)
      CkAbort("one SMP process required");
    std::string mode = msg->argc > 1 ? msg->argv[1] : "odd";
    if (mode == "mesh") {
      mesh_tests(msg->argc - 1, msg->argv + 1);
      delete msg;
      CkExit();
      return;
    }
    node = std::make_unique<Data>();
    node->lanes = CkNumPes();
    if (mode == "full")
      node->detector = {256, 144, true};
    if (mode == "archive") {
      ensure(msg->argc == 5);
      node->window = 1;
      last_ = 8;
      node->root = msg->argv[2];
      node->base = msg->argv[3];
      node->index = msg->argv[4];
    }
    delete msg;
    workers_ = CProxy_TileWorker::ckNew(thisProxy);
    started_ = CkWallTimer();
    workers_.start(epoch_, stage_);
    CkStartQD(CkCallback(CkIndex_TileDriver::quiet(), thisProxy));
  }
  void done(int epoch, int stage, int sender) {
    if (epoch != epoch_ || stage != stage_ || sender < 0 ||
        sender >= CkNumPes() || (mask_ & (1 << sender))) {
      node->failed = true;
      return;
    }
    mask_ |= 1 << sender;
  }
  void quiet() {
    CkPrintf("barrier %d %d %.7f\n", epoch_, stage_, CkWallTimer() - started_);
    if (node->failed || mask_ != (1 << CkNumPes()) - 1) {
      if (node->work)
        node->work->invalidate();
      node.reset();
      CkAbort("Incomplete tile work, drained");
      return;
    }
    mask_ = 0;
    if (++stage_ == 9) {
      stage_ = 0;
      if (++epoch_ > last_) {
        node.reset();
        CkPrintf("drain zero credits outstanding, zero solver starts\n");
        CkExit();
        return;
      }
    }
    started_ = CkWallTimer();
    workers_.start(epoch_, stage_);
    CkStartQD(CkCallback(CkIndex_TileDriver::quiet(), thisProxy));
  }
};
#include "Test_TileWork.def.h"
