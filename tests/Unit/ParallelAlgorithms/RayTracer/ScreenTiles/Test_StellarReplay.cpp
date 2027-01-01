// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <algorithm>
#include <barrier>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <sys/resource.h>
#include <thread>
#include <yaml-cpp/yaml.h>
#include "ParallelAlgorithms/RayTracer/ScreenTiles/StellarFrame.hpp"
namespace stars = screen_tiles::stars;
#include "Window.hpp"
using namespace stellar;
using Clock = std::chrono::steady_clock;
void check(bool ok) {
  if (!ok)
    throw std::runtime_error("session validation");
}
void usage(const char* stage) {
  rusage r{};
  getrusage(RUSAGE_SELF, &r);
  std::cout << stage << " peak_KiB " << r.ru_maxrss << " major " << r.ru_majflt
            << " minor " << r.ru_minflt << "\n";
  std::ifstream file("/proc/self/io");
  std::string line;
  while (std::getline(file, line))
    if (line.starts_with("read_bytes") || line.starts_with("rchar"))
      std::cout << line << "\n";
}
int main(int argc, char** argv) {
  std::cout << std::unitbuf << std::setprecision(12);
  check(argc == 5 || argc == 7);
  auto request =
      stars::parse(YAML::LoadAllFromFile(argv[1]).at(1)["ScreenTiles"]);
  check(request.manifest == manifest_pin && request.payload == payload_pin &&
        !request.validate);
  stars::admit(request.budget, 2, 1);
  std::ifstream v(argv[2]), t(argv[3]);
  std::vector<Site> sites;
  Site s;
  int state, bought;
  size_t selected = 0;
  while (v >> s.id >> s.x >> s.y >> state >> bought >>
         s.prediction.direction[0] >> s.prediction.direction[1] >>
         s.prediction.direction[2]) {
    check(state == 0);
    s.prediction.state = State::valid;
    s.correction.reset();
    if (bought) {
      s.correction = s.prediction;
      ++selected;
    }
    sites.push_back(s);
  }
  std::vector<Cell> cells;
  Cell c;
  while (t >> c.id >> c.sites[0] >> c.sites[1] >> c.sites[2])
    cells.push_back(c);
  check(cells.size() == 30934 && sites.size() == 15488 && selected == 975);
  check(!request.hybrid);
  std::map<Id, Primary> beams;
  auto experiment = request;
  if (argc == 7) {
    experiment =
        stars::parse(YAML::LoadAllFromFile(argv[5]).at(1)["ScreenTiles"]);
    auto expected = request;
    expected.hybrid = true;
    check(experiment == expected);
    std::ifstream input(argv[6]);
    for (int y = 2046; y < 2094; ++y)
      for (int x = 3726; x < 3774; ++x) {
        Id id;
        check(bool(input >> id) && id == Id(y * 3840 + x));
        auto& b = beams[id];
        b.sky.state = State::valid;
        for (auto* vec : {&b.sky.direction, &b.launch, &b.axes[0], &b.axes[1],
                          &b.columns[0], &b.columns[1]})
          for (double& a : *vec)
            check(bool(input >> a));
        Settings settings{3840, 2160, 1920 * std::sqrt(3.), crop, stamps};
        check(inverse(settings, x, y, b, b.sky.direction).failure ==
              Failure::none);
      }
    check((input >> std::ws).eof());
  }
  usage("before");
  auto sky = stars::open_sky(request);
  std::weak_ptr<const Spatial> weak = sky;
  auto a = sky->startup();
  auto& z = a.input;
  std::cout << "owner " << sky.get() << " opens " << z.opens << " files "
            << z.files << " passes " << z.passes << " authenticated "
            << z.authentications << " builds " << a.builds << " rows " << z.rows
            << " bytes " << z.bytes << " metadata " << z.metadata_bytes
            << " storage " << a.resident_bytes << " load_s " << a.load_seconds
            << " index_s " << a.build_seconds << "\n";
  std::cout << "index_bytes " << a.index_bytes << " partitions " << a.partitions
            << " index_seconds " << a.index_seconds << "\n";
  usage("startup");
  check(z.opens == 1 && z.authentications == 1 && z.passes == 1 &&
        a.builds == size_t(request.tree_format == "InMemoryKDTree") &&
        z.rows == Spatial::rows && z.bytes == 960000000);
  std::ofstream table("calls.csv");
  table
      << "iteration,seconds,assembly_seconds,queries,nodes,examined,candidates,"
         "delivered,peak_hits,images,geometry,opens,bytes,rows,passes,auth\n";
  std::vector<Discovery> baseline;
  for (int j = 0; j < (argc == 7 ? 6 : 4); ++j) {
    size_t count = 0;
    std::optional<HybridBeam> hybrid;
    std::vector<Deposit> pairs;
    if (j >= 4) {
      pairs.reserve(1024);
      hybrid = HybridBeam{[&](Id id) { return beams.at(id); },
                          [&](const Deposit& d) {
                            check(pairs.size() < 1024);
                            pairs.push_back(d);
                          }};
    }
    std::vector<Image> images;
    images.reserve(1000);
    const auto start = Clock::now();
    auto window = stars::render_window(
        *sky, sites, cells,
        [&](const Image& im) {
          check(images.size() < 1000);
          images.push_back(im);
        },
        hybrid,
        [&](const Discovery& d) {
          if (j == 0) {
            check(baseline.size() < 1000);
            baseline.push_back(d);
          }
          const auto& a = baseline.at(count++);
          check(a.star.id == d.star.id &&
                a.star.direction == d.star.direction &&
                a.star.xyz == d.star.xyz && a.cell == d.cell && a.x == d.x &&
                a.y == d.y && a.parity == d.parity);
        });
    const auto render_end = Clock::now();
    auto& [r, q] = window.frame;
    check(count == baseline.size() && count == 26);
    if (j < 4) {
      for (auto m : r.mask)
        check(m == 0);
      check(std::abs(r.retained[1] - 12.8731313311) < 1.e-8);
    }
    check(window.inside == 13 && window.spill == 8 && r.images == 26 &&
          r.rejected[2] == 133);
    std::vector<Vector> xyz(1024);
    std::vector<unsigned> mask(1024, 255);
    if (j == 1 || j == 2 || j == 5) {
      stars::route(r, j == 2 || j == 5,
                   [&](size_t tile, size_t local, size_t global) {
                     auto b = stars::tiles[tile];
                     auto width = b.right - b.left;
                     const size_t k = (b.top - 2054 + local / width) * 32 +
                                      b.left - 3734 + local % width;
                     check(k == global && mask.at(k) == 255);
                     xyz[k] = r.pixels[k];
                     mask[k] = r.mask[k];
                   });
    } else {
      xyz = r.pixels;
      mask = r.mask;
    }
    double assemble =
        std::chrono::duration<double>(Clock::now() - render_end).count();
    double elapsed = std::chrono::duration<double>(render_end - start).count();
    table << std::setprecision(12) << j << "," << elapsed << "," << assemble
          << "," << q.queries << "," << q.visits << "," << q.examined << ","
          << q.candidates << "," << q.delivered << "," << q.high_water << ","
          << r.images << "," << r.rejected[2] << "," << q.opens << ","
          << q.bytes << "," << q.rows << "," << q.passes << ","
          << q.authentications << std::endl;
    std::ofstream raster("raster" + std::to_string(j)),
        list("images" + std::to_string(j)), all("all" + std::to_string(j));
    for (auto* f : {&raster, &list, &all})
      *f << std::setprecision(17);
    for (auto& im : images) {
      all << im.source << " " << im.cell << " " << im.x << " " << im.y << " "
          << im.parity << " " << im.mu;
      for (double x : im.flux)
        all << " " << x;
      all << "\n";
      if (im.x < 3730 || im.x >= 3770 || im.y < 2050 || im.y >= 2090)
        continue;
      list << im.source << " " << im.cell << " " << im.x - 3734 << " "
           << im.y - 2054 << " " << im.parity << " " << im.mu;
      for (double x : im.flux)
        list << " " << x;
      list << "\n";
    }
    for (size_t k = 0; k < 1024; ++k) {
      raster << mask[k];
      for (double x : xyz[k])
        raster << " " << x;
      raster << "\n";
    }
    if (j == 0) {
      for (auto [name, pixels] : {std::pair{"core.raster", &r.interior},
                                  std::pair{"spill.raster", &r.exterior}}) {
        std::ofstream out(name);
        out << std::setprecision(17);
        for (auto vec : *pixels) {
          for (auto x : vec)
            out << x << " ";
          out << "\n";
        }
      }
    }
    if (j >= 4) {
      std::ofstream data("pairs" + std::to_string(j));
      data << std::setprecision(17);
      for (auto& d : pairs) {
        data << d.pixel << " " << d.source << " " << d.cell << " "
             << d.transfer.dx << " " << d.transfer.dy << " " << d.transfer.mu
             << " " << d.weight << " " << d.residual;
        for (double a : d.xyz)
          data << " " << a;
        data << "\n";
      }
      if (j == 4) {
        experiment.directory = "HybridBeam";
        stars::publish(experiment, r, window.inside, window.spill, sites);
      }
    }
    if (j == 0 || j == 3) {
      auto deck = j == 0 ? request
                         : stars::parse(YAML::LoadAllFromFile(argv[4]).at(
                               1)["ScreenTiles"]);
      check(deck.manifest == request.manifest &&
            deck.payload == request.payload && deck.file == request.file &&
            deck.descriptor == request.descriptor &&
            deck.tree_format == request.tree_format &&
            deck.storage == (j == 0 ? "Retain" : "Regenerate"));
      deck.directory = deck.storage;
      auto publish_start = Clock::now();
      stars::publish(deck, r, window.inside, window.spill, sites);
      std::cout
          << "writer_s "
          << std::chrono::duration<double>(Clock::now() - publish_start).count()
          << "\n";
    }
    usage("frame");
  }
  sky.reset();
  check(weak.expired());
  usage("released");
}
