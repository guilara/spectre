// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/Pages.hpp"

#include <algorithm>
#include <boost/json.hpp>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <stdexcept>

#include "IO/StarCatalog/CatalogIo.hpp"

namespace star_catalog {
namespace {
namespace json = boost::json;
namespace fs = std::filesystem;
using detail::canonical;
using detail::hash;
using detail::little;
using detail::metadata;
using detail::read_file;

void require(const bool ok) {
  if (not ok) {
    throw std::runtime_error("Invalid offline rank evidence");
  }
}

constexpr size_t envelope = 1 << 20;
constexpr size_t stride = 56;
constexpr size_t limit = 2000;
constexpr char schema_pin[] =
    "f0a6635f3ad6c457915990ccb2ee7e3c2011bb6fb074f3446dca03969c39253e";

void journal(const fs::path& cache, const json::object& root) {
  const auto bytes = read_file(cache / "journal.json");
  require(std::string(root.at("journal").as_string()) == hash(bytes));
  const auto record = metadata(bytes);
  const auto& state = record.at("state").as_object();
  const auto& ops = state.at("operations").as_object();
  const auto& responses = ops.at("responses").as_object();
  const auto& attempts = ops.at("attempts").as_array();
  const auto& pages = root.at("pages").as_array();
  const auto& config = root.at("config").as_array();
  const auto& shells = ops.at("shells").as_array();
  const auto& limits = config.at(1).as_array();
  require(shells.size() == limits.size() and shells.size() <= 32 and
          state.at("metadata").as_int64() == 0 and
          read_file(cache / "esa.started") == canonical(ops.at("family")));
  for (size_t i = 0; i < shells.size(); ++i) {
    const auto& shell = shells.at(i).as_object();
    const auto& bounds = shell.at("magnitudes").as_array();
    require(shell.size() == 3 and bounds.size() == 2 and
            canonical(shell.at("cone")) == canonical(config.at(0)) and
            canonical(bounds.at(1)) == canonical(limits.at(i)) and
            (i == 0
                 ? bounds.at(0).is_null()
                 : canonical(bounds.at(0)) == canonical(limits.at(i - 1))) and
            hash(canonical(shell.at("schema"))) == schema_pin);
  }
  require(std::string(record.at("sha256").as_string()) ==
              hash(canonical(state)) and
          state.at("version") == 1 and state.at("active").is_null() and
          ops.at("blocked").is_null() and
          canonical(ops.at("rank")) == canonical(root.at("config")) and
          attempts.size() <= 24 and responses.size() == pages.size());
  size_t index = 0;
  size_t cost = 0;
  bool rejected = false;
  const double start = ops.at("start").to_number<double>();
  double ready = start;
  for (const auto& value : attempts) {
    const auto& attempt = value.as_object();
    const auto& page = pages.at(index).as_array();
    const auto key = hash(std::string(page.at(7).as_string()));
    const double time = attempt.at("time").to_number<double>();
    require(time >= ready and time < start + 900 and
            std::string(attempt.at("key").as_string()) == key and
            attempt.at("query") == page.at(7));
    ready = time;
    const auto code = attempt.at("status").as_int64();
    size_t charge = envelope;
    if (code == 200) {
      const auto wire = read_file(cache / (key + ".vot"));
      require(wire.size() < envelope and
              std::string(page.at(6).as_string()) == hash(wire) and
              responses.at(key) == page.at(6));
      charge = wire.size();
      ++index;
    } else {
      require(not rejected and (code == 429 or code == 503));
      rejected = true;
      ready = ops.at("ready").to_number<double>();
      require(ready >= time + 5);
    }
    require(attempt.at("charge") == charge);
    cost += charge;
  }
  require(index == pages.size() and cost <= 16 * envelope and
          state.at("wire") == cost and state.at("decoded") == cost);
}

struct Record {
  std::string bytes;
  size_t page;
  size_t offset;
};

struct Shell {
  std::string clause;
  double low;
  double high;
  size_t count;
  int64_t first;
  int64_t last;
  std::vector<Record> ids{};
  std::vector<Record> rows{};
};

struct Inventory {
  const fs::path& cache;
  const json::array& pages;
  const int64_t top;
  size_t next = 0;

  std::string load(const char* kind, int64_t index, int64_t after, int64_t size,
                   const std::string& query, bool& overflow) {
    const auto& entry = pages.at(next).as_array();
    require(entry.size() == 8 and entry.at(0) == kind and
            entry.at(1).as_int64() == index and
            entry.at(2).as_int64() == after and entry.at(3).as_int64() == size);
    if (index < 0) {
      // Pinned TAP_SCHEMA projection for the ten DR4 columns.
      require(
          hash(std::string(entry.at(7).as_string())) ==
          "7009ae54b02d614d9b615a3b813c0b6ddbb84dae87075764c5ef09d9c56fb5cf");
    } else {
      require(std::string(entry.at(7).as_string()) == query);
    }
    const auto data = read_file(cache / (std::to_string(next++) + ".page"));
    overflow = entry.at(4) == "OVERFLOW";
    require((overflow ? size > 1 and data.empty() : entry.at(4) == "OK") and
            std::string(entry.at(5).as_string()) == hash(data));
    return data;
  }

  std::vector<Record> stream(const Shell& shell, const int64_t index,
                             const bool ids) {
    const std::string columns =
        ids ? "source_id,ra"
            : "source_id,ra,dec,phot_g_mean_mag,phot_g_mean_flux,"
              "phot_bp_mean_flux,"
              "phot_rp_mean_flux,g_photometry_origin,colour_origin";
    const size_t width = ids ? 16 : stride;
    int64_t after = -1;
    int64_t size = top;
    std::vector<Record> result;
    while (true) {
      const auto query =
          "SELECT TOP " + std::to_string(size) + " " + columns + shell.clause +
          (after < 0 ? "" : " AND source_id > " + std::to_string(after)) +
          " ORDER BY source_id";
      bool overflow = false;
      const auto data =
          load(ids ? "ids" : "rows", index, after, size, query, overflow);
      if (overflow) {
        size /= 2;
        continue;
      }
      require(data.size() % width == 0 and
              data.size() / width <= static_cast<size_t>(size));
      for (size_t i = 0; i < data.size(); i += width) {
        const auto id = little<int64_t>(data, i);
        require(after < id and result.size() < shell.count);
        after = id;
        result.push_back({data.substr(i, width), next - 1, i / width});
      }
      if (data.size() / width < static_cast<size_t>(size)) {
        break;
      }
    }
    require(result.size() == shell.count);
    if (not result.empty()) {
      require(little<int64_t>(result.front().bytes, 0) == shell.first and
              after == shell.last);
    }
    return result;
  }
};

std::vector<Shell> controls(Inventory& inventory, const json::array& config) {
  bool overflow = false;
  // Canonical Gaia.SCHEMA for base-v1, including units and dictionaries.
  require(hash(inventory.load("schema", -1, -1, 0, "", overflow)) ==
          schema_pin);
  const auto& cone = config.at(0).as_array();
  const auto& limits = config.at(1).as_array();
  require(not limits.empty() and limits.size() <= 32);
  std::vector<Shell> shells;
  int64_t total = 0;
  double low = -std::numeric_limits<double>::infinity();
  for (const auto& high : limits) {
    require(high.as_double() > -100. and high.as_double() < 100. and
            high.as_double() > low);
    auto clause =
        " FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
        "CIRCLE('ICRS'," +
        canonical(cone.at(0)) + "," + canonical(cone.at(1)) + "," +
        canonical(cone.at(2)) + ")) AND phot_g_mean_mag < " + canonical(high) +
        " AND source_id >= 0";
    if (not shells.empty()) {
      clause +=
          " AND phot_g_mean_mag >= " + canonical(limits.at(shells.size() - 1));
    }
    const auto query =
        "SELECT COUNT(*) AS n,COUNT(ref_epoch) AS ne,MIN(ref_epoch) AS emin,"
        "MAX(ref_epoch) AS emax,MIN(source_id) AS imin,MAX(source_id) AS imax" +
        clause;
    const auto body = metadata(inventory.load(
        "count", static_cast<int64_t>(shells.size()), -1, 0, query, overflow));
    const auto& v = body.at("values").as_array();
    const auto n = v.at(0).as_int64();
    require(body.size() == 1 and v.size() == 6 and n >= 0 and
            n <= 2000 - total and v.at(1).as_int64() == n);
    total += n;
    if (n == 0) {
      for (size_t j = 2; j < 6; ++j) {
        require(v.at(j).is_null());
      }
    } else {
      require(v.at(2).as_double() == 2017.5 and
              v.at(3).as_double() == 2017.5 and v.at(4).as_int64() >= 0 and
              v.at(4).as_int64() <= v.at(5).as_int64());
    }
    shells.push_back({clause, low, high.as_double(), static_cast<size_t>(n),
                      n ? v.at(4).as_int64() : -1,
                      n ? v.at(5).as_int64() : -1});
    low = high.as_double();
  }
  return shells;
}

std::vector<double> boundaries(const std::vector<Shell>& shells,
                               const size_t capacity) {
  std::set<int64_t> seen;
  std::vector<double> angles;
  for (const auto& shell : shells) {
    for (const auto& id : shell.ids) {
      const auto ra = little<double>(id.bytes, 8);
      require(ra >= 0 and ra < 360 and
              seen.insert(little<int64_t>(id.bytes, 0)).second);
      angles.push_back(ra);
    }
  }
  std::sort(angles.begin(), angles.end());
  std::vector<double> edges{0.};
  for (size_t i = 0; i + capacity < angles.size();) {
    size_t j = i + capacity;
    while (j > i and angles[j - 1] == angles[j]) {
      --j;
    }
    require(j > i and edges.size() < 1024);
    edges.push_back(angles[j]);
    i = j;
  }
  edges.push_back(360.);
  return edges;
}

void leaf(const json::array& leaves, size_t& next,
          const std::vector<const Record*>& rows, const size_t begin,
          const size_t end) {
  if (end - begin > 512) {
    const auto mid = begin + (end - begin) / 2;
    leaf(leaves, next, rows, begin, mid);
    leaf(leaves, next, rows, mid, end);
    return;
  }
  const auto& item = leaves.at(next++).as_array();
  const auto& refs = item.at(1).as_array();
  require(item.size() == 2 and refs.size() == end - begin);
  std::string bytes;
  for (size_t i = begin; i < end; ++i) {
    const auto& ref = refs.at(i - begin).as_array();
    const auto& row = *rows.at(i);
    require(ref.size() == 2 and
            ref.at(0).as_int64() == static_cast<int64_t>(row.page) and
            ref.at(1).as_int64() == static_cast<int64_t>(row.offset));
    bytes += row.bytes;
  }
  require(std::string(item.at(0).as_string()) == hash(bytes));
}

void units(const json::array& list, const std::vector<double>& edges,
           const std::vector<Shell>& shells) {
  require(list.size() + 1 == edges.size());
  for (size_t u = 0; u < list.size(); ++u) {
    const auto& unit = list.at(u).as_array();
    const auto& cells = unit.at(2).as_array();
    require(unit.size() == 3 and cells.size() == shells.size() and
            unit.at(0).as_double() == edges[u] and
            unit.at(1).as_double() == edges[u + 1]);
    for (size_t j = 0; j < shells.size(); ++j) {
      std::vector<const Record*> selected;
      for (const auto& row : shells[j].rows) {
        const double ra = little<double>(row.bytes, 8);
        if (ra >= edges[u] and ra < edges[u + 1]) {
          selected.push_back(&row);
        }
      }
      const auto& leaves = cells.at(j).as_array();
      size_t next = 0;
      leaf(leaves, next, selected, 0, selected.size());
      require(next == leaves.size() and next <= 128);
    }
  }
}
}  // namespace

std::vector<Observation> read_local_pages(const fs::path& cache,
                                          const std::string& root_sha256) {
  require(fs::canonical(cache) == fs::absolute(cache).lexically_normal());
  const auto bytes = read_file(cache / "rank.json");
  require(hash(bytes) == root_sha256);
  const auto root = metadata(bytes);
  require(root.size() == 7 and root.at("version").as_int64() == 3 and
          root.at("scope") == "offline-local-rank");
  const auto& config = root.at("config").as_array();
  const auto& c = config.at(0).as_array();
  const auto top = config.at(2).as_int64();
  const auto capacity = config.at(3).as_int64();
  require(config.size() == 4 and c.size() == 3 and top > 0 and
          top <= static_cast<int64_t>(limit) and capacity > 0 and
          capacity <= static_cast<int64_t>(max_rows));
  const Cone cone{{c.at(0).as_double(), c.at(1).as_double()},
                  c.at(2).as_double()};
  validate(cone);
  require(cone.radius > 0);
  Inventory inventory{cache, root.at("pages").as_array(), top};
  journal(cache, root);
  auto shells = controls(inventory, config);
  for (size_t j = 0; j < shells.size(); ++j) {
    shells[j].ids = inventory.stream(shells[j], static_cast<int64_t>(j), true);
  }
  const auto edges = boundaries(shells, static_cast<size_t>(capacity));
  std::vector<Observation> rows;
  for (size_t j = 0; j < shells.size(); ++j) {
    auto& shell = shells[j];
    shell.rows = inventory.stream(shell, static_cast<int64_t>(j), false);
    for (size_t i = 0; i < shell.count; ++i) {
      const auto& row = shell.rows[i].bytes;
      require(row.starts_with(shell.ids[i].bytes));
      rows.push_back(
          detail::decode_observation(row, cone, shell.low, shell.high));
    }
  }
  require(inventory.next == inventory.pages.size() and
          root.at("count").as_int64() == static_cast<int64_t>(rows.size()));
  units(root.at("units").as_array(), edges, shells);
  std::sort(rows.begin(), rows.end(),
            [](const Observation& a, const Observation& b) {
              return a.source_id < b.source_id;
            });
  return rows;
}
}  // namespace star_catalog
