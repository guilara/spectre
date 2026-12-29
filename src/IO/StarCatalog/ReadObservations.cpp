// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "IO/StarCatalog/ReadObservations.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <boost/hash2/sha2.hpp>
#include <boost/json/src.hpp>
#include <charconv>
#include <cmath>
#include <fstream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string_view>
#include <type_traits>

namespace star_catalog {
namespace {
namespace json = boost::json;
namespace fs = std::filesystem;
constexpr uint64_t end_id = uint64_t{1} << 63;
constexpr size_t stride = 56;
constexpr size_t file_limit = 4 * 1024 * 1024;
static_assert(sizeof(double) == 8 and sizeof(float) == 4 and
              std::numeric_limits<float>::is_iec559);

void require(const bool valid, const char* message) {
  if (not valid) {
    throw std::runtime_error(message);
  }
}

std::string hash(const std::string_view data) {
  boost::hash2::sha2_256 state;
  state.update(data.data(), data.size());
  return boost::hash2::to_string(state.result());
}

std::string read_file(const fs::path& path) {
  require(fs::is_regular_file(fs::symlink_status(path)),
          "Missing or unsafe file");
  const auto size = fs::file_size(path);
  require(size <= file_limit, "Oversized artifact");
  std::string bytes(size, '\0');
  std::ifstream stream(path, std::ios::binary);
  require(stream.read(bytes.data(), static_cast<std::streamsize>(size)) and
              stream.peek() == std::char_traits<char>::eof(),
          "Short or changing artifact");
  return bytes;
}

// Python repr for the bounded domain of shell coordinates, epochs and
// magnitudes.
std::string number(const double x) {
  require(std::isfinite(x) and std::abs(x) <= 2017.5,
          "Unsupported metadata number");
  char buffer[64];
  const auto format = x != 0 and std::abs(x) < 1.e-4
                          ? std::chars_format::scientific
                          : std::chars_format::fixed;
  const auto result = std::to_chars(buffer, buffer + sizeof(buffer), x, format);
  require(result.ec == std::errc{}, "Number conversion");
  std::string text(buffer, result.ptr);
  if (text.find_first_of(".e") == std::string::npos) {
    text += ".0";
  }
  return text;
}

std::string canonical(const json::value& value) {
  if (value.is_double()) {
    return number(value.as_double());
  }
  if (value.is_array()) {
    std::string out = "[";
    for (const auto& element : value.as_array()) {
      if (out.size() > 1) {
        out += ',';
      }
      out += canonical(element);
    }
    return out + "]";
  }
  if (value.is_object()) {
    std::string out = "{";
    std::string previous;
    for (const auto& item : value.as_object()) {
      const std::string key(item.key());
      require(previous < key, "Unsorted metadata");
      previous = key;
      if (out.size() > 1) {
        out += ',';
      }
      out += json::serialize(item.key()) + ":" + canonical(item.value());
    }
    return out + "}";
  }
  return json::serialize(value);
}

json::object metadata(const std::string& bytes) {
  json::parse_options options;
  options.max_depth = 16;
  options.numbers = json::number_precision::precise;
  auto parsed = json::parse(bytes, {}, options);
  require(canonical(parsed) == bytes, "Noncanonical JSON");
  return std::move(parsed.as_object());
}

const char* schema() {
  return R"({"epoch":"J2017.5 TCB","family":"base-v1","fields":[)"
         R"(["source_id","long",""],["ra","double","deg"],)"
         R"(["dec","double","deg"],)"
         R"(["phot_g_mean_mag","float","mag"],)"
         R"(["phot_g_mean_flux","double","'electron'.s**-1"],)"
         R"(["phot_bp_mean_flux","double","'electron'.s**-1"],)"
         R"(["phot_rp_mean_flux","double","'electron'.s**-1"],)"
         R"(["g_photometry_origin","char",""],["colour_origin","char",""]],)"
         R"("frame":"ICRS","layout":"<qddfdddBBH","origins":[)"
         R"(["all_source_photometry","gaia_source_environment",)"
         R"("crowded_field_source",)"
         R"("vari_cepheid","vari_rrlyrae","vari_eclipsing_binary",)"
         R"("all_source_astrometry"],)"
         R"(["all_source_photometry","vari_cepheid","vari_rrlyrae"]],)"
         R"("release":"GaiaDR4","table":"gaiadr4.gaia_source"})";
}

template <class T>
T little(const std::string_view data, const size_t offset) {
  using Bits = std::conditional_t<
      sizeof(T) == 8, uint64_t,
      std::conditional_t<sizeof(T) == 4, uint32_t, uint16_t>>;
  Bits bits = 0;
  for (size_t i = 0; i < sizeof(T); ++i) {
    bits |= static_cast<Bits>(static_cast<unsigned char>(data.at(offset + i)))
            << (8 * i);
  }
  return std::bit_cast<T>(bits);
}

}  // namespace

Observation detail::decode_observation(const std::string_view data,
                                       const Cone footprint, const double low,
                                       const double high) {
  Observation row{little<int64_t>(data, 0),
                  {little<double>(data, 8), little<double>(data, 16)},
                  little<float>(data, 24),
                  {little<double>(data, 28), little<double>(data, 36),
                   little<double>(data, 44)},
                  static_cast<uint8_t>(data.at(52)),
                  static_cast<uint8_t>(data.at(53)),
                  little<uint16_t>(data, 54)};
  require((row.nulls & ~0x1f0) == 0 and std::isfinite(row.magnitude) and
              row.magnitude >= low and row.magnitude < high,
          "Invalid selection or mask");
  for (size_t i = 0; i < 3; ++i) {
    require((row.nulls & (16u << i)) != 0 ? std::isnan(row.flux[i])
                                          : std::isfinite(row.flux[i]),
            "Invalid rate");
  }
  require(((row.nulls & 128) != 0 ? row.g_origin == 0
                                  : row.g_origin >= 1 and row.g_origin <= 7) and
              ((row.nulls & 256) != 0
                   ? row.colour_origin == 0
                   : row.colour_origin >= 1 and row.colour_origin <= 3),
          "Invalid origin");
  // Only the acquisition check inherits the Python rim allowance.
  const Cone allowed{footprint.center,
                     std::min(180., footprint.radius + 1.e-10)};
  require(classify(row.position, allowed).membership == Membership::Inside,
          "Unverified acquisition position");
  return row;
}

namespace {
struct Partition {
  const fs::path& root;
  const json::object& control;
  const json::array& leaves;
  const std::string control_hash;
  const double low;
  const double high;
  Observations& output;
  const json::array* stripe;
  size_t visited = 0;
  size_t nodes = 0;
  std::string combined{};

  std::string query(uint64_t start, uint64_t stop) const;
  void visit(uint64_t start, uint64_t stop, size_t begin, size_t end);
};

std::string Partition::query(const uint64_t start, const uint64_t stop) const {
  const auto c = output.footprint;
  std::string text =
      "SELECT source_id,ra,dec,phot_g_mean_mag,phot_g_mean_flux,"
      "phot_bp_mean_flux,phot_rp_mean_flux,g_photometry_origin,colour_origin "
      "FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
      "CIRCLE('ICRS'," +
      number(c.center.ra) + "," + number(c.center.dec) + "," +
      number(c.radius) + ")) AND phot_g_mean_mag < " + number(high) +
      " AND source_id >= " + std::to_string(start);
  if (stop != end_id) {
    text += " AND source_id < " + std::to_string(stop);
  }
  if (std::isfinite(low)) {
    text += " AND phot_g_mean_mag >= " + number(low);
  }
  if (stripe != nullptr) {
    text += " AND ra >= " + number(stripe->at(0).as_double()) + " AND ra < " +
            number(stripe->at(1).as_double()) + " ORDER BY source_id";
  }
  return text;
}

void Partition::visit(const uint64_t start, const uint64_t stop,
                      const size_t begin, const size_t end) {
  require(++nodes <= 255 and begin <= end, "Partition bound");
  const auto& ids = control.at("ids").as_array();
  const json::object descriptor{{"control", control_hash},
                                {"first", std::to_string(start)},
                                {"query", query(start, stop)},
                                {"stop", std::to_string(stop)}};
  const auto bytes = canonical(descriptor);
  const auto key = hash(bytes);
  const auto split = root / (key + ".split");
  const auto rows = root / (key + ".rows");
  const auto seal = root / (key + ".json");
  if (fs::exists(fs::symlink_status(split))) {
    require(end - begin >= 2 and read_file(split) == bytes and
                not fs::exists(fs::symlink_status(rows)) and
                not fs::exists(fs::symlink_status(seal)),
            "Bad split");
    const size_t mid = (begin + end) / 2;
    const uint64_t pivot = std::stoull(std::string(ids.at(mid).as_string()));
    require(start < pivot and pivot < stop, "Bad pivot");
    visit(start, pivot, begin, mid);
    visit(pivot, stop, mid, end);
    return;
  }
  const auto& leaf = leaves.at(visited++).as_object();
  require(leaf.size() == 2 and
              std::string(leaf.at("key").as_string()) == key and
              end - begin < 4096,
          "Invalid leaf key or count");
  const auto data = read_file(rows);
  require(data.size() == (end - begin) * stride, "Incorrect row length");
  // Build the seal in lexical key order.
  const json::object meta{{"control", control_hash},
                          {"first", descriptor.at("first")},
                          {"query", descriptor.at("query")},
                          {"rows", end - begin},
                          {"sha256", hash(data)},
                          {"stop", descriptor.at("stop")}};
  const auto encoded = canonical(meta);
  require(read_file(seal) == encoded and
              std::string(leaf.at("receipt").as_string()) == hash(encoded),
          "Invalid leaf seal");
  for (size_t i = begin; i < end; ++i) {
    const auto raw =
        std::string_view(data).substr((i - begin) * stride, stride);
    const auto row =
        detail::decode_observation(raw, output.footprint, low, high);
    const auto id = std::to_string(row.source_id);
    require(
        row.source_id >= 0 and static_cast<uint64_t>(row.source_id) >= start and
            static_cast<uint64_t>(row.source_id) < stop and
            std::string(ids.at(i).as_string()) == id and
            std::string(control.at("rows").as_object().at(id).as_string()) ==
                hash(raw) and
            (i == 0 or row.source_id > output.rows.back().source_id),
        "Wrong ID or row digest");
    require(
        stripe == nullptr or (row.position.ra >= stripe->at(0).as_double() and
                              row.position.ra < stripe->at(1).as_double()),
        "Wrong receipt stripe");
    output.rows.push_back(row);
  }
  combined += data;
}
}  // namespace

Observations read_observations(const fs::path& receipt, const fs::path& cache,
                               const std::string& expected_sha256) {
  require(fs::canonical(cache) == fs::absolute(cache).lexically_normal() and
              fs::is_directory(cache),
          "Unsafe cache root");
  const auto bytes = read_file(receipt);
  require(hash(bytes) == expected_sha256, "Receipt digest mismatch");
  const auto info = metadata(bytes);
  const auto& shells = info.at("shells").as_array();
  const auto count = info.at("count").as_int64();
  const bool local = info.at("version").as_int64() == 2 and
                     info.at("scope") == "esa-local-delivery";
  require(info.size() == 6 and
              (local or (info.at("version").as_int64() == 1 and
                         info.at("scope") == "base-observations")) and
              not shells.empty() and shells.size() <= 32 and count >= 0 and
              count <= static_cast<int64_t>(max_rows),
          "Unsupported receipt");
  Observations result{};
  result.revision = std::string(info.at("revision").as_string());
  require(not result.revision.empty() and result.revision.size() <= 128 and
              result.revision.find_first_not_of(
                  "0123456789abcdefghijklmnopqrstuvwxyz"
                  "ABCDEFGHIJKLMNOPQRSTUVWXYZ_.-") == std::string::npos,
          "Unsupported revision");
  if (local) {
    require(result.revision.starts_with("esa-local-") and
                result.revision.size() == 74 and
                result.revision.find_first_not_of("0123456789abcdef", 10) ==
                    std::string::npos,
            "Missing local evidence pin");
  }
  json::array plan;
  double low = -std::numeric_limits<double>::infinity();
  for (const auto& value : shells) {
    const auto& item = value.as_object();
    const auto& shell = item.at("shell").as_object();
    const auto& cone = shell.at("cone").as_array();
    const auto& limits = shell.at("magnitudes").as_array();
    require(item.size() == 3 and shell.size() == (local ? 4 : 3) and
                cone.size() == 3 and limits.size() == 2 and
                canonical(shell.at("schema")) == schema(),
            "Wrong schema");
    const double high = limits.at(1).as_double();
    require(high > -100 and high < 100 and low < high and
                (plan.empty()
                     ? limits.at(0).is_null()
                     : canonical(limits.at(0)) == number(low) and
                           canonical(cone) ==
                               canonical(plan.front().as_object().at("cone"))),
            "Discontinuous coverage");
    result.footprint = {{cone.at(0).as_double(), cone.at(1).as_double()},
                        cone.at(2).as_double()};
    validate(result.footprint);
    require(result.footprint.radius > 0, "Empty acquisition radius");
    const auto* stripe = local ? &shell.at("stripe").as_array() : nullptr;
    if (local) {
      require(stripe->size() == 2 and stripe->at(0).as_double() >= 0 and
                  stripe->at(0).as_double() < stripe->at(1).as_double() and
                  stripe->at(1).as_double() <= 360 and
                  (plan.empty() or
                   canonical(*stripe) ==
                       canonical(plan.front().as_object().at("stripe"))),
              "Invalid receipt stripe");
    }
    plan.emplace_back(shell);
    const auto name =
        hash(canonical(json::array{result.revision, shell, "control"}));
    const auto body = read_file(cache / (name + ".control"));
    const auto digest = hash(body);
    require(std::string(item.at("control").as_string()) == digest,
            "Control digest mismatch");
    const auto control = metadata(body);
    const auto n = control.at("ids").as_array().size();
    const auto& leaves = item.at("leaves").as_array();
    require(control.size() == 7 and
                std::string(control.at("revision").as_string()) ==
                    result.revision and
                canonical(control.at("shell")) == canonical(shell) and
                control.at("count").as_int64() == static_cast<int64_t>(n) and
                control.at("rows").as_object().size() == n and
                n <= max_rows - result.rows.size() and
                canonical(control.at("epochs")) ==
                    (n == 0 ? "[null,null]" : "[2017.5,2017.5]") and
                leaves.size() <= 128,
            "Incompatible control");
    Partition tree{cache, control, leaves, digest, low, high, result, stripe};
    tree.visit(0, end_id, 0, n);
    require(tree.visited == leaves.size() and
                hash(tree.combined) ==
                    std::string(control.at("sha256").as_string()),
            "Incomplete shell");
    result.shell_counts.push_back(n);
    result.exclusive_limits.push_back(high);
    low = high;
  }
  require(receipt.filename() == hash(canonical(plan)) + ".json" and
              result.rows.size() == static_cast<size_t>(count),
          "Wrong plan or total");
  std::set<int64_t> ids;
  for (const auto& row : result.rows) {
    require(ids.insert(row.source_id).second, "Repeated ID across shells");
  }
  json::array sorted;
  for (const auto id : ids) {
    sorted.emplace_back(std::to_string(id));
  }
  require(std::string(info.at("ids").as_string()) == hash(canonical(sorted)),
          "Population digest mismatch");
  return result;
}
}  // namespace star_catalog
