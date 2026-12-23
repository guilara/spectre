// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/BeamRequest.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <hdf5.h>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "IO/H5/CheckH5.hpp"
#include "IO/H5/Helpers.hpp"
#include "IO/H5/Type.hpp"
#include "IO/H5/Wrappers.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBatch.hpp"
#include "ParallelAlgorithms/RayTracer/TraceBeams.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/FileSystem.hpp"
#include "Utilities/Gsl.hpp"

namespace ray_tracing {

namespace {
const std::string request_schema = "SpECTRE RayTracer beam request";
const std::string request_group = "BeamRequest";
const std::string identity_columns = "RayIndex,SampleId,OffsetRight,OffsetDown";
// The portable request interval excludes the endpoint itself.
constexpr double max_exact_index = 9007199254740992.0;

bool key_less(const BeamIdentity& lhs, const BeamIdentity& rhs) {
  return lhs[0] < rhs[0] or (lhs[0] == rhs[0] and lhs[1] < rhs[1]);
}

bool same_key(const BeamIdentity& lhs, const BeamIdentity& rhs) {
  return lhs[0] == rhs[0] and lhs[1] == rhs[1];
}

bool is_index(const double value) {
  return std::isfinite(value) and value >= 0.0 and value < max_exact_index and
         value <= static_cast<double>(std::numeric_limits<size_t>::max()) and
         std::floor(value) == value;
}

size_t to_index(const double value, const std::string& name,
                const std::string& file_name) {
  if (not is_index(value)) {
    ERROR("The entry '" << name << "' of '" << file_name << "' is " << value
                        << ", which isn't an index below 2^53.");
  }
  return static_cast<size_t>(value);
}

std::string identity_text(const BeamIdentity& identity) {
  std::ostringstream stream{};
  stream << "(RayIndex " << identity[0] << ", SampleId " << identity[1]
         << ", offsets " << identity[2] << ", " << identity[3] << ")";
  return stream.str();
}

// Entries of a canonical cache key that differ, one per line
std::string cache_key_differences(const std::string& expected,
                                  const std::string& actual) {
  const auto entries = [](const std::string& key) {
    std::map<std::string, std::string> result{};
    std::istringstream stream{key};
    std::string line{};
    while (std::getline(stream, line)) {
      const size_t separator = line.find('=');
      result[line.substr(0, separator)] =
          separator == std::string::npos ? "" : line.substr(separator + 1);
    }
    return result;
  };
  const auto expected_entries = entries(expected);
  const auto actual_entries = entries(actual);
  std::set<std::string> names{};
  for (const auto& [name, value] : expected_entries) {
    names.insert(name);
  }
  for (const auto& [name, value] : actual_entries) {
    names.insert(name);
  }
  std::string result{};
  for (const auto& name : names) {
    const auto lhs = expected_entries.find(name);
    const auto rhs = actual_entries.find(name);
    const std::string lhs_value =
        lhs == expected_entries.end() ? "<missing>" : lhs->second;
    const std::string rhs_value =
        rhs == actual_entries.end() ? "<missing>" : rhs->second;
    if (lhs_value != rhs_value) {
      result += "  " + name + ": expected '" + lhs_value + "', actual '" +
                rhs_value + "'\n";
    }
  }
  return result;
}

// Read a float64 dataset of rank 1 (num_columns == 0) or rank 2
std::vector<double> read_dataset(const hid_t location_id,
                                 const std::string& name,
                                 const size_t num_columns,
                                 const gsl::not_null<size_t*> num_rows) {
  const hid_t dataset_id =
      H5Dopen2(location_id, name.c_str(), h5::h5p_default());
  CHECK_H5(dataset_id, "Failed to open dataset '" << name << "'");
  const hid_t datatype = H5Dget_type(dataset_id);
  CHECK_H5(datatype, "Cannot inspect " << name);
  const bool binary64 = H5Tget_class(datatype) == H5T_FLOAT and
                        H5Tget_size(datatype) == sizeof(double);
  CHECK_H5(H5Tclose(datatype), "Cannot close datatype");
  if (not binary64) {
    ERROR("Expected float64 dataset " << name);
  }
  const hid_t space_id = H5Dget_space(dataset_id);
  CHECK_H5(space_id, "Failed to get the dataspace of '" << name << "'");
  const int rank = H5Sget_simple_extent_ndims(space_id);
  const int expected_rank = num_columns == 0 ? 1 : 2;
  if (rank != expected_rank) {
    ERROR("The dataset '" << name << "' has rank " << rank << ", expected "
                          << expected_rank << ".");
  }
  std::array<hsize_t, 2> dims{{0, 1}};
  CHECK_H5(H5Sget_simple_extent_dims(space_id, dims.data(), nullptr),
           "Failed to get the dimensions of '" << name << "'");
  CHECK_H5(H5Sclose(space_id), "Failed to close dataspace");
  if (num_columns != 0 and dims[1] != num_columns) {
    ERROR("The dataset '" << name << "' has " << dims[1]
                          << " columns, expected " << num_columns << ".");
  }
  const size_t num_columns_read = num_columns == 0 ? 1 : num_columns;
  if (dims[0] > std::vector<double>{}.max_size() / num_columns_read) {
    ERROR("Dataset " << name << " exceeds the host allocation range.");
  }
  std::vector<double> data(static_cast<size_t>(dims[0]) * num_columns_read);
  if (not data.empty()) {
    CHECK_H5(H5Dread(dataset_id, h5::h5_type<double>(), h5::h5s_all(),
                     h5::h5s_all(), h5::h5p_default(), data.data()),
             "Failed to read dataset '" << name << "'");
  }
  CHECK_H5(H5Dclose(dataset_id), "Failed to close dataset '" << name << "'");
  *num_rows = static_cast<size_t>(dims[0]);
  return data;
}

void write_dataset(const hid_t location_id, const std::string& name,
                   const std::vector<double>& data, const size_t num_columns) {
  static_assert(std::numeric_limits<hsize_t>::digits >=
                std::numeric_limits<size_t>::digits);
  const size_t num_columns_written = num_columns == 0 ? 1 : num_columns;
  const std::array<hsize_t, 2> dims{
      {static_cast<hsize_t>(data.size() / num_columns_written),
       static_cast<hsize_t>(num_columns_written)}};
  const hid_t space_id =
      H5Screate_simple(num_columns == 0 ? 1 : 2, dims.data(), nullptr);
  CHECK_H5(space_id, "Failed to create the dataspace of '" << name << "'");
  const hid_t dataset_id =
      H5Dcreate2(location_id, name.c_str(), h5::h5_type<double>(), space_id,
                 h5::h5p_default(), h5::h5p_default(), h5::h5p_default());
  CHECK_H5(dataset_id, "Failed to create dataset '" << name << "'");
  if (not data.empty()) {
    CHECK_H5(H5Dwrite(dataset_id, h5::h5_type<double>(), h5::h5s_all(),
                      h5::h5s_all(), h5::h5p_default(), data.data()),
             "Failed to write dataset '" << name << "'");
  }
  if (num_columns == 4) {
    h5::write_to_attribute(dataset_id, "Columns", identity_columns);
  }
  CHECK_H5(H5Dclose(dataset_id), "Failed to close dataset '" << name << "'");
  CHECK_H5(H5Sclose(space_id), "Failed to close dataspace");
}

std::vector<double> flatten(const std::vector<BeamIdentity>& identities) {
  std::vector<double> result{};
  result.reserve(4 * identities.size());
  for (const auto& identity : identities) {
    result.insert(result.end(), identity.begin(), identity.end());
  }
  return result;
}

std::vector<BeamIdentity> unflatten(const std::vector<double>& data) {
  std::vector<BeamIdentity> result(data.size() / 4);
  for (size_t row = 0; row < result.size(); ++row) {
    for (size_t column = 0; column < 4; ++column) {
      gsl::at(result[row], column) = data[4 * row + column];
    }
  }
  return result;
}

void check_identities(const std::vector<BeamIdentity>& identities,
                      const std::string& name, const std::string& file_name) {
  for (size_t row = 0; row < identities.size(); ++row) {
    const auto& identity = identities[row];
    if (not(is_index(identity[0]) and is_index(identity[1]) and
            std::isfinite(identity[2]) and std::isfinite(identity[3]))) {
      ERROR("Row " << row << " of the " << name << " in '" << file_name
                   << "' is invalid: " << identity_text(identity) << ".");
    }
    if (row > 0 and not key_less(identities[row - 1], identity)) {
      ERROR("The " << name << " in '" << file_name
                   << "' aren't sorted by unique keys at row " << row << ": "
                   << identity_text(identity) << ".");
    }
  }
}
}  // namespace

void write_beam_request(const std::string& file_name,
                        const BeamRequest& request) {
  if (file_system::check_if_file_exists(file_name)) {
    ERROR("The request file '" << file_name << "' already exists.");
  }
  using RayTracer_detail::table_index;
  table_index(request.frame, "Frame");
  table_index(request.batch, "Batch");
  table_index(request.samples.size(), "NumRequests");
  table_index(request.baseline.size(), "NumBaselineRows");
  table_index(request.eligible_parents.size(), "NumEligibleParents");
  table_index(request.num_escaped_parents, "NumEscapedParents");
  table_index(request.num_captured_parents, "NumCapturedParents");
  table_index(request.subdivision_factor, "SubdivisionFactor");
  for (const auto parent : request.eligible_parents) {
    table_index(parent, "EligibleParents");
  }
  for (const auto batch : request.baseline_batches) {
    table_index(batch, "BaselineBatches");
    if (batch == request.batch) {
      ERROR("The request reuses baseline batch " << batch);
    }
  }
  std::vector<BeamIdentity> requests{};
  requests.reserve(request.samples.size());
  for (const auto& sample : request.samples) {
    if (not sample.sample_id.has_value()) {
      ERROR("Every requested sample needs a sample ID.");
    }
    requests.push_back(
        {{RayTracer_detail::table_index(sample.ray_index, "RayIndex"),
          RayTracer_detail::table_index(sample.sample_id.value(), "SampleId"),
          sample.pixel_offset[0], sample.pixel_offset[1]}});
  }
  std::sort(requests.begin(), requests.end(), key_less);
  check_identities(requests, "requests", file_name);
  check_identities(request.baseline, "baseline identities", file_name);

  for (const auto& row : requests) {
    if (std::binary_search(request.baseline.begin(), request.baseline.end(),
                           row, key_less)) {
      ERROR("Request already in baseline: " << identity_text(row));
    }
  }
  const hid_t file_id = H5Fcreate(file_name.c_str(), h5::h5f_acc_trunc(),
                                  h5::h5p_default(), h5::h5p_default());
  CHECK_H5(file_id, "Failed to create file '" << file_name << "'");
  const hid_t group_id =
      H5Gcreate2(file_id, request_group.c_str(), h5::h5p_default(),
                 h5::h5p_default(), h5::h5p_default());
  CHECK_H5(group_id, "Failed to create group '" << request_group << "'");
  h5::write_to_attribute(group_id, "RequestSchema", request_schema);
  h5::write_to_attribute(group_id, "CacheKey", request.cache_key);
  h5::write_to_attribute(group_id, "Fingerprint", request.fingerprint);
  h5::write_to_attribute(group_id, "BaselineDigest", request.baseline_digest);
  h5::write_to_attribute(group_id, "RequestDigest", request.request_digest);
  h5::write_to_attribute(group_id, "Rule", request.rule);
  const std::vector<std::pair<std::string, double>> numbers{
      {"RequestVersion", static_cast<double>(beam_request_version)},
      {"Frame", static_cast<double>(request.frame)},
      {"Batch", static_cast<double>(request.batch)},
      {"NumRequests", static_cast<double>(requests.size())},
      {"NumBaselineRows", static_cast<double>(request.baseline.size())},
      {"NumEligibleParents",
       static_cast<double>(request.eligible_parents.size())},
      {"NumEscapedParents", static_cast<double>(request.num_escaped_parents)},
      {"NumCapturedParents", static_cast<double>(request.num_captured_parents)},
      {"SubdivisionFactor", static_cast<double>(request.subdivision_factor)},
      {"FilterRadius", request.filter_radius}};
  for (const auto& [name, value] : numbers) {
    h5::write_to_attribute(group_id, name, value);
  }
  write_dataset(group_id, "Requests", flatten(requests), 4);
  write_dataset(group_id, "Baseline", flatten(request.baseline), 4);
  std::vector<double> parents(request.eligible_parents.begin(),
                              request.eligible_parents.end());
  write_dataset(group_id, "EligibleParents", parents, 0);
  std::vector<double> batches(request.baseline_batches.begin(),
                              request.baseline_batches.end());
  write_dataset(group_id, "BaselineBatches", batches, 0);
  CHECK_H5(H5Gclose(group_id), "Failed to close group");
  CHECK_H5(H5Fclose(file_id), "Failed to close file '" << file_name << "'");
}

BeamRequest read_beam_request(const std::string& file_name) {
  if (not file_system::check_if_file_exists(file_name)) {
    ERROR("The request file '" << file_name << "' doesn't exist.");
  }
  const hid_t file_id =
      H5Fopen(file_name.c_str(), h5::h5f_acc_rdonly(), h5::h5p_default());
  CHECK_H5(file_id, "Failed to open file '" << file_name << "'");
  if (H5Lexists(file_id, request_group.c_str(), h5::h5p_default()) <= 0) {
    ERROR("'" << file_name << "' is not a beam request file: it has no group '"
              << request_group << "'.");
  }
  const hid_t group_id =
      H5Gopen2(file_id, request_group.c_str(), h5::h5p_default());
  CHECK_H5(group_id, "Failed to open group '" << request_group << "'");
  const auto schema =
      h5::read_value_attribute<std::string>(group_id, "RequestSchema");
  const auto version =
      h5::read_value_attribute<double>(group_id, "RequestVersion");
  if (schema != request_schema or
      version != static_cast<double>(beam_request_version)) {
    ERROR("'" << file_name << "' is a '" << schema << "' of version " << version
              << ", expected a '" << request_schema << "' of version "
              << beam_request_version << ".");
  }
  const auto number = [&group_id, &file_name](const std::string& name) {
    return to_index(h5::read_value_attribute<double>(group_id, name), name,
                    file_name);
  };
  BeamRequest request{};
  request.frame = number("Frame");
  request.batch = number("Batch");
  request.num_escaped_parents = number("NumEscapedParents");
  request.num_captured_parents = number("NumCapturedParents");
  request.subdivision_factor = number("SubdivisionFactor");
  request.filter_radius =
      h5::read_value_attribute<double>(group_id, "FilterRadius");
  request.cache_key =
      h5::read_value_attribute<std::string>(group_id, "CacheKey");
  request.fingerprint =
      h5::read_value_attribute<std::string>(group_id, "Fingerprint");
  request.baseline_digest =
      h5::read_value_attribute<std::string>(group_id, "BaselineDigest");
  request.request_digest =
      h5::read_value_attribute<std::string>(group_id, "RequestDigest");
  request.rule = h5::read_value_attribute<std::string>(group_id, "Rule");

  size_t num_rows = 0;
  const auto requests = unflatten(
      read_dataset(group_id, "Requests", 4, make_not_null(&num_rows)));
  if (num_rows != number("NumRequests")) {
    ERROR("'" << file_name << "' has " << num_rows << " requests but records "
              << number("NumRequests") << ".");
  }
  request.baseline = unflatten(
      read_dataset(group_id, "Baseline", 4, make_not_null(&num_rows)));
  if (num_rows != number("NumBaselineRows")) {
    ERROR("'" << file_name << "' has " << num_rows
              << " baseline rows but records " << number("NumBaselineRows")
              << ".");
  }
  for (const double parent :
       read_dataset(group_id, "EligibleParents", 0, make_not_null(&num_rows))) {
    request.eligible_parents.push_back(
        to_index(parent, "EligibleParents", file_name));
  }
  if (num_rows != number("NumEligibleParents")) {
    ERROR("'" << file_name << "' has " << num_rows
              << " eligible parents but records "
              << number("NumEligibleParents") << ".");
  }
  for (const double batch :
       read_dataset(group_id, "BaselineBatches", 0, make_not_null(&num_rows))) {
    if (batch == static_cast<double>(request.batch)) {
      ERROR("Request reuses a baseline batch");
    }
    request.baseline_batches.push_back(
        to_index(batch, "BaselineBatches", file_name));
  }
  CHECK_H5(H5Gclose(group_id), "Failed to close group");
  CHECK_H5(H5Fclose(file_id), "Failed to close file '" << file_name << "'");

  check_identities(requests, "requests", file_name);
  check_identities(request.baseline, "baseline identities", file_name);
  request.samples.reserve(requests.size());
  for (const auto& identity : requests) {
    request.samples.emplace_back(
        static_cast<size_t>(identity[0]),
        std::array<double, 2>{{identity[2], identity[3]}},
        static_cast<size_t>(identity[1]));
  }
  return request;
}

std::vector<BeamIdentity> read_beam_identities(
    const std::vector<std::string>& beam_files, const size_t frame,
    const std::string& cache_key) {
  struct BatchFiles {
    size_t num_ranks = 0;
    size_t num_samples = 0;
    size_t num_rows = 0;
    std::set<size_t> ranks{};
  };
  std::map<size_t, BatchFiles> batches{};
  std::vector<BeamIdentity> identities{};
  const auto legend = beam_table_legend();
  const std::string dataset_name =
      "/Beams/Frame" + std::to_string(frame) + ".dat";
  for (const auto& file_name : beam_files) {
    if (not file_system::check_if_file_exists(file_name)) {
      ERROR("The beam file '" << file_name << "' doesn't exist.");
    }
    const hid_t file_id =
        H5Fopen(file_name.c_str(), h5::h5f_acc_rdonly(), h5::h5p_default());
    CHECK_H5(file_id, "Failed to open file '" << file_name << "'");
    if (H5Lexists(file_id, "/Beams", h5::h5p_default()) <= 0 or
        H5Lexists(file_id, dataset_name.c_str(), h5::h5p_default()) <= 0) {
      ERROR("The file '" << file_name << "' has no beam table '" << dataset_name
                         << "'.");
    }
    const hid_t dataset_id =
        H5Dopen2(file_id, dataset_name.c_str(), h5::h5p_default());
    CHECK_H5(dataset_id, "Failed to open dataset '" << dataset_name << "'");
    if (h5::read_rank1_attribute<std::string>(dataset_id, "Legend") != legend) {
      ERROR("The beam table in '" << file_name << "' has other columns.");
    }
    if (h5::read_value_attribute<double>(dataset_id, "SchemaVersion") !=
        static_cast<double>(beam_schema_version)) {
      ERROR("The beam table in '" << file_name
                                  << "' has another schema version.");
    }
    if (h5::read_value_attribute<std::string>(dataset_id, "CacheKey") !=
        cache_key) {
      ERROR("The beam table in '" << file_name
                                  << "' belongs to a different configuration "
                                     "than the request.");
    }
    // Rebuild from the attributes. A copied CacheKey alone is insufficient.
    BeamMetadata stored{};
    std::vector<std::string> names{};
    CHECK_H5(
        H5Aiterate2(
            dataset_id, H5_INDEX_NAME, H5_ITER_INC, nullptr,
            [](hid_t, const char* name, const H5A_info_t*,
               void* data) -> herr_t {
              static_cast<std::vector<std::string>*>(data)->emplace_back(name);
              return 0;
            },
            &names),
        "Cannot enumerate beam metadata");
    for (const auto& name : names) {
      if (name == "Legend" or name == "CacheKey" or name.ends_with(".ver")) {
        continue;
      }
      const hid_t attr = H5Aopen(dataset_id, name.c_str(), h5::h5p_default());
      CHECK_H5(attr, "Cannot open " << name);
      const hid_t type = H5Aget_type(attr);
      CHECK_H5(type, "Cannot read type of " << name);
      const bool text = H5Tget_class(type) == H5T_STRING;
      CHECK_H5(H5Tclose(type), "Cannot close type");
      CHECK_H5(H5Aclose(attr), "Cannot close attribute");
      if (text) {
        stored.text[name] =
            h5::read_value_attribute<std::string>(dataset_id, name);
      } else {
        stored.numbers[name] =
            h5::read_value_attribute<double>(dataset_id, name);
      }
    }
    if (not beam_cache_reusable(stored) or
        beam_cache_key(stored) != cache_key) {
      ERROR("Unverified or stale beam metadata in "
            << file_name << ". Regenerate the baseline.");
    }
    const auto entry = [&dataset_id, &file_name](const std::string& name) {
      return to_index(h5::read_value_attribute<double>(dataset_id, name), name,
                      file_name);
    };
    if (entry("Frame") != frame) {
      ERROR("Wrong frame in " << file_name);
    }
    const size_t num_rays = entry("NumRays");
    const size_t batch = entry("Batch");
    const size_t rank = entry("Rank");
    const size_t num_ranks = entry("NumRanks");
    const size_t num_samples = entry("NumSamples");
    CHECK_H5(H5Dclose(dataset_id), "Failed to close dataset");
    size_t num_rows = 0;
    const auto rows = read_dataset(file_id, dataset_name, legend.size(),
                                   make_not_null(&num_rows));
    CHECK_H5(H5Fclose(file_id), "Failed to close file '" << file_name << "'");
    for (size_t row = 0; row < num_rows; ++row) {
      const size_t parent =
          to_index(rows[row * legend.size()], "RayIndex", file_name);
      to_index(rows[row * legend.size() + 1], "SampleId", file_name);
      if (parent >= num_rays or
          not std::isfinite(rows[row * legend.size() + 2]) or
          not std::isfinite(rows[row * legend.size() + 3])) {
        ERROR("Invalid parent or offset in " << file_name);
      }
      identities.push_back(
          {{rows[row * legend.size()], rows[row * legend.size() + 1],
            rows[row * legend.size() + 2], rows[row * legend.size() + 3]}});
    }
    auto [batch_files, inserted] = batches.try_emplace(batch);
    auto& files = batch_files->second;
    if (inserted) {
      files.num_ranks = num_ranks;
      files.num_samples = num_samples;
    } else if (files.num_ranks != num_ranks or
               files.num_samples != num_samples) {
      ERROR("The files of batch " << batch
                                  << " belong to different partitions.");
    }
    if (rank >= num_ranks or not files.ranks.insert(rank).second) {
      ERROR("Rank " << rank << " of batch " << batch
                    << " repeats or is out of range for " << num_ranks
                    << " ranks ('" << file_name << "').");
    }
    files.num_rows += num_rows;
  }
  for (const auto& [batch, files] : batches) {
    if (files.ranks.size() != files.num_ranks) {
      ERROR("Batch " << batch << " has " << files.ranks.size() << " of its "
                     << files.num_ranks << " ranks: it is incomplete.");
    }
    if (files.num_rows != files.num_samples) {
      ERROR("Batch " << batch << " has " << files.num_rows << " rows but "
                     << files.num_samples << " samples: it is incomplete.");
    }
  }
  std::sort(identities.begin(), identities.end(), key_less);
  for (size_t row = 1; row < identities.size(); ++row) {
    if (same_key(identities[row - 1], identities[row])) {
      ERROR("The beam files repeat the sample "
            << identity_text(identities[row]) << ".");
    }
  }
  return identities;
}

void check_beam_request(const BeamRequest& request,
                        const BeamMetadata& live_metadata,
                        const std::vector<std::string>& baseline_files) {
  if (not beam_cache_reusable(live_metadata)) {
    ERROR("The live background isn't identified specifically ('"
          << live_metadata.text.at("Background")
          << "', CacheReusable 0), so it can't be matched to the saved beams. "
             "Regenerate with a verifiable analytic background.");
  }
  if (live_metadata.text.at("Projection") == "Spherical(AngularExtent)" and
      live_metadata.numbers.at("ProjectionParameter0") != 360.0 and
      not request.rule.ends_with("ExactLongitude/v1")) {
    ERROR("Regenerate the partial panorama request using ExactLongitude/v1.");
  }
  const std::string live_key = beam_cache_key(live_metadata);
  if (live_key != request.cache_key) {
    ERROR(
        "The live configuration differs from the request, so nothing was "
        "traced:\n"
        << cache_key_differences(request.cache_key, live_key));
  }
  if (baseline_files.empty()) {
    ERROR(
        "No baseline files given, so the baseline of the request can't be "
        "established. Pass the beam files the plan was made from.");
  }
  const auto identities =
      read_beam_identities(baseline_files, request.frame, request.cache_key);
  if (identities != request.baseline) {
    ERROR("The baseline files hold "
          << identities.size() << " samples that differ from the "
          << request.baseline.size()
          << " samples the request was made from. The request is stale: make "
             "a new plan from the current files.");
  }
  const double num_rays = live_metadata.numbers.at("NumRays");
  std::vector<BeamIdentity> requests{};
  for (const auto& sample : request.samples) {
    if (not sample.sample_id.has_value()) {
      ERROR("Every requested sample needs a sample ID.");
    }
    const BeamIdentity identity{
        {RayTracer_detail::table_index(sample.ray_index, "RayIndex"),
         RayTracer_detail::table_index(sample.sample_id.value(), "SampleId"),
         sample.pixel_offset[0], sample.pixel_offset[1]}};
    if (not(is_index(identity[0]) and is_index(identity[1]) and
            identity[0] < num_rays and std::isfinite(identity[2]) and
            std::isfinite(identity[3]))) {
      ERROR("The requested sample " << identity_text(identity)
                                    << " is invalid for " << num_rays
                                    << " rays.");
    }
    if (std::binary_search(identities.begin(), identities.end(), identity,
                           key_less)) {
      ERROR("The requested sample " << identity_text(identity)
                                    << " already exists in the baseline.");
    }
    requests.push_back(identity);
  }
  std::sort(requests.begin(), requests.end(), key_less);
  for (size_t row = 1; row < requests.size(); ++row) {
    if (same_key(requests[row - 1], requests[row])) {
      ERROR("The request repeats the sample " << identity_text(requests[row])
                                              << ".");
    }
  }
}

BeamFrame execute_beam_request(
    const gsl::not_null<BackgroundSpacetime*> background_spacetime_ptr,
    const gsl::not_null<Camera*> camera_ptr, const size_t rank,
    const size_t num_ranks, const TraceOptions& options,
    const LightBeamOptions& beam_options, const BeamRequest& request,
    const std::vector<std::string>& baseline_files,
    const std::string& background_id,
    const std::optional<std::string>& output_file_name) {
  if (rank >= num_ranks) {
    ERROR("Invalid request rank " << rank << " of " << num_ranks);
  }
  const auto live_metadata =
      beam_metadata(background_spacetime_ptr, camera_ptr, request.frame,
                    options, beam_options, background_id);
  check_beam_request(request, live_metadata, baseline_files);
  if (request.samples.empty()) {
    BeamFrame result{};
    result.metadata = live_metadata;
    return result;
  }
  return trace_beams(background_spacetime_ptr, camera_ptr, request.frame, rank,
                     num_ranks, options, beam_options, request.samples,
                     background_id, output_file_name, request.batch);
}

}  // namespace ray_tracing
