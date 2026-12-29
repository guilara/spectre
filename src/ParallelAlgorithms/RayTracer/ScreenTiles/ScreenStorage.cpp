// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <stdexcept>
#include <utility>

#include "IO/H5/Wrappers.hpp"

namespace screen_tiles::image::detail {
static_assert(std::endian::native == std::endian::little &&
              sizeof(double) == 8);
void check(bool ok) {
  if (!ok) {
    throw std::runtime_error("Invalid or incomplete HDF5 screen image");
  }
}
Handle::Handle(hid_t value, herr_t (*release)(hid_t))
    : value_(value), release_(release) {
  check(value >= 0);
}
Handle::~Handle() {
  if (value_ >= 0) {
    release_(value_);
  }
}
void Handle::close() { check(release_(std::exchange(value_, -1)) >= 0); }
File::File(const std::filesystem::path& path, bool write)
    : handle(write ? H5Fcreate(path.c_str(), H5F_ACC_EXCL, h5::h5p_default(),
                               h5::h5p_default())
                   : H5Fopen(path.c_str(), h5::h5f_acc_rdonly(),
                             h5::h5p_default()),
             H5Fclose),
      writing(write) {}
void Hash::append(const void* data, size_t bytes) {
  const auto* p = static_cast<const unsigned char*>(data);
  for (size_t i = 0; i < bytes; ++i) {
    value = (value ^ p[i]) * 1099511628211ULL;
  }
}
namespace {
// All dimensions are bounded by validated plan limits before allocation.
void transfer(File& f, const char* name, hid_t type, hsize_t total,
              const void* input, void* output, hsize_t start, hsize_t count,
              bool create) {
  check(count > 0 && count <= total && start <= total - count);
  const auto id = f.handle.get();
  const auto def = h5::h5p_default();
  Handle shape(H5Screate_simple(1, &total, nullptr), H5Sclose);
  if (!create) {
    H5L_info_t info{};
    check(H5Lget_info(id, name, &info, def) >= 0 && info.type == H5L_TYPE_HARD);
  }
  Handle dataset(create ? H5Dcreate2(id, name, type, shape.get(), def, def, def)
                        : H5Dopen2(id, name, def),
                 H5Dclose);
  if (!create) {
    Handle actual(H5Dget_type(dataset.get()), H5Tclose);
    Handle space(H5Dget_space(dataset.get()), H5Sclose);
    Handle props(H5Dget_create_plist(dataset.get()), H5Pclose);
    check(H5Tequal(type, actual.get()) > 0 &&
          H5Sextent_equal(shape.get(), space.get()) > 0 &&
          H5Pget_layout(props.get()) == H5D_CONTIGUOUS &&
          H5Pget_external_count(props.get()) == 0);
    props.close();
    space.close();
    actual.close();
  }
  Handle memory(H5Screate_simple(1, &count, nullptr), H5Sclose);
  check(H5Sselect_hyperslab(shape.get(), H5S_SELECT_SET, &start, nullptr,
                            &count, nullptr) >= 0);
  if (f.writing) {
    check(H5Dwrite(dataset.get(), type, memory.get(), shape.get(), def,
                   input) >= 0);
  } else {
    check(H5Dread(dataset.get(), type, memory.get(), shape.get(), def,
                  output) >= 0);
  }
  memory.close();
  dataset.close();
  shape.close();
}
struct Fields {
  File* file;
  Hash hash{};
  void array(const char* name, hid_t type, void* data, size_t count) {
    if (file != nullptr) {
      transfer(*file, name, type, count, data, data, 0, count, file->writing);
    }
    hash.append(data, count * H5Tget_size(type));
  }
  void number(const char* name, Id& value) {
    array(name, H5T_STD_U64LE, &value, 1);
  }
  void label(const char* name, std::string& value, hid_t type) {
    std::array<char, 256> bytes{};
    check(value.size() < bytes.size());
    std::copy(value.begin(), value.end(), bytes.begin());
    array(name, type, bytes.data(), 1);
    const auto end = std::find(bytes.begin(), bytes.end(), '\0');
    check(end != bytes.end() &&
          std::all_of(end, bytes.end(), [](char c) { return c == 0; }));
    value.assign(bytes.begin(), end);
  }
};
void match(Fields& fields, const char* name, Id expected) {
  Id actual = expected;
  fields.number(name, actual);
  check(actual == expected);
}
}  // namespace
Id identity(Plan& p, File* file) {
  Fields f{file};
  auto& a = p.image;
  match(f, "ImageMajor", 1);
  match(f, "ImageMinor", 0);
  f.number("Width", a.width);
  f.number("Height", a.height);
  f.number("Frame", a.frame);
  f.number("Generation", p.generation);
  f.number("Attempt", p.attempt);
  f.number("TileSide", p.side);
  f.number("Nodes", p.nodes);
  f.array("CoordinateTime", H5T_IEEE_F64LE, &a.epoch, 1);
  Id proper = a.proper_time.has_value();
  f.number("HasProperTime", proper);
  check(proper <= 1);
  if (proper != 0) {
    double tau = a.proper_time.value_or(0.);
    f.array("ProperTime", H5T_IEEE_F64LE, &tau, 1);
    a.proper_time = tau;
  }
  Handle type(H5Tcopy(H5T_C_S1), H5Tclose);
  check(H5Tset_size(type.get(), 256) >= 0 &&
        H5Tset_strpad(type.get(), H5T_STR_NULLPAD) >= 0);
  const auto label = [&](const char* key, std::string& value) {
    f.label(key, value, type.get());
  };
  label("Run", a.run);
  label("Camera", a.camera);
  label("Sequence", a.sequence);
  label("Exposure", a.exposure);
  label("Pass", a.pass);
  label("Configuration", a.config);
  label("Observer", a.observer);
  label("Projection", a.projection);
  label("Model", a.model);
  label("Selection", a.selection);
  label("LengthUnit", a.length_unit);
  label("ClockOrigin", a.clock_origin);
  label("Legacy", a.legacy);
  std::string unit = "sr";
  label("OmegaUnit", unit);
  check(unit == "sr");
  Id channels = a.channels.size();
  f.number("Channels", channels);
  check(channels == 1 || channels == 3 || channels == 8);
  a.channels.resize(channels);
  for (size_t i = 0; i < channels; ++i) {
    auto& c = a.channels[i];
    const auto suffix = std::to_string(i);
    label(("Name" + suffix).c_str(), c.name);
    label(("Unit" + suffix).c_str(), c.unit);
    label(("Space" + suffix).c_str(), c.space);
    label(("Role" + suffix).c_str(), c.role);
  }
  type.close();
  f.number("VisibleKeys", a.visible_keys);
  f.number("ExteriorKeys", a.exterior_keys);
  check(a.visible_keys <= max_visible_keys &&
        a.exterior_keys <= max_exterior_keys);
  a.choices.resize((a.visible_keys + a.exterior_keys + 7) / 8);
  if (!a.choices.empty()) {
    f.array("Choices", H5T_STD_U8LE, a.choices.data(), a.choices.size());
  }
  Id tiles = p.owners.size();
  f.number("Tiles", tiles);
  check(tiles > 0 && tiles <= 65536);
  p.owners.resize(tiles);
  f.array("Owners", H5T_STD_U64LE, p.owners.data(), tiles);
  validate(p);
  return f.hash.value;
}
void manifest(File& file, Plan& p, std::vector<Receipt>& receipts) {
  Fields f{&file};
  f.hash.value = identity(p, &file);
  receipts.resize(p.nodes);
  std::vector<Id> table;
  for (const auto& r : receipts) {
    table.insert(table.end(), {r.node, r.tiles, r.pixels, r.checksum});
  }
  f.array("Packs", H5T_STD_U64LE, table.data(), table.size());
  match(f, "ManifestChecksum", f.hash.value);
  H5G_info_t info{};
  check(H5Gget_info(file.handle.get(), &info) >= 0 &&
        info.nlinks == 32 + 4 * p.image.channels.size() +
                           p.image.proper_time.has_value() +
                           !p.image.choices.empty());
  for (size_t i = 0; i < p.nodes; ++i) {
    receipts[i] = {table[4 * i], table[4 * i + 1], table[4 * i + 2],
                   table[4 * i + 3]};
    check(receipts[i].node == i);
  }
}
std::filesystem::path directory(const std::filesystem::path& root,
                                const Plan& p) {
  return root / ("attempt-" + std::to_string(p.attempt));
}
std::filesystem::path pack(const std::filesystem::path& root, const Plan& p,
                           Id node) {
  return directory(root, p) / ("pack-" + std::to_string(node) + ".h5");
}
Index index(const Plan& p, Id node) {
  Index result;
  for (Id i = 0; i < p.owners.size(); ++i) {
    if (p.owners[i] != node) {
      continue;
    }
    auto r = rectangle(p, i);
    result.rows.push_back(
        {i, r.x, r.y, r.width, r.height, result.pixels, r.width * r.height, 0});
    result.pixels += r.width * r.height;
  }
  return result;
}
Receipt seal(File& file, Plan& p, Id node, Index& entries) {
  Fields f{&file};
  match(f, "Identity", identity(p));
  match(f, "Node", node);
  static_assert(sizeof(Row) == 8 * sizeof(Id));
  f.array("Rectangles", H5T_STD_U64LE, entries.rows.data(),
          8 * entries.rows.size());
  return {node, entries.rows.size(), entries.pixels, f.hash.value};
}
void columns(File& file, const Plan& p, const Row& row, Id total, const Tile& t,
             Tile* output) {
  const auto field = [&](const char* name, hid_t type, Id stride,
                         const auto& values, auto member) {
    void* buffer = nullptr;
    if (output != nullptr) {
      auto& v = output->*member;
      v.resize(row[6] * stride);
      buffer = v.data();
    }
    transfer(file, name, type, total * stride, values.data(), buffer,
             row[5] * stride, row[6] * stride,
             file.writing &&
                 H5Lexists(file.handle.get(), name, h5::h5p_default()) == 0);
  };
  field("Omega", H5T_IEEE_F64LE, 1, t.omega, &Tile::omega);
  field("Unknown", H5T_IEEE_F64LE, 1, t.unknown, &Tile::unknown);
  field("Causes", H5T_STD_U16LE, 1, t.causes, &Tile::causes);
  field("Means", H5T_IEEE_F64LE, p.image.channels.size(), t.means,
        &Tile::means);
  if (!p.image.legacy.empty()) {
    field("Assessment", H5T_IEEE_F64LE, 4, t.assessment, &Tile::assessment);
  }
}
Id checksum(const Tile& t) {
  Hash h;
  const auto add = [&](const auto& v) {
    h.append(v.data(), v.size() * sizeof(v[0]));
  };
  add(t.omega);
  add(t.unknown);
  add(t.causes);
  add(t.means);
  add(t.assessment);
  return h.value;
}
}  // namespace screen_tiles::image::detail
