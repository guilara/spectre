// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "ParallelAlgorithms/RayTracer/ScreenTiles/ScreenStorage.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/Rendering.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <stdexcept>
#include <string_view>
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
  bool grouped = false;
  std::string section{};

  void group(const char* name) {
    if (grouped)
      section = name;
  }
  // Pack fields and pre-2.0 manifests keep their original array encoding.
  void scalar(const char* name, hid_t type, void* data) {
    if (!grouped)
      return array(name, type, data, 1);
    if (file) {
      Handle parent(H5Gopen2(file->handle.get(), section.c_str(), H5P_DEFAULT),
                    H5Gclose);
      Handle space(H5Screate(H5S_SCALAR), H5Sclose);
      if (file->writing) {
        Handle attr(H5Acreate2(parent.get(), name, type, space.get(),
                               H5P_DEFAULT, H5P_DEFAULT),
                    H5Aclose);
        check(H5Awrite(attr.get(), type, data) >= 0);
        attr.close();
      } else {
        Handle attr(H5Aopen(parent.get(), name, H5P_DEFAULT), H5Aclose);
        Handle actual(H5Aget_type(attr.get()), H5Tclose);
        Handle shape(H5Aget_space(attr.get()), H5Sclose);
        check(H5Tequal(type, actual.get()) > 0 &&
              H5Sget_simple_extent_type(shape.get()) == H5S_SCALAR);
        check(H5Aread(attr.get(), type, data) >= 0);
      }
    }
    hash.append(data, H5Tget_size(type));
  }
  void array(const char* name, hid_t type, void* data, size_t count) {
    if (file != nullptr) {
      const auto path = grouped ? section + "/" + name : std::string(name);
      transfer(*file, path.c_str(), type, count, data, data, 0, count,
               file->writing);
    }
    hash.append(data, count * H5Tget_size(type));
  }
  void number(const char* name, Id& value) {
    scalar(name, H5T_STD_U64LE, &value);
  }
  void label(const char* name, std::string& value, hid_t type) {
    std::array<char, 256> bytes{};
    check(value.size() < bytes.size());
    std::copy(value.begin(), value.end(), bytes.begin());
    scalar(name, type, bytes.data());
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

// Fixed-width ASCII members avoid variable-length allocations on read.
// Do not serialize native structure padding.
using Record = std::array<std::array<char, 256>, 6>;
static_assert(sizeof(Record) == 6 * 256);
void descriptors(Fields& f, Image& a, hid_t text) {
  constexpr std::array names{"Name", "Background", "Component",
                             "Role", "Space",      "Unit"};
  Handle type(H5Tcreate(H5T_COMPOUND, sizeof(Record)), H5Tclose);
  for (size_t i = 0; i < names.size(); ++i)
    check(H5Tinsert(type.get(), names[i], 256 * i, text) >= 0);
  const bool reading = f.file && !f.file->writing;
  std::vector<Record> rows(a.channels.size());
  if (reading)
    f.array("Descriptors", type.get(), rows.data(), rows.size());
  for (size_t i = 0; i < rows.size(); ++i) {
    auto& c = a.channels[i];
    auto& row = rows[i];
    if (reading) {
      const auto decode = [](const auto& field) {
        return std::string(field.begin(),
                           std::find(field.begin(), field.end(), '\0'));
      };
      c.name = decode(row[0]);
      c.role = decode(row[3]);
      c.space = decode(row[4]);
      c.unit = decode(row[5]);
    }
    std::string_view source{}, component = c.name;
    if (a.stellar)
      source = "StarCatalog";
    else if (!a.legacy.empty()) {
      constexpr std::array rgb{"Red", "Green", "Blue"};
      for (const auto& bg : backgrounds) {
        for (size_t k = 0; k < bg.width(); ++k) {
          if (c.name == bg.labels[k]) {
            source = bg.name;
            component = bg.width() == 1 ? "Value" : rgb[k];
          }
        }
      }
      check(!source.empty());
    }
    const std::array<std::string_view, 6> values{c.name, source,  component,
                                                 c.role, c.space, c.unit};
    Record expected{};
    for (size_t j = 0; j < values.size(); ++j) {
      check(values[j].size() < 256);
      std::copy(values[j].begin(), values[j].end(), expected[j].begin());
    }
    if (reading)
      check(row == expected);
    else
      row = expected;
  }
  if (!reading)
    f.array("Descriptors", type.get(), rows.data(), rows.size());
}

constexpr std::array groups{"Image",    "Camera",  "Physics",   "Sampling",
                            "Channels", "Storage", "Provenance"};
void hierarchy(File& file) {
  const auto id = file.handle.get();
  for (auto name : groups) {
    if (file.writing) {
      Handle group(H5Gcreate2(id, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT),
                   H5Gclose);
      group.close();
    } else {
      H5L_info_t info{};
      check(H5Lget_info(id, name, &info, H5P_DEFAULT) >= 0 &&
            info.type == H5L_TYPE_HARD);
    }
  }
}
}  // namespace

Id identity(Plan& p, File* file) {
  Fields f{file};
  auto& a = p.image;
  const bool reading = file && !file->writing;
  f.grouped =
      !reading || H5Lexists(file->handle.get(), "ImageMajor", H5P_DEFAULT) == 0;
  if (file && f.grouped)
    hierarchy(*file);
  f.group("Provenance");
  Id major = f.grouped ? (a.stellar ? 3 : 2) : 1;
  f.number("ImageMajor", major);
  Id minor = a.stellar && !a.stellar->tree_format.empty() ? 1 : 0;
  f.number("ImageMinor", minor);
  if (f.grouped ? ((major != 2 && major != 3) || minor > (major == 3 ? 1U : 0U))
                : (major != 1 || minor > 1))
    throw std::runtime_error("Unsupported screen image version " +
                             std::to_string(major) + "." +
                             std::to_string(minor));
  if (reading && major == 3)
    a.stellar.emplace();
  f.group("Image");
  f.number("Width", a.width);
  f.number("Height", a.height);
  f.number("Frame", a.frame);
  f.group("Provenance");
  f.number("Generation", p.generation);
  f.group("Storage");
  f.number("Attempt", p.attempt);
  f.number("TileSide", p.side);
  f.number("Nodes", p.nodes);
  f.group("Physics");
  f.scalar("CoordinateTime", H5T_IEEE_F64LE, &a.epoch);
  Id proper = a.proper_time.has_value();
  f.number("HasProperTime", proper);
  check(proper <= 1);
  if (proper != 0) {
    double tau = a.proper_time.value_or(0.);
    f.scalar("ProperTime", H5T_IEEE_F64LE, &tau);
    a.proper_time = tau;
  }
  Handle type(H5Tcopy(H5T_C_S1), H5Tclose);
  check(H5Tset_size(type.get(), 256) >= 0 &&
        H5Tset_strpad(type.get(), H5T_STR_NULLPAD) >= 0);
  const auto label = [&](const char* key, std::string& value) {
    f.label(key, value, type.get());
  };
  f.group("Provenance");
  label("Run", a.run);
  f.group("Camera");
  label(f.grouped ? "Name" : "Camera", a.camera);
  f.group("Image");
  label("Sequence", a.sequence);
  label("Exposure", a.exposure);
  label("Pass", a.pass);
  f.group("Provenance");
  label("Configuration", a.config);
  f.group("Camera");
  label("Observer", a.observer);
  label("Projection", a.projection);
  f.group("Physics");
  label("Model", a.model);
  f.group("Sampling");
  label("Selection", a.selection);
  f.group("Physics");
  label("LengthUnit", a.length_unit);
  label("ClockOrigin", a.clock_origin);
  f.group("Provenance");
  label("Legacy", a.legacy);
  if (a.stellar) {
    auto& m = *a.stellar;
    label("ManifestSHA256", m.manifest);
    label("PayloadSHA256", m.payload);
    label("Orientation", m.orientation);
    label("Reconstruction", m.reconstruction);
    label("PSF", m.psf);
    label("PredictedLightStorage", m.storage);
    if (minor == 1) {
      label("TreeFormat", m.tree_format);
      label("Storage", m.catalog_storage);
      if (m.tree_format == "PersistentKDTree")
        label("DescriptorSHA256", m.descriptor);
      check((m.tree_format == "InMemoryKDTree" ||
             m.tree_format == "PersistentKDTree") &&
            m.catalog_storage == "Resident");
    }
    match(f, "ExperimentalIncomplete", 1);
    f.number("OriginX", m.x);
    f.number("OriginY", m.y);
    f.number("NativeWidth", m.native_width);
    f.number("NativeHeight", m.native_height);
    f.number("Images", m.images);
    f.number("Spill", m.spill);
    for (size_t i = 0; i < 8; ++i)
      f.number(("Rejected" + std::to_string(1u << i)).c_str(), m.rejected[i]);
  }
  std::string unit = a.stellar ? "none" : "sr";
  f.group("Physics");
  label("OmegaUnit", unit);
  check(unit == (a.stellar ? "none" : "sr"));
  Id channels = a.channels.size();
  f.group("Channels");
  f.number(f.grouped ? "Count" : "Channels", channels);
  check(channels > 0 && channels <= 11);
  a.channels.resize(channels);
  if (f.grouped) {
    descriptors(f, a, type.get());
  } else {
    for (size_t i = 0; i < channels; ++i) {
      auto& c = a.channels[i];
      const auto suffix = std::to_string(i);
      label(("Name" + suffix).c_str(), c.name);
      label(("Unit" + suffix).c_str(), c.unit);
      label(("Space" + suffix).c_str(), c.space);
      label(("Role" + suffix).c_str(), c.role);
    }
    check(minor == flat_minor_version(a));
    if (minor == 1) {
      // The verified groups are complete. Bind the public names in canonical
      // order even when a producer stores the components in another order.
      std::string expected;
      for (const auto& bg : backgrounds) {
        if (std::any_of(
                a.channels.begin(), a.channels.end(),
                [&](const auto& ch) { return ch.name == bg.labels[0]; })) {
          if (!expected.empty())
            expected += ",";
          expected += bg.name;
        }
      }
      auto stored = expected;
      label("Backgrounds", stored);
      check(stored == expected);
    }
  }
  type.close();
  f.group("Sampling");
  f.number("VisibleKeys", a.visible_keys);
  f.number("ExteriorKeys", a.exterior_keys);
  check(a.visible_keys <= max_visible_keys &&
        a.exterior_keys <= max_exterior_keys);
  a.choices.resize((a.visible_keys + a.exterior_keys + 7) / 8);
  if (!a.choices.empty()) {
    f.array("Choices", H5T_STD_U8LE, a.choices.data(), a.choices.size());
  }
  Id tiles = p.owners.size();
  f.group("Storage");
  f.number("Tiles", tiles);
  check(tiles > 0 && tiles <= 65536);
  p.owners.resize(tiles);
  f.array("Owners", H5T_STD_U64LE, p.owners.data(), tiles);
  validate(p);
  return f.hash.value;
}
Id manifest(File& file, Plan& p, std::vector<Receipt>& receipts) {
  Fields f{&file};
  const auto digest = identity(p, &file);
  f.hash.value = digest;
  f.grouped = file.writing ||
              H5Lexists(file.handle.get(), "ImageMajor", H5P_DEFAULT) == 0;
  f.group("Storage");
  receipts.resize(p.nodes);
  std::vector<Id> table;
  for (const auto& r : receipts) {
    table.insert(table.end(), {r.node, r.tiles, r.pixels, r.checksum});
  }
  f.array("Packs", H5T_STD_U64LE, table.data(), table.size());
  f.group("Provenance");
  match(f, "ManifestChecksum", f.hash.value);
  H5G_info_t info{};
  check(H5Gget_info(file.handle.get(), &info) >= 0 &&
        info.nlinks == (f.grouped ? groups.size()
                                  : 32 + flat_minor_version(p.image) +
                                        4 * p.image.channels.size() +
                                        p.image.proper_time.has_value() +
                                        !p.image.choices.empty()));
  if (f.grouped) {
    const std::array<int, 7> attributes{
        6,
        3,
        6 + int(p.image.proper_time.has_value()),
        3,
        1,
        4,
        p.image.stellar
            ? (p.image.stellar->tree_format.empty()
                   ? 28
                   : (p.image.stellar->tree_format == "PersistentKDTree" ? 31
                                                                         : 30))
            : 7};
    const std::array<hsize_t, 7> links{0, 0, 0, !p.image.choices.empty(),
                                       1, 2, 0};
    for (size_t i = 0; i < groups.size(); ++i) {
      Handle g(H5Gopen2(file.handle.get(), groups[i], H5P_DEFAULT), H5Gclose);
      check(H5Gget_info(g.get(), &info) >= 0 && info.nlinks == links[i] &&
            H5Aget_num_attrs(g.get()) == attributes[i]);
    }
  }
  for (size_t i = 0; i < p.nodes; ++i) {
    receipts[i] = {table[4 * i], table[4 * i + 1], table[4 * i + 2],
                   table[4 * i + 3]};
    check(receipts[i].node == i);
  }
  return digest;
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
Receipt seal(File& file, Plan& p, Id node, Index& entries,
             std::optional<Id> digest) {
  Fields f{&file};
  match(f, "Identity", digest ? *digest : identity(p));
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
  if (p.image.stellar) {
    field("IntegratedXYZ", H5T_IEEE_F64LE, 3, t.integrated_xyz,
          &Tile::integrated_xyz);
    field("Support", H5T_STD_U16LE, 1, t.support, &Tile::support);
    return;
  }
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
  if (!t.support.empty()) {
    add(t.integrated_xyz);
    add(t.support);
    return h.value;
  }
  add(t.omega);
  add(t.unknown);
  add(t.causes);
  add(t.means);
  add(t.assessment);
  return h.value;
}
}  // namespace screen_tiles::image::detail
