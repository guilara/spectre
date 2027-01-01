// Distributed under the MIT License.
// See LICENSE.txt for details.
#include <chrono>
#include <iostream>
#include <sys/resource.h>
#include "SyntheticIndex.hpp"
int main(int argc, char** argv) try {
  using namespace stellar;
  if (argc != 6)
    throw std::invalid_argument(
        "StarSyntheticIndex build MANIFEST DEST MANIFEST_SHA PAYLOAD_SHA | "
        "verify DESCRIPTOR DESCRIPTOR_SHA MANIFEST_SHA PAYLOAD_SHA");
  auto start = std::chrono::steady_clock::now();
  const auto file = std::filesystem::absolute(argv[2]).lexically_normal();
  IndexReceipt r;
  auto directory = file.parent_path();
  if (std::string_view(argv[1]) == "build") {
    directory = std::filesystem::absolute(argv[3]).lexically_normal();
    r = SyntheticIndex::build(file, directory, argv[4], argv[5],
                              Spatial::persistent_budget);
  } else if (std::string_view(argv[1]) == "verify") {
    SyntheticIndex::open(file, argv[3], argv[4], argv[5],
                         Spatial::persistent_budget, &r);
  } else
    throw std::invalid_argument("Use build or verify");
  const auto& a = r.startup;
  std::cout << "Descriptor " << (directory / "SyntheticSky.yaml")
            << "\nDescriptorSHA256 " << r.descriptor << "\nTreeSHA256 "
            << r.tree << "\nTree " << (directory / "tree.bin") << "\nManifest "
            << r.source << "\nIndexBytes " << r.bytes << " Nodes " << r.nodes
            << " Builds " << a.builds << " Partitions " << a.partitions
            << "\nSourceFiles " << a.input.files << " MetadataBytes "
            << a.input.metadata_bytes << " Passes " << a.input.passes
            << " LoadSeconds " << a.load_seconds
            << " ValidateAndPartitionSeconds " << a.build_seconds
            << " VerifyIndexSeconds " << a.index_seconds << "\n";
  rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  std::cout << "ManifestSHA256 " << argv[4] << "\nPayloadSHA256 " << argv[5]
            << "\nRows " << a.input.rows << " Bytes " << a.input.bytes
            << " Seconds "
            << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                             start)
                   .count()
            << " MaxRSS " << usage.ru_maxrss << "\n";
  return 0;
} catch (const std::exception& e) {
  std::cerr << e.what() << "\n";
  return 1;
}
