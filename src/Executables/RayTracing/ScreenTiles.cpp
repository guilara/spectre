// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Executables/RayTracing/ScreenTiles.hpp"

#include "Parallel/CharmMain.tpp"
#include "Parallel/InitializationFunctions.hpp"
#include "ParallelAlgorithms/RayTracer/ScreenTiles/ImageTransport.hpp"

extern "C" void CkRegisterMainModule() {
  screen_tiles::transport::register_module();
  Parallel::charmxx::register_main_module<screen_tiles::Metavariables>();
  Parallel::charmxx::register_init_node_and_proc({}, {});
}
