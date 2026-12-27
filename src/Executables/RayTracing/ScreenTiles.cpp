// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Executables/RayTracing/ScreenTiles.hpp"

#include "Parallel/CharmMain.tpp"
#include "Parallel/InitializationFunctions.hpp"

extern "C" void CkRegisterMainModule() {
  Parallel::charmxx::register_main_module<screen_tiles::Metavariables>();
  Parallel::charmxx::register_init_node_and_proc({}, {});
}
