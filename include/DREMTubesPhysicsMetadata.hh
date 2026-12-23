#ifndef DREMTUBES_PHYSICS_METADATA_HH
#define DREMTUBES_PHYSICS_METADATA_HH

#include <nlohmann/json_fwd.hpp>

class DREMTubesPhysicsList;

namespace hidra_run_metadata {
    nlohmann::json GetPhysics(const DREMTubesPhysicsList& physics);
}

#endif
