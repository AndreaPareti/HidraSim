#ifndef DREMTUBES_RUN_METADATA_HH
#define DREMTUBES_RUN_METADATA_HH

#include <string>
#include <vector>

class G4Run;

namespace hidra_run_metadata {
    // Call before executing macros, so nested macro commands are retained.
    void Initialize(const std::vector<std::string>& arguments, const std::string& macro,
                    const std::string& physicsList);

    // Called once by the master RunAction, before processing this run's events.
    void Write(const G4Run& run, bool savePrimaryDirection, const std::string& rootFile);
}

#endif
