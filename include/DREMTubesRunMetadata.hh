#ifndef DREMTUBES_RUN_METADATA_HH
#define DREMTUBES_RUN_METADATA_HH

class G4Run;

namespace hidra_run_metadata {
    // Call before executing macros, so nested macro commands are retained.
    void Initialize(int argc = 0, char** argv = nullptr);

    // Called once by the master RunAction, before processing this run's events.
    void Write(const G4Run& run);
}

#endif
