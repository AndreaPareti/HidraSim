#ifndef DREMTUBES_RUN_METADATA_HH
#define DREMTUBES_RUN_METADATA_HH

#include <nlohmann/json.hpp>

#include <chrono>
#include <string>
#include <vector>

class G4Run;

namespace hidra_run_metadata {
    // Call before executing macros, so nested macro commands are retained.
    void Initialize(const std::vector<std::string>& arguments, const std::string& macro,
                    const std::string& physicsList);

    // The master retains the run-start snapshot until the ROOT file is closed.
    class RunRecord {
    public:
        void Begin(const G4Run& run, bool savePrimaryDirection, const std::string& rootFile);
        void Finish();

    private:
        void Write() const;

        std::chrono::steady_clock::time_point start;
        std::string filename;
        nlohmann::json metadata;
    };
}

#endif
