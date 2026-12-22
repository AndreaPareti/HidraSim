// Run the ROOT operations used by the Python integration tests.
// Create a fixture, inspect a pipeline output or compare two files by command name.

#include "MakePipelineFixture.C"
#include "InspectPipeline.C"
#include "../../tests/CompareReadout.C"
#include <iostream>

int main(int argc, char** argv) {
    try {
        const std::string action = argv[1];
        if (action == "fixture")
            MakePipelineFixture(argv[2], argc > 3 ? argv[3] : "");
        else if (action == "inspect")
            InspectPipeline(argv[2], std::stoi(argv[3]), std::stoi(argv[4]), argv[5], std::stoi(argv[6]));
        else if (action == "step") {
            TFile file(argv[2]);
            auto* tree = file.Get<TTree>("digitized");
            if (!tree || file.Get("processed") || !file.Get<TTree>("DREMTubesout")->GetBranch("LegacyVector"))
                throw std::runtime_error("incorrect lightweight layout");
            for (int i = 0; i < 3; ++i) {
                tree->GetEntry(i);
                for (auto* type : {"Scin", "Cher"}) {
                    const auto total = [&](std::string prefix) {
                        return tree->GetLeaf((prefix + type).c_str())->GetValue();
                    };
                    if (total("SiPM") != (i == 1 ? 0 : 300) || total("PMT") != (i == 1 ? 0 : 400))
                        throw std::runtime_error("step counts changed");
                }
            }
        }
        else if (action == "compare") {
            CompareReadout(argv[2], argv[3], "processed", 3);
            CompareReadout(argv[2], argv[3], "digitized", 3);
        } else
            throw std::runtime_error("unknown check");
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }
}
