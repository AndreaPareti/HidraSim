// Exercise the wrapper with real ROOT files without requiring PyROOT.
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
