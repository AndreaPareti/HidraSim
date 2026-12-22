// Pass the selected stage, file paths and event limit to the pipeline.
// Process writes the requested ROOT output or validates an existing file.

#pragma once
#include <RtypesCore.h>
#include <string>
namespace hidra::digitizer {
struct Arguments {
    std::string mode, input, output, config, metadata;
    Long64_t events{-1};
};

void Process(const Arguments& args);
} // namespace hidra::digitizer
