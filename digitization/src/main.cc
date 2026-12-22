// Parse one command, an input ROOT path and the requested processing options.
// Run the selected stage and return a nonzero exit code if it fails.

#include "Pipeline.hh"
#include "Geometry.hh"
#include <iostream>

using namespace hidra::digitizer;
using hidra::pipeline::Require;
namespace {
Arguments Parse(int argc, char** argv) {
    Require(argc >= 3, "usage: hidra_digitize run|postprocess|digitize|validate INPUT [--output FILE "
                       "--config FILE --metadata FILE --events N]");
    Arguments args;
    args.mode = argv[1];
    args.input = argv[2];
    Require(args.mode == "run" || args.mode == "postprocess" || args.mode == "digitize" ||
                args.mode == "validate",
            "unknown mode");
    for (int i = 3; i < argc; i += 2) {
        const std::string key = argv[i];
        Require(i + 1 < argc, "missing value for " + key);
        const std::string value = argv[i + 1];
        if (key == "--config")
            args.config = value;
        else if (key == "--metadata")
            args.metadata = value;
        else if (key == "--output")
            args.output = value;
        else if (key == "--events") {
            std::size_t end;
            args.events = std::stoll(value, &end);
            Require(end == value.size() && args.events >= -1, "invalid event limit");
        } else
            throw std::runtime_error("unknown option " + key);
    }
    return args;
}

} // namespace
int main(int argc, char** argv) {
    try {
        Process(Parse(argc, argv));
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "hidra_digitize: " << error.what() << std::endl;
        return 1;
    }
}
