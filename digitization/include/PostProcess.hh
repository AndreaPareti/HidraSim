// Combine the recorded generation yields with the requested detector response.
// Process turns one event of unattenuated PE into SiPM and PMT inputs.

#pragma once
#include "Configuration.hh"
#include "Event.hh"
#include "Geometry.hh"
#include <TRandom3.h>

namespace hidra::digitizer {
class PostProcessor {
  public:
    PostProcessor(const PostSettings& settings, const pipeline::Geometry& geometry,
                  double generatedScin, double generatedCher);
    ProcessedEvent Process(const RawEvent& event);

  private:
    Signal ProcessSignal(const std::vector<Cell>& cells, const RawEvent& event, bool cher);
    const PostSettings& settings;
    const pipeline::Geometry& geometry;
    double generatedScin, generatedCher;
    TRandom3 random; // Seed once, then preserve the stored event and cell order.
};
} // namespace hidra::digitizer
