// Convert unattenuated Geant4 counts into photoelectrons (PE) at the sensors.
// Apply the target yield and distance losses in one binomial draw per occupied bin.
// Return arrival bins per SiPM fibre and a PE total and threshold time per PMT tower.

#include "PostProcess.hh"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace hidra::digitizer {
using pipeline::Require;
namespace {
using TimeBins = std::map<int, Long64_t>;

double ArrivalTime(int bin, const Binning& time) {
    // Includes the centres of the two bins just outside the time window.
    return time.start + (bin - 0.5) * time.width;
}

double Distance(int bin, const Binning& distance) {
    // Underflow and overflow represent the nearest physical edge.
    const double position = std::clamp(bin - 0.5, 0., double(distance.count));
    return std::max(0., distance.start + position * distance.width);
}

int SurvivingPE(TRandom3& random, int pe, double distance, const Response& response, double generated) {
    // Independent yield selection and light losses combine in one binomial draw.
    const double thinning = response.yield / generated;
    const double attenuation = response.attenuate ? std::exp(-distance / response.length_mm) : 1.;
    const double survival = thinning * attenuation;
    // Certain outcomes need no random draw, so they leave the random stream unchanged.
    if (survival == 0.)
        return 0;
    if (survival == 1.)
        return pe;
    return random.Binomial(pe, survival);
}

void CheckBinning(const Binning& bins) {
    Require(std::isfinite(bins.start) && std::isfinite(bins.width) && bins.width > 0 && bins.count > 0 &&
                bins.count < std::numeric_limits<int>::max(),
            "invalid SD binning");
}
} // namespace

PostProcessor::PostProcessor(const PostSettings& settings, const pipeline::Geometry& geometry,
                             double generatedScin, double generatedCher)
    : settings(settings), geometry(geometry), generatedScin(generatedScin), generatedCher(generatedCher),
      random(settings.seed) {
    // Thinning can discard stored PE but cannot generate additional ones.
    Require(settings.pmtScin.yield <= generatedScin && settings.sipmScin.yield <= generatedScin,
            "scintillation target exceeds generated yield of " + std::to_string(generatedScin) + " PE/MeV");
    Require(settings.pmtCher.yield <= generatedCher && settings.sipmCher.yield <= generatedCher,
            "Cherenkov target exceeds generated yield of " + std::to_string(generatedCher) + " PE/photon");
}

ProcessedEvent PostProcessor::Process(const RawEvent& event) {
    CheckBinning(event.time);
    CheckBinning(event.distance);
    ProcessedEvent result;
    result.scintillation = ProcessSignal(event.scintillation, event, false);
    result.cherenkov = ProcessSignal(event.cherenkov, event, true);
    return result;
}

Signal PostProcessor::ProcessSignal(const std::vector<Cell>& cells, const RawEvent& event, bool cher) {
    Signal result;
    std::vector<TimeBins> towers(geometry.active);
    std::map<std::pair<int, int>, TimeBins> fibres;
    // Both readouts start from the same yield for a given fibre type.
    const double generated = cher ? generatedCher : generatedScin;
    const auto& pmtResponse = cher ? settings.pmtCher : settings.pmtScin;
    const auto& sipmResponse = cher ? settings.sipmCher : settings.sipmScin;

    for (const Cell& cell : cells) {
        Require(cell.tower >= 0 && cell.tower < geometry.active && cell.fibre >= 0 &&
                    cell.fibre < geometry.columns * geometry.rows / 2,
                "invalid SD tower or fibre ID");
        Require(cell.arrivalBin >= 0 && cell.arrivalBin <= event.time.count + 1 && cell.distanceBin >= 0 &&
                    cell.distanceBin <= event.distance.count + 1,
                "invalid SD bin");
        Require(cell.pe > 0, "expected positive SD PE count");

        // The SD already applied Birks quenching and propagation time.
        // Thin and attenuate before merging contributions from different distances.
        const bool sipm = geometry.IsSiPM(cell.tower);
        const double distance = Distance(cell.distanceBin, event.distance);
        const auto& response = sipm ? sipmResponse : pmtResponse;
        const int pe = SurvivingPE(random, cell.pe, distance, response, generated);
        if (!pe)
            continue;
        // Keep individual SiPM fibres and sum PMT fibres by tower at each arrival time.
        if (sipm) {
            fibres[{cell.tower, cell.fibre}][cell.arrivalBin] += pe;
            result.sipmPE += pe;
        } else {
            towers[cell.tower][cell.arrivalBin] += pe;
            result.pmtPE += pe;
        }
    }

    // Ordered maps preserve a stable channel order and chronological bins.
    for (const auto& [channel, bins] : fibres) {
        const auto [tower, fibre] = channel;
        const auto [x, y] = geometry.Position(tower, fibre, cher);
        auto& sipm = result.sipm;
        sipm.towers.push_back(tower);
        sipm.fibres.push_back(fibre);
        sipm.x.push_back(x);
        sipm.y.push_back(y);
        // Each fibre has parallel lists of occupied arrival times and their PE counts.
        sipm.counts.emplace_back();
        sipm.times.emplace_back();
        for (const auto& [bin, pe] : bins) {
            sipm.counts.back().push_back(pe);
            sipm.times.back().push_back(ArrivalTime(bin, event.time));
        }
    }

    // PMTs include quiet towers. ToA is the first cumulative threshold crossing.
    for (int tower = 0; tower < geometry.active; ++tower) {
        if (geometry.IsSiPM(tower))
            continue;
        Long64_t total = 0;
        double time = std::numeric_limits<double>::quiet_NaN();
        for (const auto& [bin, pe] : towers[tower]) {
            total += pe;
            if (std::isnan(time) && total >= settings.threshold)
                time = ArrivalTime(bin, event.time);
        }
        result.pmt.towers.push_back(tower);
        result.pmt.counts.push_back(total);
        result.pmt.times.push_back(time);
    }
    result.totalPE = result.pmtPE + result.sipmPE;
    return result;
}
} // namespace hidra::digitizer
