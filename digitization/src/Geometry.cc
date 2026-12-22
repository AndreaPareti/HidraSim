// Use the recorded module map to identify SiPM towers.
// Convert a tower ID, fibre ID and light type into the sensor position in mm.

#include "Geometry.hh"

namespace hidra::pipeline {
bool Geometry::IsSiPM(int tower) const {
    return std::find(sipm.begin(), sipm.end(), tower) != sipm.end();
}

// Decode a fibre copy number in the detector plane, before platform shifts and tilts.
std::pair<double, double> Geometry::Position(int towerID, int fiberID, bool isCher) const {
    const auto& g = *this;
    double x_mm, y_mm;
    const int rowsPerType = g.rows / 2; // Scin and Cher each occupy alternate rows.
    if (towerID < 0 || towerID >= g.active || fiberID < 0 || fiberID >= g.columns * rowsPerType)
        throw std::runtime_error("invalid tower or fibre ID");
    // Copy IDs enumerate the rows of one signal type within each column.
    const int column = fiberID / rowsPerType;
    const int row = 2 * (fiberID % rowsPerType) + (isCher ? 1 : 0); // Restore even Scin / odd Cher row.
    // Centre-to-centre module spacing differs from the outer polygon dimensions.
    const double pitchX = 2 * g.radius * g.columns;
    const double pitchY = g.packing * g.radius * g.rows;
    const double moduleWidth = (2 * g.columns + 1) * g.radius; // Extra radius accommodates staggered rows.
    // Same factor as sq3m1 in the Geant4 geometry: packing approximates sqrt(3).
    // Use the saved value (currently 1.733), preserving the simulated dimensions.
    const double packingOverThree = g.packing / 3.; // Dimensionless; approximately 1/sqrt(3).
    const double moduleHeight = (g.rows - 1.) * g.packing * g.radius +
                                4 * g.radius * packingOverThree; // Row span + polygon end margins.
    const double localX = moduleWidth / 2 - g.radius - 2 * g.radius * column -
                          (isCher ? g.radius : 0.); // Cher rows shift left by one radius.
    // The first row centre is 2*radius*packingOverThree above the lower polygon edge.
    const double localY =
        -moduleHeight / 2 + g.radius + g.packing * g.radius * row + g.radius * (2 * packingOverThree - 1.);
    // The module map runs toward negative x with column and positive y with row.
    const double centreX = (g.rotated ? pitchY : pitchX) * ((g.nx - 1.) / 2 - moduleColumn[towerID]);
    const double centreY = (g.rotated ? pitchX : pitchY) * (moduleRow[towerID] - (g.ny - 1.) / 2);
    if (g.rotated) { // Intrinsic +90-degree module rotation: (x,y) -> (-y,x).
        x_mm = centreX - localY;
        y_mm = centreY + localX;
    } else {
        // Keep legacy arithmetic ordering for bit-identical sensor coordinates.
        x_mm = centreX + moduleWidth / 2. - g.radius - 2. * g.radius * column - (isCher ? g.radius : 0.);
        y_mm = centreY - moduleHeight / 2. + g.radius + g.packing * g.radius * row +
               g.radius * (2. * packingOverThree - 1.);
    }
    return {x_mm, y_mm};
}
} // namespace hidra::pipeline
