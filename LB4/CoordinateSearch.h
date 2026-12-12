#ifndef COORDINATE_SEARCH_H
#define COORDINATE_SEARCH_H

// Fallback used when the central Hermite curve cannot be constructed.
// It runs the multi-start Newton stationary-point solver and returns the
// lowest-error local minimum. The legacy filename is retained for compatibility.
bool newtonMinimumSearch(const double beaconX[3],
                         const double beaconY[3],
                         const double distances[3],
                         double& x, double& y);

#endif
