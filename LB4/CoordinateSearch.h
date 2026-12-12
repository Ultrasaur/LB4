#ifndef COORDINATE_SEARCH_H
#define COORDINATE_SEARCH_H

// Finds the lowest-objective stationary minimum among the seven bounded
// inside/outside regions formed by the three measurement circles.
// Each region gets its own constrained coordinate search; each 1D derivative
// root is solved with the safeguarded chord method.
bool coordinateSearch(const double beaconX[3],
                      const double beaconY[3],
                      const double distances[3],
                      double& x, double& y,
                      double epsilon = 1e-6,
                      int maxIterations = 1000);

#endif
