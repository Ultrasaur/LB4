#ifndef STATIONARY_POINTS_H
#define STATIONARY_POINTS_H

#include <vector>

struct StationaryPoint2D
{
    double x;
    double y;
    double value;
    double eigenvalue1;
    double eigenvalue2;
    // -1 = local maximum, 0 = saddle/degenerate, 1 = local minimum
    int classification;
};

struct CurvePoint2D
{
    double x;
    double y;
};

// Finds stationary points of the squared range-residual objective by
// multi-start Newton solution of grad(F) = 0.
bool findStationaryPoints(const double beaconX[3],
                          const double beaconY[3],
                          const double distances[3],
                          std::vector<StationaryPoint2D>& points);

// Warm-started variant for sequential measurements. Every call uses the same
// dense 17x17 global grid using Newton's method; previous roots and their perturbations are
// additional seeds, never a substitute for global coverage.
bool findStationaryPoints(const double beaconX[3],
                          const double beaconY[3],
                          const double distances[3],
                          std::vector<StationaryPoint2D>& points,
                          const std::vector<StationaryPoint2D>& previous);

// If exactly one local minimum is found, returns that minimum.
// If several minima are found, selects the saddle with the smallest F and
// constructs a C1 piecewise-cubic Hermite curve through that saddle and the
// two minima on opposite sides of its negative-eigenvalue direction. The
// saddle eigenvector defines the shared tangent. This is geometric
// interpolation, not gradient-flow tracing. For each minimum, F is the sum
// of squared range residuals and w=1/(F+1e-9). The weighted coordinate mean
// of all minima is projected onto that curve. With one minimum, that minimum
// itself is returned.
bool findCentralCurvePoint(const double beaconX[3],
                           const double beaconY[3],
                           const double distances[3],
                           CurvePoint2D& selected,
                           std::vector<CurvePoint2D>* curve = 0);

class StationaryPointTracker
{
public:
    bool findCentralCurvePoint(const double beaconX[3],
                               const double beaconY[3],
                               const double distances[3],
                               CurvePoint2D& selected,
                               std::vector<CurvePoint2D>* curve = 0);
    void reset();
private:
    std::vector<StationaryPoint2D> previous_;
};

#endif
