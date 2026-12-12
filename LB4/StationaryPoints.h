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
// multi-start damped least-squares solution of grad(F) = 0.
bool findStationaryPoints(const double beaconX[3],
                          const double beaconY[3],
                          const double distances[3],
                          std::vector<StationaryPoint2D>& points);

// Warm-started variant for sequential measurements. Previous roots are used
// as seeds together with a coarser global grid.
bool findStationaryPoints(const double beaconX[3],
                          const double beaconY[3],
                          const double distances[3],
                          std::vector<StationaryPoint2D>& points,
                          const std::vector<StationaryPoint2D>& previous);

// If exactly one local minimum is found, returns that minimum.
// If several minima are found, traces every open curve whose saddle branches
// connect distinct minima, computes the inverse-objective weighted mean of all
// minima, and projects that target onto the nearest constructed curve.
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
