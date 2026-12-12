#include "CoordinateSearch.h"
#include "StationaryPoints.h"

#include <limits>
#include <vector>

// Compatibility fallback: use the same multi-start Newton solver as the
// primary stationary-point search, then return its lowest-error local minimum.
// No coordinate-descent or other optimization procedure is used here.
bool newtonMinimumSearch(const double beaconX[3], const double beaconY[3],
                         const double distances[3], double& x, double& y)
{
    std::vector<StationaryPoint2D> points;
    if (!findStationaryPoints(beaconX, beaconY, distances, points))
        return false;

    std::size_t best = points.size();
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        if (points[i].classification != 1) continue;
        if (best == points.size() || points[i].value < points[best].value)
            best = i;
    }
    if (best == points.size()) return false;

    x = points[best].x;
    y = points[best].y;
    return true;
}
