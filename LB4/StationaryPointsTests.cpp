#include "StationaryPoints.h"

#include <cmath>
#include <iostream>
#include <vector>

int main()
{
    const double bx[3] = {1.0, 15.0, 45.0};
    const double by[3] = {2.0, 30.0, 15.0};
    const double distances[3] = {
        29.4798820125447, 22.0431861665561, 35.7096676719701
    };

    std::vector<StationaryPoint2D> points;
    if (!findStationaryPoints(bx, by, distances, points))
    {
        std::cerr << "No stationary points found\n";
        return 1;
    }

    int minima = 0, saddles = 0;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        if (points[i].classification == 1) ++minima;
        if (points[i].eigenvalue1 < 0.0 && points[i].eigenvalue2 > 0.0) ++saddles;
        std::cout << "stationary: " << points[i].x << "; " << points[i].y
                  << "; F=" << points[i].value
                  << "; eigenvalues=" << points[i].eigenvalue1
                  << ", " << points[i].eigenvalue2 << '\n';
    }

    if (minima < 2 || saddles < 1)
    {
        std::cerr << "Expected at least two minima and one saddle; got "
                  << minima << " minima and " << saddles << " saddles\n";
        return 2;
    }

    CurvePoint2D central;
    std::vector<CurvePoint2D> curve;
    if (!findCentralCurvePoint(bx, by, distances, central, &curve))
    {
        std::cerr << "Could not construct a central curve between minima\n";
        return 3;
    }
    if (curve.size() < 3 || !std::isfinite(central.x) || !std::isfinite(central.y))
    {
        std::cerr << "Central curve result is invalid\n";
        return 4;
    }

    std::cout << "central point: " << central.x << "; " << central.y
              << " (curve points: " << curve.size() << ")\n";

    // Verify sequential tracking across a changed measurement geometry.
    StationaryPointTracker tracker;
    CurvePoint2D tracked;
    if (!tracker.findCentralCurvePoint(bx, by, distances, tracked))
    {
        std::cerr << "Tracker failed on its initial sample\n";
        return 5;
    }
    const double nextDistances[3] = {
        31.4495958555067, 13.6389256653111, 31.2009537081907
    };
    if (!tracker.findCentralCurvePoint(bx, by, nextDistances, tracked))
    {
        std::vector<StationaryPoint2D> nextPoints;
        findStationaryPoints(bx, by, nextDistances, nextPoints);
        std::cerr << "Tracker failed on the second D41 sample; roots="
                  << nextPoints.size() << '\\n';
        for (std::size_t i = 0; i < nextPoints.size(); ++i)
            std::cerr << "next stationary: " << nextPoints[i].x << "; "
                      << nextPoints[i].y << "; F=" << nextPoints[i].value
                      << "; type=" << nextPoints[i].classification
                      << "; eigenvalues=" << nextPoints[i].eigenvalue1
                      << ", " << nextPoints[i].eigenvalue2 << '\\n';
        return 6;
    }
    std::cout << "tracker second sample: " << tracked.x << "; " << tracked.y << '\\n';
    return 0;
}
