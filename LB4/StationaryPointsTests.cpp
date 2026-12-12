#include "StationaryPoints.h"
#include "CoordinateSearch.h"
#include "NonlinearEquation.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

namespace
{
double distance(double ax, double ay, double bx, double by)
{
    return std::hypot(ax - bx, ay - by);
}

double projectDistanceSquared(double px, double py,
                              const CurvePoint2D& a,
                              const CurvePoint2D& b,
                              CurvePoint2D& projection)
{
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double length2 = dx * dx + dy * dy;
    double t = length2 > 1e-24
        ? ((px - a.x) * dx + (py - a.y) * dy) / length2 : 0.0;
    t = std::max(0.0, std::min(1.0, t));
    projection = CurvePoint2D{a.x + t * dx, a.y + t * dy};
    const double ex = px - projection.x, ey = py - projection.y;
    return ex * ex + ey * ey;
}

bool containsPoint(const std::vector<StationaryPoint2D>& points,
                   const StationaryPoint2D& target)
{
    for (std::size_t i = 0; i < points.size(); ++i)
        if (distance(points[i].x, points[i].y, target.x, target.y) < 1e-3)
            return true;
    return false;
}
}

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
    double previousValue = -1.0;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        const StationaryPoint2D& p = points[i];
        if (p.classification == 1) ++minima;
        if (p.eigenvalue1 < 0.0 && p.eigenvalue2 > 0.0) ++saddles;
        if (p.value < 0.0 || (i > 0 && p.value + 1e-10 < previousValue))
        {
            std::cerr << "Stationary points are not sorted by objective value\n";
            return 2;
        }
        previousValue = p.value;
        std::cout << "stationary: " << p.x << "; " << p.y
                  << "; F=" << p.value
                  << "; eigenvalues=" << p.eigenvalue1
                  << ", " << p.eigenvalue2
                  << "; type=" << p.classification << '\n';
    }

    if (minima < 2 || saddles < 1)
    {
        std::cerr << "Expected at least two minima and one saddle; got "
                  << minima << " minima and " << saddles << " saddles\n";
        return 3;
    }

    // The fallback must use the same Newton stationary-point search and
    // return the lowest-error minimum, not perform coordinate descent.
    double fallbackX = 0.0, fallbackY = 0.0;
    if (!newtonMinimumSearch(bx, by, distances, fallbackX, fallbackY))
    {
        std::cerr << "Newton minimum fallback failed\n";
        return 15;
    }
    std::size_t bestMinimum = points.size();
    for (std::size_t i = 0; i < points.size(); ++i)
        if (points[i].classification == 1 &&
            (bestMinimum == points.size() ||
             points[i].value < points[bestMinimum].value))
            bestMinimum = i;
    if (bestMinimum == points.size() ||
        distance(fallbackX, fallbackY,
                 points[bestMinimum].x, points[bestMinimum].y) > 1e-6)
    {
        std::cerr << "Newton fallback did not return the lowest-error minimum\n";
        return 16;
    }

    // The one-dimensional solver is the chord method itself: it must solve
    // a bracketed equation without a bisection fallback.
    double chordRoot = 0.0;
    const std::function<double(double)> chordEquation =
        [](double value) { return value * value - 2.0; };
    if (!chordMethod(chordEquation, 1.0, 2.0, chordRoot, 1e-10, 1000) ||
        std::fabs(chordRoot - std::sqrt(2.0)) > 1e-8)
    {
        std::cerr << "Pure chord-method regression test failed\n";
        return 17;
    }

    CurvePoint2D selected;
    std::vector<CurvePoint2D> curve;
    if (!findCentralCurvePoint(bx, by, distances, selected, &curve))
    {
        std::cerr << "Could not construct the Hermite curve through the selected saddle and minima\n";
        return 4;
    }
    if (curve.size() != 101 || !std::isfinite(selected.x) ||
        !std::isfinite(selected.y))
    {
        std::cerr << "Central curve result is invalid\n";
        return 5;
    }

    // The curve must pass through the lowest-error saddle, and no other
    // saddle may be used as a starting point.
    std::size_t bestSaddle = points.size();
    int saddleCount = 0;
    for (std::size_t i = 0; i < points.size(); ++i)
        if (points[i].eigenvalue1 < 0.0 && points[i].eigenvalue2 > 0.0)
        {
            ++saddleCount;
            if (bestSaddle == points.size() ||
                points[i].value < points[bestSaddle].value)
                bestSaddle = i;
        }
    if (saddleCount < 2 || bestSaddle == points.size())
    {
        std::cerr << "Test data must contain multiple saddles\n";
        return 12;
    }
    bool containsBestSaddle = false;
    for (std::size_t i = 0; i < curve.size(); ++i)
        if (distance(curve[i].x, curve[i].y,
                     points[bestSaddle].x, points[bestSaddle].y) < 1e-8)
            containsBestSaddle = true;
    if (!containsBestSaddle)
    {
        std::cerr << "Hermite curve does not pass through the lowest-error saddle\n";
        return 13;
    }

    // The Hermite interpolant must begin and end at two distinct minima.
    // The selected saddle is the shared midpoint sample (index 50).
    if (distance(curve.front().x, curve.front().y,
                 curve.back().x, curve.back().y) < 1e-6 ||
        distance(curve[50].x, curve[50].y,
                 points[bestSaddle].x, points[bestSaddle].y) > 1e-8)
    {
        std::cerr << "Hermite curve endpoints or saddle sample are invalid\n";
        return 14;
    }

    // Independently reproduce the agreed inverse-objective weighted target:
    // w_i = 1/(F_i + 1e-9), target = sum(w_i * M_i)/sum(w_i).
    // The returned coordinate must be the nearest projection of that target
    // onto the returned polyline (within numerical tolerance).
    double weightedX = 0.0, weightedY = 0.0, weightSum = 0.0;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
        if (points[i].classification != 1) continue;
        const double weight = 1.0 / (points[i].value + 1e-9);
        weightedX += weight * points[i].x;
        weightedY += weight * points[i].y;
        weightSum += weight;
    }
    const double targetX = weightedX / weightSum;
    const double targetY = weightedY / weightSum;
    double bestDistance = std::numeric_limits<double>::infinity();
    CurvePoint2D expected = selected;
    for (std::size_t i = 1; i < curve.size(); ++i)
    {
        CurvePoint2D projection;
        const double d2 = projectDistanceSquared(
            targetX, targetY, curve[i - 1], curve[i], projection);
        if (d2 < bestDistance)
        {
            bestDistance = d2;
            expected = projection;
        }
    }
    if (distance(selected.x, selected.y, expected.x, expected.y) > 1e-5)
    {
        std::cerr << "Selected point does not match inverse-objective projection\n";
        return 6;
    }

    std::cout << "minima=" << minima << ", saddles=" << saddles
              << ", returned curve points=" << curve.size()
              << ", weighted target=" << targetX << "; " << targetY
              << ", selected=" << selected.x << "; " << selected.y << '\n';

    // Warm-started search must retain every root found by the same dense
    // global grid on the next sample; warm starts may add roots, not hide them.
    const double nextDistances[3] = {
        31.4495958555067, 13.6389256653111, 31.2009537081907
    };
    std::vector<StationaryPoint2D> coldNext;
    if (!findStationaryPoints(bx, by, nextDistances, coldNext))
    {
        std::cerr << "Cold search failed on the second D41 sample\n";
        return 7;
    }
    StationaryPointTracker tracker;
    CurvePoint2D tracked;
    if (!tracker.findCentralCurvePoint(bx, by, distances, tracked) ||
        !tracker.findCentralCurvePoint(bx, by, nextDistances, tracked))
    {
        std::cerr << "Tracker failed on consecutive D41 samples\n";
        return 8;
    }
    std::vector<StationaryPoint2D> warmNext;
    if (!findStationaryPoints(bx, by, nextDistances, warmNext, points))
    {
        std::cerr << "Warm search failed on the second D41 sample\n";
        return 9;
    }
    for (std::size_t i = 0; i < coldNext.size(); ++i)
        if (!containsPoint(warmNext, coldNext[i]))
        {
            std::cerr << "Warm search omitted a root found by dense global search\n";
            return 10;
        }

    // Exact-range synthetic sample: when the solver reports a single minimum,
    // the representative point must be that minimum itself (not a midpoint).
    const double knownX = 10.0, knownY = 12.0;
    const double exactDistances[3] = {
        distance(knownX, knownY, bx[0], by[0]),
        distance(knownX, knownY, bx[1], by[1]),
        distance(knownX, knownY, bx[2], by[2])
    };
    std::vector<StationaryPoint2D> exactPoints;
    if (findStationaryPoints(bx, by, exactDistances, exactPoints))
    {
        int exactMinima = 0;
        StationaryPoint2D onlyMinimum = {};
        for (std::size_t i = 0; i < exactPoints.size(); ++i)
            if (exactPoints[i].classification == 1)
            {
                ++exactMinima;
                onlyMinimum = exactPoints[i];
            }
        if (exactMinima == 1)
        {
            CurvePoint2D exactSelected;
            if (!findCentralCurvePoint(bx, by, exactDistances, exactSelected) ||
                distance(exactSelected.x, exactSelected.y,
                         onlyMinimum.x, onlyMinimum.y) > 1e-6)
            {
                std::cerr << "Single-minimum case did not return the minimum itself\n";
                return 11;
            }
        }
    }

    std::cout << "All stationary-point regression checks passed\n";
    return 0;
}
