#include "CoordinateSearch.h"
#include "NonlinearEquation.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>

namespace
{
struct Circle { double x, y, r; };
struct Point { double x, y; };

const double PI = 3.14159265358979323846;

int regionMask(double x, double y, const Circle circles[3])
{
    int mask = 0;
    for (int i = 0; i < 3; ++i)
    {
        const double dx = x - circles[i].x;
        const double dy = y - circles[i].y;
        if (dx * dx + dy * dy < circles[i].r * circles[i].r)
            mask |= (1 << i);
    }
    return mask;
}

double marginAt(double x, double y, const Circle circles[3])
{
    double margin = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 3; ++i)
    {
        const double dx = x - circles[i].x;
        const double dy = y - circles[i].y;
        margin = std::min(margin, std::fabs(std::sqrt(dx * dx + dy * dy) - circles[i].r));
    }
    return margin;
}

void addCircleIntersections(const Circle& a, const Circle& b,
                            std::vector<double>& angles)
{
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    const double d = std::sqrt(dx * dx + dy * dy);
    if (d < 1e-12 || d > a.r + b.r || d < std::fabs(a.r - b.r)) return;

    const double along = (a.r * a.r - b.r * b.r + d * d) / (2.0 * d);
    double h2 = a.r * a.r - along * along;
    if (h2 < -1e-9) return;
    if (h2 < 0.0) h2 = 0.0;
    const double h = std::sqrt(h2);
    const double baseX = a.x + along * dx / d;
    const double baseY = a.y + along * dy / d;
    const double offX = -dy * h / d;
    const double offY = dx * h / d;

    const Point p1 = {baseX + offX, baseY + offY};
    const Point p2 = {baseX - offX, baseY - offY};
    angles.push_back(std::atan2(p1.y - a.y, p1.x - a.x));
    if (h > 1e-10)
        angles.push_back(std::atan2(p2.y - a.y, p2.x - a.x));
}

// One representative point is generated for every non-empty bounded
// inside/outside signature of the three measurement circles.
void buildRegionSeeds(const Circle circles[3], Point seeds[8], bool hasSeed[8])
{
    for (int i = 0; i < 8; ++i) hasSeed[i] = false;
    double bestMargin[8];
    for (int i = 0; i < 8; ++i) bestMargin[i] = -1.0;

    double scale = 1.0;
    for (int i = 0; i < 3; ++i) scale = std::max(scale, circles[i].r);
    const double offsets[] = {1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.35};

    for (int c = 0; c < 3; ++c)
    {
        std::vector<double> angles;
        for (int other = 0; other < 3; ++other)
            if (other != c) addCircleIntersections(circles[c], circles[other], angles);
        if (angles.size() < 2) continue;
        std::sort(angles.begin(), angles.end());

        for (std::size_t k = 0; k < angles.size(); ++k)
        {
            double a0 = angles[k];
            double a1 = angles[(k + 1) % angles.size()];
            if (k + 1 == angles.size()) a1 += 2.0 * PI;
            const double angle = 0.5 * (a0 + a1);
            const double ux = std::cos(angle), uy = std::sin(angle);
            for (int side = -1; side <= 1; side += 2)
            {
                for (std::size_t q = 0; q < sizeof(offsets) / sizeof(offsets[0]); ++q)
                {
                    const double radius = circles[c].r + side * offsets[q] * scale;
                    if (radius <= 0.0) continue;
                    const double x = circles[c].x + radius * ux;
                    const double y = circles[c].y + radius * uy;
                    const int mask = regionMask(x, y, circles);
                    if (mask == 0) continue; // the unbounded outside region
                    const double margin = marginAt(x, y, circles);
                    if (margin > bestMargin[mask])
                    {
                        bestMargin[mask] = margin;
                        seeds[mask] = Point{x, y};
                        hasSeed[mask] = true;
                    }
                }
            }
        }
    }
}

double objective(double x, double y, const Circle circles[3])
{
    double sum = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        const double dx = x - circles[i].x;
        const double dy = y - circles[i].y;
        const double residual = std::sqrt(dx * dx + dy * dy) - circles[i].r;
        sum += residual * residual;
    }
    return sum;
}

double derivative(double value, double fixed, const Circle circles[3], bool solveX)
{
    double result = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        const double dv = value - (solveX ? circles[i].x : circles[i].y);
        const double df = fixed - (solveX ? circles[i].y : circles[i].x);
        const double range = std::max(std::sqrt(dv * dv + df * df), 1e-12);
        result += (range - circles[i].r) * dv / range;
    }
    return result;
}

bool findDerivativeRoot(const std::function<double(double)>& f,
                        double center, double& root)
{
    const double fc = f(center);
    if (!std::isfinite(fc)) return false;
    if (std::fabs(fc) < 1e-9) { root = center; return true; }
    double step = 1.0;
    for (int k = 0; k < 60; ++k)
    {
        double left = center, right = center;
        if (fc > 0.0) left = center - step;
        else right = center + step;
        const double fl = f(left), fr = f(right);
        if (!std::isfinite(fl) || !std::isfinite(fr)) return false;
        if ((fl <= 0.0 && fr >= 0.0) || (fl >= 0.0 && fr <= 0.0))
            return chordMethod(f, left, right, root, 1e-9, 1000);
        step *= 2.0;
    }
    return false;
}

bool optimizeFromSeed(const Circle circles[3], Point start,
                      Point& result, double& resultValue)
{
    double x = start.x, y = start.y;
    double previous = objective(x, y, circles);
    for (int iteration = 0; iteration < 1000; ++iteration)
    {
        const double oldX = x, oldY = y;
        const std::function<double(double)> dx = [&](double v) {
            return derivative(v, y, circles, true);
        };
        double newX = x;
        if (!findDerivativeRoot(dx, x, newX)) return false;
        x = newX;

        const std::function<double(double)> dy = [&](double v) {
            return derivative(v, x, circles, false);
        };
        double newY = y;
        if (!findDerivativeRoot(dy, y, newY)) return false;
        y = newY;

        const double current = objective(x, y, circles);
        if (!std::isfinite(current) || current > previous + 1e-8 * std::max(1.0, previous))
            return false;
        if (std::max(std::fabs(x - oldX), std::fabs(y - oldY)) < 1e-7)
        {
            const double gx = derivative(x, y, circles, true);
            const double gy = derivative(y, x, circles, false);
            if (std::sqrt(gx * gx + gy * gy) > 1e-5) return false;
            result = Point{x, y};
            resultValue = current;
            return true;
        }
        previous = current;
    }
    return false;
}
}

bool coordinateSearch(const double beaconX[3], const double beaconY[3],
                      const double distances[3], double& x, double& y,
                      double epsilon, int maxIterations)
{
    (void)epsilon;
    (void)maxIterations;
    Circle circles[3];
    for (int i = 0; i < 3; ++i)
    {
        if (!std::isfinite(beaconX[i]) || !std::isfinite(beaconY[i]) ||
            !std::isfinite(distances[i]) || distances[i] <= 0.0)
            return false;
        circles[i] = Circle{beaconX[i], beaconY[i], distances[i]};
    }

    Point seeds[8];
    bool hasSeed[8];
    buildRegionSeeds(circles, seeds, hasSeed);

    bool found = false;
    double bestValue = std::numeric_limits<double>::infinity();
    Point bestPoint = {0.0, 0.0};

    // Seven independent starts: one representative point from each non-empty bounded circle-arrangement region.
    for (int mask = 1; mask < 8; ++mask)
    {
        if (!hasSeed[mask]) continue;
        Point candidate;
        double candidateValue = 0.0;
        if (optimizeFromSeed(circles, seeds[mask], candidate, candidateValue) &&
            candidateValue < bestValue)
        {
            bestValue = candidateValue;
            bestPoint = candidate;
            found = true;
        }
    }

    if (!found) return false;
    x = bestPoint.x;
    y = bestPoint.y;
    return true;
}
