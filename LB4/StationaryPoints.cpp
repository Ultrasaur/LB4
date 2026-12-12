#include "StationaryPoints.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace
{
struct Vec2 { double x, y; };
struct Evaluation { double value; Vec2 gradient; double h00, h01, h11; };

double norm(Vec2 v) { return std::sqrt(v.x * v.x + v.y * v.y); }

bool evaluate(Vec2 p, const double bx[3], const double by[3],
              const double d[3], Evaluation& e)
{
    e.value = 0.0;
    e.gradient = Vec2{0.0, 0.0};
    e.h00 = e.h01 = e.h11 = 0.0;
    for (int i = 0; i < 3; ++i)
    {
        const double vx = p.x - bx[i], vy = p.y - by[i];
        const double r2 = vx * vx + vy * vy;
        if (r2 < 1e-20) return false;
        const double r = std::sqrt(r2);
        const double residual = r - d[i];
        e.value += 0.5 * residual * residual;
        e.gradient.x += residual * vx / r;
        e.gradient.y += residual * vy / r;
        const double c = 1.0 - d[i] / r;
        const double k = d[i] / (r2 * r);
        e.h00 += c + k * vx * vx;
        e.h01 += k * vx * vy;
        e.h11 += c + k * vy * vy;
    }
    return std::isfinite(e.value) && std::isfinite(e.gradient.x) &&
           std::isfinite(e.gradient.y) && std::isfinite(e.h00) &&
           std::isfinite(e.h01) && std::isfinite(e.h11);
}

bool solveFromSeed(Vec2 seed, const double bx[3], const double by[3],
                   const double d[3], double scale, Vec2& answer)
{
    Vec2 p = seed;
    Evaluation e;
    if (!evaluate(p, bx, by, d, e)) return false;
    double lambda = 1e-6;
    const double tolerance = 1e-8 * (1.0 + scale);

    for (int iteration = 0; iteration < 250; ++iteration)
    {
        const double gnorm = norm(e.gradient);
        if (gnorm <= tolerance) { answer = p; return true; }

        // Levenberg damping is applied to the normal equations for the
        // two-component equation grad(F)=0, so indefinite Hessians are allowed.
        const double a = e.h00 * e.h00 + e.h01 * e.h01 + lambda;
        const double b = e.h01 * (e.h00 + e.h11);
        const double c = e.h01 * e.h01 + e.h11 * e.h11 + lambda;
        const double rhs0 = -(e.h00 * e.gradient.x + e.h01 * e.gradient.y);
        const double rhs1 = -(e.h01 * e.gradient.x + e.h11 * e.gradient.y);
        const double det = a * c - b * b;
        if (!std::isfinite(det) || std::fabs(det) < 1e-24)
        {
            lambda *= 10.0;
            if (lambda > 1e12) return false;
            continue;
        }
        const Vec2 step = Vec2{(rhs0 * c - b * rhs1) / det,
                               (a * rhs1 - b * rhs0) / det};
        if (!std::isfinite(step.x) || !std::isfinite(step.y)) return false;

        bool accepted = false;
        for (int backtrack = 0; backtrack < 18; ++backtrack)
        {
            const double factor = std::ldexp(1.0, -backtrack);
            Vec2 candidate = Vec2{p.x + factor * step.x, p.y + factor * step.y};
            Evaluation next;
            if (evaluate(candidate, bx, by, d, next) &&
                norm(next.gradient) < gnorm)
            {
                p = candidate;
                e = next;
                lambda = std::max(1e-12, lambda * 0.3);
                accepted = true;
                break;
            }
        }
        if (!accepted)
        {
            lambda *= 10.0;
            if (lambda > 1e12) return false;
        }
    }
    if (evaluate(p, bx, by, d, e) && norm(e.gradient) <= 10.0 * tolerance)
    {
        answer = p;
        return true;
    }
    return false;
}

bool addUnique(std::vector<StationaryPoint2D>& points, Vec2 p,
               const double bx[3], const double by[3], const double d[3],
               double scale)
{
    for (std::size_t i = 0; i < points.size(); ++i)
        if (std::hypot(points[i].x - p.x, points[i].y - p.y) < 1e-4 * (1.0 + scale))
            return false;

    Evaluation e;
    if (!evaluate(p, bx, by, d, e)) return false;
    const double trace = e.h00 + e.h11;
    const double disc = std::sqrt(std::max(0.0,
        (e.h00 - e.h11) * (e.h00 - e.h11) + 4.0 * e.h01 * e.h01));
    const double l1 = 0.5 * (trace - disc);
    const double l2 = 0.5 * (trace + disc);
    const double threshold = 1e-7 * std::max(1.0, std::max(std::fabs(l1), std::fabs(l2)));
    int type = 0;
    if (l1 > threshold) type = 1;
    else if (l2 < -threshold) type = -1;
    points.push_back(StationaryPoint2D{p.x, p.y, 2.0 * e.value, l1, l2, type});
    return true;
}

bool descend(Vec2 start, const double bx[3], const double by[3],
             const double d[3], double scale, std::vector<Vec2>& path,
             Vec2& endpoint)
{
    Vec2 p = start;
    Evaluation e;
    if (!evaluate(p, bx, by, d, e)) return false;
    path.clear();
    path.push_back(p);
    const double tolerance = 2e-7 * (1.0 + scale);

    for (int iteration = 0; iteration < 6000; ++iteration)
    {
        const double gnorm = norm(e.gradient);
        if (gnorm < tolerance && iteration > 8)
        {
            endpoint = p;
            return true;
        }

        double step = std::min(1.0, 0.5 * scale / std::max(gnorm, 1e-12));
        bool accepted = false;
        for (int backtrack = 0; backtrack < 30; ++backtrack)
        {
            Vec2 candidate = Vec2{p.x - step * e.gradient.x,
                                  p.y - step * e.gradient.y};
            Evaluation next;
            if (evaluate(candidate, bx, by, d, next) &&
                next.value < e.value - 1e-14 * std::max(1.0, e.value))
            {
                p = candidate;
                e = next;
                accepted = true;
                if (path.size() < 10000) path.push_back(p);
                break;
            }
            step *= 0.5;
        }
        if (!accepted) break;
    }
    if (norm(e.gradient) < 5.0 * tolerance)
    {
        endpoint = p;
        return true;
    }
    return false;
}

double segmentDistanceSquared(Vec2 p, Vec2 a, Vec2 b, Vec2& projection)
{
    const double dx = b.x - a.x, dy = b.y - a.y;
    const double length2 = dx * dx + dy * dy;
    double t = length2 > 1e-24 ?
        ((p.x - a.x) * dx + (p.y - a.y) * dy) / length2 : 0.0;
    t = std::max(0.0, std::min(1.0, t));
    projection = Vec2{a.x + t * dx, a.y + t * dy};
    const double ex = p.x - projection.x, ey = p.y - projection.y;
    return ex * ex + ey * ey;
}
}

bool findStationaryPoints(const double bx[3], const double by[3],
                          const double d[3], std::vector<StationaryPoint2D>& points)
{
    const std::vector<StationaryPoint2D> empty;
    return findStationaryPoints(bx, by, d, points, empty);
}

bool findStationaryPoints(const double bx[3], const double by[3],
                          const double d[3], std::vector<StationaryPoint2D>& points,
                          const std::vector<StationaryPoint2D>& previous)
{
    points.clear();
    double maxDistance = 0.0;
    double minX = bx[0], maxX = bx[0], minY = by[0], maxY = by[0];
    for (int i = 0; i < 3; ++i)
    {
        if (!std::isfinite(bx[i]) || !std::isfinite(by[i]) ||
            !std::isfinite(d[i]) || d[i] <= 0.0) return false;
        maxDistance = std::max(maxDistance, d[i]);
        minX = std::min(minX, bx[i]); maxX = std::max(maxX, bx[i]);
        minY = std::min(minY, by[i]); maxY = std::max(maxY, by[i]);
    }
    const double scale = std::max(1.0, maxDistance);
    minX -= maxDistance; maxX += maxDistance;
    minY -= maxDistance; maxY += maxDistance;

    // First sample: dense deterministic grid. Later samples: warm starts from
    // all previously detected roots, local perturbations, and a coarse global
    // grid to retain some ability to discover roots that appear or move.
    const int divisions = previous.empty() ? 10 : 4;
    for (int iy = 0; iy <= divisions; ++iy)
        for (int ix = 0; ix <= divisions; ++ix)
        {
            Vec2 seed = Vec2{
                minX + (maxX - minX) * ix / divisions,
                minY + (maxY - minY) * iy / divisions
            };
            Vec2 stationary;
            if (solveFromSeed(seed, bx, by, d, scale, stationary))
                addUnique(points, stationary, bx, by, d, scale);
        }

    if (!previous.empty())
    {
        const double offset = 0.02 * (1.0 + scale);
        for (std::size_t i = 0; i < previous.size(); ++i)
        {
            const Vec2 root = Vec2{previous[i].x, previous[i].y};
            const Vec2 seeds[5] = {
                root, Vec2{root.x + offset, root.y},
                Vec2{root.x - offset, root.y},
                Vec2{root.x, root.y + offset},
                Vec2{root.x, root.y - offset}
            };
            for (int k = 0; k < 5; ++k)
            {
                Vec2 stationary;
                if (solveFromSeed(seeds[k], bx, by, d, scale, stationary))
                    addUnique(points, stationary, bx, by, d, scale);
            }
        }
    }

    std::sort(points.begin(), points.end(),
        [](const StationaryPoint2D& a, const StationaryPoint2D& b) {
            if (a.value != b.value) return a.value < b.value;
            if (a.x != b.x) return a.x < b.x;
            return a.y < b.y;
        });
    return !points.empty();
}

static bool buildCentralCurvePoint(const double bx[3], const double by[3],
                                  const double d[3], CurvePoint2D& selected,
                                  std::vector<CurvePoint2D>* outputCurve,
                                  const std::vector<StationaryPoint2D>& points);

bool findCentralCurvePoint(const double bx[3], const double by[3],
                           const double d[3], CurvePoint2D& selected,
                           std::vector<CurvePoint2D>* outputCurve)
{
    std::vector<StationaryPoint2D> points;
    if (!findStationaryPoints(bx, by, d, points)) return false;
    return buildCentralCurvePoint(bx, by, d, selected, outputCurve, points);
}

static bool buildCentralCurvePoint(const double bx[3], const double by[3],
                                  const double d[3], CurvePoint2D& selected,
                                  std::vector<CurvePoint2D>* outputCurve,
                                  const std::vector<StationaryPoint2D>& points)
{

    std::vector<std::size_t> minima;
    for (std::size_t i = 0; i < points.size(); ++i)
        if (points[i].classification == 1) minima.push_back(i);
    if (minima.empty()) return false;

    double scale = std::max(d[0], std::max(d[1], d[2]));
    bool found = false;
    double bestSaddleValue = std::numeric_limits<double>::infinity();
    std::vector<Vec2> bestCurve;
    std::size_t bestMinimumA = minima.size(), bestMinimumB = minima.size();
    bool bestUsesSingleMinimum = false;

    for (std::size_t s = 0; s < points.size(); ++s)
    {
        if (points[s].classification != 0 ||
            !(points[s].eigenvalue1 < 0.0 && points[s].eigenvalue2 > 0.0))
            continue;

        // Reconstruct the Hessian's negative-eigenvalue direction.
        Evaluation e;
        Vec2 saddle = Vec2{points[s].x, points[s].y};
        if (!evaluate(saddle, bx, by, d, e)) continue;
        const double lambda = points[s].eigenvalue1;
        Vec2 direction;
        if (std::fabs(e.h01) > 1e-12)
            direction = Vec2{e.h01, lambda - e.h00};
        else
            direction = (e.h00 <= e.h11) ? Vec2{1.0, 0.0} : Vec2{0.0, 1.0};
        const double directionNorm = norm(direction);
        if (directionNorm < 1e-15) continue;
        direction.x /= directionNorm; direction.y /= directionNorm;

        const double offset = 1e-4 * (1.0 + scale);
        std::vector<Vec2> branchA, branchB;
        Vec2 endA, endB;
        if (!descend(Vec2{saddle.x + offset * direction.x,
                          saddle.y + offset * direction.y},
                     bx, by, d, scale, branchA, endA) ||
            !descend(Vec2{saddle.x - offset * direction.x,
                          saddle.y - offset * direction.y},
                     bx, by, d, scale, branchB, endB))
            continue;

        std::size_t minA = minima.size(), minB = minima.size();
        double distA = std::numeric_limits<double>::infinity();
        double distB = std::numeric_limits<double>::infinity();
        for (std::size_t k = 0; k < minima.size(); ++k)
        {
            const StationaryPoint2D& m = points[minima[k]];
            const double da = std::hypot(endA.x - m.x, endA.y - m.y);
            const double db = std::hypot(endB.x - m.x, endB.y - m.y);
            if (da < distA) { distA = da; minA = k; }
            if (db < distB) { distB = db; minB = k; }
        }
        if (minA == minima.size() || minB == minima.size() ||
            distA > 1e-3 * (1.0 + scale) || distB > 1e-3 * (1.0 + scale))
            continue;

        if (points[s].value >= bestSaddleValue) continue;
        std::vector<Vec2> candidate;
        if (minA != minB)
        {
            // Two distinct minima: join both descending branches through the
            // saddle to form the full open minimum-to-minimum curve.
            for (std::size_t i = branchA.size(); i > 0; --i)
                candidate.push_back(branchA[i - 1]);
            candidate.push_back(saddle);
            for (std::size_t i = 0; i < branchB.size(); ++i)
                candidate.push_back(branchB[i]);
            bestUsesSingleMinimum = false;
        }
        else
        {
            // Both branches return to the same minimum. Keep the longer branch
            // as an open minimum-to-saddle curve instead of closing it back
            // onto the minimum.
            const std::vector<Vec2>& branch =
                branchA.size() >= branchB.size() ? branchA : branchB;
            for (std::size_t i = branch.size(); i > 0; --i)
                candidate.push_back(branch[i - 1]);
            candidate.push_back(saddle);
            bestUsesSingleMinimum = true;
        }
        bestCurve.swap(candidate);
        bestMinimumA = minima[minA];
        bestMinimumB = minima[minB];
        bestSaddleValue = points[s].value;
        found = true;
    }
    if (!found || bestCurve.size() < 3) return false;

    Vec2 bestProjection = bestCurve[0];
    if (bestUsesSingleMinimum)
    {
        // With only one distinct minimum, the open curve ends at the saddle.
        // Choose its arc-length midpoint rather than returning the minimum.
        double totalLength = 0.0;
        for (std::size_t i = 1; i < bestCurve.size(); ++i)
            totalLength += norm(Vec2{bestCurve[i].x - bestCurve[i - 1].x,
                                     bestCurve[i].y - bestCurve[i - 1].y});
        double remaining = 0.5 * totalLength;
        for (std::size_t i = 1; i < bestCurve.size(); ++i)
        {
            const Vec2 delta = Vec2{bestCurve[i].x - bestCurve[i - 1].x,
                                    bestCurve[i].y - bestCurve[i - 1].y};
            const double length = norm(delta);
            if (remaining <= length && length > 1e-15)
            {
                const double t = remaining / length;
                bestProjection = Vec2{bestCurve[i - 1].x + t * delta.x,
                                      bestCurve[i - 1].y + t * delta.y};
                break;
            }
            remaining -= length;
        }
    }
    else
    {
        // Inverse-objective weights bias the target toward the more accurate
        // minimum; projection onto the open curve keeps the result on it.
        double weightedX = 0.0, weightedY = 0.0, weightSum = 0.0;
        const std::size_t selectedMinima[2] = {bestMinimumA, bestMinimumB};
        for (int i = 0; i < 2; ++i)
        {
            const StationaryPoint2D& m = points[selectedMinima[i]];
            const double weight = 1.0 / (m.value + 1e-9);
            weightedX += weight * m.x;
            weightedY += weight * m.y;
            weightSum += weight;
        }
        const Vec2 target = Vec2{weightedX / weightSum, weightedY / weightSum};
        double bestDistance = std::numeric_limits<double>::infinity();
        for (std::size_t i = 1; i < bestCurve.size(); ++i)
        {
            Vec2 projection;
            const double distance = segmentDistanceSquared(target, bestCurve[i - 1],
                                                            bestCurve[i], projection);
            if (distance < bestDistance)
            {
                bestDistance = distance;
                bestProjection = projection;
            }
        }
    }
    selected = CurvePoint2D{bestProjection.x, bestProjection.y};

    if (outputCurve)
    {
        outputCurve->clear();
        for (std::size_t i = 0; i < bestCurve.size(); ++i)
            outputCurve->push_back(CurvePoint2D{bestCurve[i].x, bestCurve[i].y});
    }
    return true;
}



bool StationaryPointTracker::findCentralCurvePoint(
    const double bx[3], const double by[3], const double d[3],
    CurvePoint2D& selected, std::vector<CurvePoint2D>* curve)
{
    std::vector<StationaryPoint2D> current;
    const bool found = findStationaryPoints(bx, by, d, current, previous_);
    if (found)
    {
        previous_ = current;
        if (buildCentralCurvePoint(bx, by, d, selected, curve, current))
            return true;
    }

    // A coarse warm-start search can miss a root when the measurement geometry
    // changes. Retry with the full initial grid before reporting a failure.
    std::vector<StationaryPoint2D> fullSearch;
    if (!findStationaryPoints(bx, by, d, fullSearch))
        return false;
    previous_ = fullSearch;
    return buildCentralCurvePoint(bx, by, d, selected, curve, fullSearch);
}

void StationaryPointTracker::reset()
{
    previous_.clear();
}
