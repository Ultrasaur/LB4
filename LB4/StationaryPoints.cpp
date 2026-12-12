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
    const double tolerance = 1e-8 * (1.0 + scale);

    for (int iteration = 0; iteration < 250; ++iteration)
    {
        const double gnorm = norm(e.gradient);
        if (gnorm <= tolerance) { answer = p; return true; }

        // Newton's method applied directly to the system grad(F)=0.
        // The exact Hessian is the Jacobian of this two-equation system.
        const double det = e.h00 * e.h11 - e.h01 * e.h01;
        const double hessianScale = std::max(1.0,
            std::max(std::fabs(e.h00), std::max(std::fabs(e.h01),
                                                std::fabs(e.h11))));
        if (!std::isfinite(det) ||
            std::fabs(det) <= 1e-14 * hessianScale * hessianScale)
            return false;

        const Vec2 step = Vec2{
            (-e.h11 * e.gradient.x + e.h01 * e.gradient.y) / det,
            ( e.h01 * e.gradient.x - e.h00 * e.gradient.y) / det
        };
        if (!std::isfinite(step.x) || !std::isfinite(step.y)) return false;

        // Backtracking only safeguards the Newton iteration; it does not
        // alter the Newton direction or introduce a least-squares method.
        bool accepted = false;
        for (int backtrack = 0; backtrack < 24; ++backtrack)
        {
            const double factor = std::ldexp(1.0, -backtrack);
            const Vec2 candidate = Vec2{
                p.x + factor * step.x, p.y + factor * step.y};
            Evaluation next;
            if (evaluate(candidate, bx, by, d, next) &&
                norm(next.gradient) < gnorm)
            {
                p = candidate;
                e = next;
                accepted = true;
                break;
            }
        }
        if (!accepted) return false;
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

Vec2 hermitePoint(Vec2 p0, Vec2 p1, Vec2 m0, Vec2 m1, double t)
{
    const double t2 = t * t, t3 = t2 * t;
    const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
    const double h10 = t3 - 2.0 * t2 + t;
    const double h01 = -2.0 * t3 + 3.0 * t2;
    const double h11 = t3 - t2;
    return Vec2{
        h00 * p0.x + h10 * m0.x + h01 * p1.x + h11 * m1.x,
        h00 * p0.y + h10 * m0.y + h01 * p1.y + h11 * m1.y
    };
}

void appendHermiteSegment(std::vector<Vec2>& curve,
                          Vec2 p0, Vec2 p1, Vec2 m0, Vec2 m1,
                          int subdivisions, bool includeStart)
{
    const int first = includeStart ? 0 : 1;
    for (int i = first; i <= subdivisions; ++i)
        curve.push_back(hermitePoint(
            p0, p1, m0, m1,
            static_cast<double>(i) / subdivisions));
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

    // Every measurement receives the same dense global search (17 x 17 seeds) using Newton's method.
    // Warm starts are additional seeds, never a replacement for global coverage.
    // This reduces the risk that a valid warm-start result hides newly appeared
    // minima or saddles elsewhere in the admissible search region.
    const int divisions = 16;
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
                                  const std::vector<StationaryPoint2D>& points)
{
    std::vector<std::size_t> minima;
    for (std::size_t i = 0; i < points.size(); ++i)
        if (points[i].classification == 1) minima.push_back(i);

    if (minima.empty()) return false;

    // A single minimum is already the required representative point.
    // No saddle tracing or artificial midpoint is appropriate in this case.
    if (minima.size() == 1)
    {
        const StationaryPoint2D& minimum = points[minima[0]];
        selected = CurvePoint2D{minimum.x, minimum.y};
        if (outputCurve)
        {
            outputCurve->clear();
            outputCurve->push_back(selected);
        }
        return true;
    }

    // Select exactly one saddle: the saddle with the smallest objective.
    // No other saddle is considered if this one cannot define the curve.
    std::size_t selectedSaddle = points.size();
    for (std::size_t s = 0; s < points.size(); ++s)
    {
        if (!(points[s].eigenvalue1 < 0.0 && points[s].eigenvalue2 > 0.0))
            continue;
        if (selectedSaddle == points.size() ||
            points[s].value < points[selectedSaddle].value)
            selectedSaddle = s;
    }
    if (selectedSaddle == points.size()) return false;

    const StationaryPoint2D& saddlePoint = points[selectedSaddle];
    const Vec2 saddle = Vec2{saddlePoint.x, saddlePoint.y};
    Evaluation saddleEvaluation;
    if (!evaluate(saddle, bx, by, d, saddleEvaluation)) return false;

    // The eigenvector for the negative eigenvalue defines the curve tangent
    // through the saddle. Its sign is fixed later from the selected minima.
    const double lambda = saddlePoint.eigenvalue1;
    Vec2 direction;
    if (std::fabs(saddleEvaluation.h01) > 1e-12)
        direction = Vec2{saddleEvaluation.h01,
                         lambda - saddleEvaluation.h00};
    else
        direction = saddleEvaluation.h00 <= saddleEvaluation.h11
            ? Vec2{1.0, 0.0} : Vec2{0.0, 1.0};
    const double directionNorm = norm(direction);
    if (directionNorm < 1e-15) return false;
    direction.x /= directionNorm;
    direction.y /= directionNorm;

    // Pair minima lying on opposite sides of the saddle direction. Prefer
    // the pair with the smallest combined transverse deviation from that
    // direction; objective value breaks exact geometric ties.
    std::size_t minA = minima.size(), minB = minima.size();
    double bestPairScore = std::numeric_limits<double>::infinity();
    for (std::size_t a = 0; a < minima.size(); ++a)
    {
        const StationaryPoint2D& ma = points[minima[a]];
        const Vec2 va = Vec2{ma.x - saddle.x, ma.y - saddle.y};
        const double alongA = va.x * direction.x + va.y * direction.y;
        if (alongA >= 0.0) continue;
        const double crossA = va.x * direction.y - va.y * direction.x;
        for (std::size_t b = 0; b < minima.size(); ++b)
        {
            if (a == b) continue;
            const StationaryPoint2D& mb = points[minima[b]];
            const Vec2 vb = Vec2{mb.x - saddle.x, mb.y - saddle.y};
            const double alongB = vb.x * direction.x + vb.y * direction.y;
            if (alongB <= 0.0) continue;
            const double crossB = vb.x * direction.y - vb.y * direction.x;
            const double score = crossA * crossA + crossB * crossB;
            if (score < bestPairScore)
            {
                bestPairScore = score;
                minA = a;
                minB = b;
            }
        }
    }
    if (minA == minima.size() || minB == minima.size()) return false;

    Vec2 pointA = Vec2{points[minima[minA]].x, points[minima[minA]].y};
    Vec2 pointB = Vec2{points[minima[minB]].x, points[minima[minB]].y};
    // Keep the tangent oriented from the first minimum through the saddle
    // toward the second minimum.
    if ((pointB.x - pointA.x) * direction.x +
        (pointB.y - pointA.y) * direction.y < 0.0)
    {
        std::swap(pointA, pointB);
        std::swap(minA, minB);
        direction.x = -direction.x;
        direction.y = -direction.y;
    }

    const double lengthA = norm(Vec2{saddle.x - pointA.x,
                                     saddle.y - pointA.y});
    const double lengthB = norm(Vec2{pointB.x - saddle.x,
                                     pointB.y - saddle.y});
    if (lengthA < 1e-10 || lengthB < 1e-10) return false;

    // Construct a C1 piecewise-cubic Hermite interpolant. It passes exactly
    // through minimum A, the selected saddle, and minimum B. The shared
    // tangent at the saddle is the negative-eigenvalue Hessian direction.
    // This is geometric interpolation, not an optimization/flow method.
    std::vector<Vec2> chosenCurve;
    const int subdivisions = 50;
    chosenCurve.reserve(2 * subdivisions + 1);
    const Vec2 tangentA = Vec2{saddle.x - pointA.x,
                               saddle.y - pointA.y};
    const Vec2 tangentS1 = Vec2{direction.x * lengthA,
                                direction.y * lengthA};
    const Vec2 tangentS2 = Vec2{direction.x * lengthB,
                                direction.y * lengthB};
    const Vec2 tangentB = Vec2{pointB.x - saddle.x,
                               pointB.y - saddle.y};
    appendHermiteSegment(chosenCurve, pointA, saddle,
                         tangentA, tangentS1, subdivisions, true);
    appendHermiteSegment(chosenCurve, saddle, pointB,
                         tangentS2, tangentB, subdivisions, false);
    if (chosenCurve.size() != static_cast<std::size_t>(2 * subdivisions + 1))
        return false;

    // The objective stored in StationaryPoint2D::value is
    // F = sum((range_i - distance_i)^2), i.e. squared range error.
    // Use the agreed inverse-objective weighting w_i = 1/(F_i + eps).
    // This deliberately uses F (not sqrt(F)): the objective is the error
    // measure used throughout the minimization and in the agreed heuristic.
    // Normalize implicitly when forming the weighted coordinate mean.
    // Project that target onto the single open curve built from the selected
    // lowest-error saddle, so the selected point remains on that curve.
    double weightedX = 0.0, weightedY = 0.0, weightSum = 0.0;
    for (std::size_t i = 0; i < minima.size(); ++i)
    {
        const StationaryPoint2D& minimum = points[minima[i]];
        const double weight = 1.0 / (minimum.value + 1e-9);
        weightedX += weight * minimum.x;
        weightedY += weight * minimum.y;
        weightSum += weight;
    }
    if (!(weightSum > 0.0) || !std::isfinite(weightSum)) return false;
    const Vec2 target = Vec2{weightedX / weightSum, weightedY / weightSum};

    double bestDistance = std::numeric_limits<double>::infinity();
    Vec2 bestProjection = Vec2{0.0, 0.0};
    for (std::size_t i = 1; i < chosenCurve.size(); ++i)
    {
        Vec2 projection;
        const double distance = segmentDistanceSquared(
            target, chosenCurve[i - 1], chosenCurve[i], projection);
        if (distance < bestDistance)
        {
            bestDistance = distance;
            bestProjection = projection;
        }
    }
    if (!std::isfinite(bestDistance)) return false;

    if (outputCurve)
    {
        outputCurve->clear();
        for (std::size_t i = 0; i < chosenCurve.size(); ++i)
            outputCurve->push_back(CurvePoint2D{
                chosenCurve[i].x, chosenCurve[i].y});

        // Define the returned point against the exact polyline exposed to the
        // caller. This keeps the selected coordinate and outputCurve in sync,
        // including when several candidate curves have nearly equal distances.
        double returnedCurveBestDistance =
            std::numeric_limits<double>::infinity();
        Vec2 returnedCurveProjection = bestProjection;
        for (std::size_t i = 1; i < outputCurve->size(); ++i)
        {
            Vec2 projection;
            const double distance = segmentDistanceSquared(
                target,
                Vec2{(*outputCurve)[i - 1].x, (*outputCurve)[i - 1].y},
                Vec2{(*outputCurve)[i].x, (*outputCurve)[i].y},
                projection);
            if (distance < returnedCurveBestDistance)
            {
                returnedCurveBestDistance = distance;
                returnedCurveProjection = projection;
            }
        }
        if (!std::isfinite(returnedCurveBestDistance)) return false;
        selected = CurvePoint2D{
            returnedCurveProjection.x, returnedCurveProjection.y};
    }
    else
    {
        selected = CurvePoint2D{bestProjection.x, bestProjection.y};
    }
    return true;
}

bool findCentralCurvePoint(const double bx[3], const double by[3],
                           const double d[3], CurvePoint2D& selected,
                           std::vector<CurvePoint2D>* outputCurve)
{
    std::vector<StationaryPoint2D> points;
    if (!findStationaryPoints(bx, by, d, points)) return false;
    return buildCentralCurvePoint(bx, by, d, selected, outputCurve, points);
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
