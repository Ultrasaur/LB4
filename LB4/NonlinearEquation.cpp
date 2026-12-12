#include "NonlinearEquation.h"

#include <cmath>

// Pure chord method (regula falsi). The bracket is retained throughout;
// no bisection or midpoint fallback is mixed into the iteration.
bool chordMethod(const std::function<double(double)>& function,
                 double left, double right, double& root,
                 double epsilon, int maxIterations)
{
    if (!(right > left) || epsilon <= 0.0 || maxIterations <= 0)
        return false;

    double fLeft = function(left);
    double fRight = function(right);
    if (!std::isfinite(fLeft) || !std::isfinite(fRight))
        return false;
    if (std::fabs(fLeft) <= epsilon) { root = left; return true; }
    if (std::fabs(fRight) <= epsilon) { root = right; return true; }
    if (std::signbit(fLeft) == std::signbit(fRight))
        return false;

    double chordLeft = fLeft;
    double chordRight = fRight;
    int lastReplaced = 0; // -1 = left endpoint, +1 = right endpoint

    for (int iteration = 0; iteration < maxIterations; ++iteration)
    {
        const double denominator = chordRight - chordLeft;
        if (!std::isfinite(denominator) || std::fabs(denominator) < 1e-30)
            return false;

        const double candidate =
            (left * chordRight - right * chordLeft) / denominator;
        if (!std::isfinite(candidate) || candidate <= left || candidate >= right)
            return false;

        const double fCandidate = function(candidate);
        if (!std::isfinite(fCandidate)) return false;
        if (std::fabs(fCandidate) <= epsilon)
        {
            root = candidate;
            return true;
        }

        if (std::signbit(fCandidate) == std::signbit(fLeft))
        {
            left = candidate;
            fLeft = fCandidate;
            chordLeft = fCandidate;
            if (lastReplaced == -1) chordRight *= 0.5;
            else chordRight = fRight;
            lastReplaced = -1;
        }
        else
        {
            right = candidate;
            fRight = fCandidate;
            chordRight = fCandidate;
            if (lastReplaced == 1) chordLeft *= 0.5;
            else chordLeft = fLeft;
            lastReplaced = 1;
        }

        if (right - left <= epsilon)
        {
            root = 0.5 * (left + right);
            return std::isfinite(root);
        }
    }
    return false;
}
