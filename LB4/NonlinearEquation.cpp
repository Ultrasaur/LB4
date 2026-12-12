#include "NonlinearEquation.h"

#include <cmath>
#include <utility>

// Safeguarded chord method (regula falsi).
bool chordMethod(const std::function<double(double)>& function,
                 double left, double right, double& root,
                 double epsilon, int maxIterations)
{
    double fLeft = function(left);
    double fRight = function(right);

    if (!std::isfinite(fLeft) || !std::isfinite(fRight) ||
        fLeft * fRight > 0.0)
        return false;

    for (int iteration = 0; iteration < maxIterations; ++iteration)
    {
        double denominator = fRight - fLeft;
        double candidate;

        if (std::fabs(denominator) < 1e-15)
            candidate = (left + right) / 2.0;
        else
            candidate = (left * fRight - right * fLeft) / denominator;

        // Keep the chord step away from interval boundaries.
        double width = right - left;
        if (!std::isfinite(candidate) ||
            candidate <= left + 0.05 * width ||
            candidate >= right - 0.05 * width)
            candidate = (left + right) / 2.0;

        double fCandidate = function(candidate);
        if (!std::isfinite(fCandidate))
            return false;

        if (std::fabs(fCandidate) < epsilon ||
            std::fabs(right - left) < epsilon)
        {
            root = candidate;
            return true;
        }

        if ((fLeft <= 0.0 && fCandidate >= 0.0) ||
            (fLeft >= 0.0 && fCandidate <= 0.0))
        {
            right = candidate;
            fRight = fCandidate;
        }
        else
        {
            left = candidate;
            fLeft = fCandidate;
        }
    }

    root = (left + right) / 2.0;
    return std::isfinite(root);
}
