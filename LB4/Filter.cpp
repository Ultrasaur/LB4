#include "Filter.h"

#include <stdexcept>

std::vector<double> exponentialMovingAverage(
    const std::vector<double>& input, double alpha)
{
    if (alpha <= 0.0 || alpha > 1.0)
        throw std::invalid_argument("EMA alpha must be in (0, 1].");
    if (input.empty()) return {};

    std::vector<double> output(input.size());
    output[0] = input[0];
    for (std::size_t i = 1; i < input.size(); ++i)
        output[i] = alpha * input[i] + (1.0 - alpha) * output[i - 1];
    return output;
}

std::vector<double> thirdOrderExponentialMovingAverage(
    const std::vector<double>& input, double alpha)
{
    // Third order: three identical first-order EMA filters in cascade.
    std::vector<double> first = exponentialMovingAverage(input, alpha);
    std::vector<double> second = exponentialMovingAverage(first, alpha);
    return exponentialMovingAverage(second, alpha);
}
