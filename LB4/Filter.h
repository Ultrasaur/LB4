#ifndef FILTER_H
#define FILTER_H

#include <vector>

std::vector<double> exponentialMovingAverage(
    const std::vector<double>& input, double alpha);

std::vector<double> thirdOrderExponentialMovingAverage(
    const std::vector<double>& input, double alpha);

#endif
