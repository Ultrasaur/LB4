#ifndef NONLINEAR_EQUATION_H
#define NONLINEAR_EQUATION_H

#include <functional>

bool chordMethod(const std::function<double(double)>& function,
                 double left, double right, double& root,
                 double epsilon = 1e-6, int maxIterations = 1000);

#endif
