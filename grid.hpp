#pragma once
#include <cmath>
#include <vector>

struct Grid {
    int N;
    double L;
    double dx;

    Grid(int N, double L) : N(N), L(L), dx(L/N) {}

    // Periodic particle position
    double wrap(double x) const {
        return x - L*std::floor(x/L);
    }

    // Periodic grid index
    int index(int i) const {
        return (i % N + N) % N;
    }

    // CIC interpolation on nodes or cell centers
    double gather(const std::vector<double>& F,
                  double x, double offset = 0.0) const {
        double r = wrap(x)/dx - offset;
        int i = std::floor(r);
        double f = r-i;

        return (1-f)*F[index(i)] + f*F[index(i+1)];
    }
};
