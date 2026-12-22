#pragma once
#include "particle.hpp"

struct Moments {
    std::vector<double> n, T;
    std::vector<Vec3> u;

    Moments(int N) : n(N), T(N), u(N) {}
};

// CIC deposition on grid nodes
inline Moments deposit(const std::vector<Particle>& particles,
                       const Grid& g) {
    Moments M(g.N);

    double W = g.L / particles.size();

    for (const auto& p : particles) {
        double r = g.wrap(p.x)/g.dx;
        int i = std::floor(r);
        double f = r-i;

        int j = g.index(i);
        int k = g.index(i+1);

        double a = W*(1-f)/g.dx;
        double b = W*f/g.dx;

        // Number density
        M.n[j] += a;
        M.n[k] += b;

        // First moment
        M.u[j] = M.u[j] + p.v*a;
        M.u[k] = M.u[k] + p.v*b;

        // Second moment
        M.T[j] += a*p.v.norm2();
        M.T[k] += b*p.v.norm2();
    }

    // Bulk velocity and temperature
    for (int i = 0; i < g.N; i++) {
        if (M.n[i] > 0) {
            M.u[i] = M.u[i]*(1.0/M.n[i]);
            M.T[i] = (M.T[i]/M.n[i]
                      - M.u[i].norm2())/3.0;
        }
    }

    return M;
}
