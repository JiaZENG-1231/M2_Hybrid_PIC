#pragma once
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "particle.hpp"

struct Moments {
    std::vector<double> n, T;
    std::vector<Vec3> u;

    Moments(int N) : n(N), T(N), u(N) {}
};

// CIC deposition on grid nodes
inline Moments deposit(const std::vector<Particle>& particles,
                       const Grid& g) {

    int nthreads = 1;

#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif

    // Each thread accumulates into its own moments.
    std::vector<Moments> local;
    local.reserve(nthreads);

    for (int t = 0; t < nthreads; t++) {
        local.emplace_back(g.N);
    }

    double W = g.L / particles.size();

    auto deposit_particle = [&](int p_index, int tid) {
        const auto& p = particles[p_index];
        Moments& M = local[tid];

        double r = g.wrap(p.x)/g.dx;
        int i = std::floor(r);
        double f = r-i;

        int j = g.index(i);
        int k = g.index(i+1);

        double a = W*(1-f)/g.dx;
        double b = W*f/g.dx;

        M.n[j] += a;
        M.n[k] += b;

        M.u[j] = M.u[j] + p.v*a;
        M.u[k] = M.u[k] + p.v*b;

        M.T[j] += a*p.v.norm2();
        M.T[k] += b*p.v.norm2();
    };

#ifdef _OPENMP
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();

        #pragma omp for schedule(static)
        for (int p = 0;
             p < static_cast<int>(particles.size());
             p++) {
            deposit_particle(p, tid);
        }
    }
#else
    for (int p = 0;
         p < static_cast<int>(particles.size());
         p++) {
        deposit_particle(p, 0);
    }
#endif

    // Combine the thread-local moments.
    Moments M(g.N);

    for (int t = 0; t < nthreads; t++) {
        for (int i = 0; i < g.N; i++) {
            M.n[i] += local[t].n[i];
            M.u[i] = M.u[i] + local[t].u[i];
            M.T[i] += local[t].T[i];
        }
    }

    // Convert raw moments into bulk velocity and temperature.
    for (int i = 0; i < g.N; i++) {
        if (M.n[i] > 0) {
            M.u[i] = M.u[i]*(1.0/M.n[i]);
            M.T[i] = (
                M.T[i]/M.n[i] - M.u[i].norm2()
            )/3.0;
        }
    }

    return M;
}
