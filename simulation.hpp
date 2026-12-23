#pragma once
#include "solver.hpp"

inline Fields averageFields(const Fields& a, const Fields& b) {
    int N = static_cast<int>(a.Ex.size());
    Fields mid(N);

    for (int i = 0; i < N; i++) {
        mid.Ex[i] = 0.5*(a.Ex[i] + b.Ex[i]);
        mid.Ey[i] = 0.5*(a.Ey[i] + b.Ey[i]);
        mid.Ez[i] = 0.5*(a.Ez[i] + b.Ez[i]);

        mid.Bx[i] = 0.5*(a.Bx[i] + b.Bx[i]);
        mid.By[i] = 0.5*(a.By[i] + b.By[i]);
        mid.Bz[i] = 0.5*(a.Bz[i] + b.Bz[i]);
    }

    return mid;
}

inline Fields predictFields(const Grid& g,
                            const Fields& start,
                            const Fields& derivative_fields,
                            const Moments& M,
                            double Te, double dt) {

    Fields end = start;
    auto dB = faraday(g, derivative_fields);

    for (int i = 0; i < g.N; i++) {
        end.By[i] = start.By[i] + dt*dB[i].y;
        end.Bz[i] = start.Bz[i] + dt*dB[i].z;
    }

    ohm(g, end, M, Te);
    return end;
}

inline void pushAll(std::vector<Particle>& particles,
                    const Grid& g,
                    const Fields& fields,
                    double dt) {

#ifdef _OPENMP
    #pragma omp parallel for schedule(static)
#endif
    for (int i = 0;
         i < static_cast<int>(particles.size());
         i++) {
        push(particles[i], g, fields, dt);
    }
}

inline void step(std::vector<Particle>& particles,
                 const Grid& g, Fields& fields,
                 double Te, double dt) {

    const auto particles_at_start = particles;

    Moments M = deposit(particles, g);
    ohm(g, fields, M, Te);
    const Fields start = fields;

    // First prediction
    Fields end1 = predictFields(
        g, start, start, M, Te, dt
    );

    Fields mid1 = averageFields(start, end1);

    particles = particles_at_start;
    pushAll(particles, g, mid1, dt);
    M = deposit(particles, g);

    // Second prediction
    Fields end2 = predictFields(
        g, start, mid1, M, Te, dt
    );

    Fields mid2 = averageFields(start, end2);

    particles = particles_at_start;
    pushAll(particles, g, mid2, dt);
    M = deposit(particles, g);

    // Final correction
    fields = predictFields(
        g, start, mid2, M, Te, dt
    );
}
