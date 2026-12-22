#pragma once
#include "solver.hpp"

// One self-consistent hybrid PIC time step
inline void step(std::vector<Particle>& particles,
                 const Grid& g, Fields& F,
                 double Te, double dt) {

    // Fields at the initial time
    Moments M = deposit(particles, g);
    ohm(g, F, M, Te);

    Fields F0 = F;

    // Predict particles at the midpoint
    auto half = particles;

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < static_cast<int>(half.size()); i++) {
        push(half[i], g, F0, 0.5*dt);
    }

    Moments Mh = deposit(half, g);

    // Advance magnetic field using midpoint moments
    advanceB(g, F, Mh, Te, dt);

    // Magnetic field at the midpoint
    Fields Fh = F0;

    for (int i = 0; i < g.N; i++) {
        Fh.By[i] = 0.5*(F0.By[i]+F.By[i]);
        Fh.Bz[i] = 0.5*(F0.Bz[i]+F.Bz[i]);
    }

    ohm(g, Fh, Mh, Te);

    // Advance original particles over the full step
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < static_cast<int>(particles.size()); i++) {
        push(particles[i], g, Fh, dt);
    }

    // Electric field at the final time
    ohm(g, F, deposit(particles, g), Te);
}
