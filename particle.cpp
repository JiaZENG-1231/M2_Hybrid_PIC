#include "particle.hpp"

#include <random>

void boris(Particle& p, const Vec3& E, const Vec3& B, double dt) {
    double h = p.q * dt / (2.0 * p.m);

    // Half electric acceleration
    Vec3 vm = p.v + E*h;

    // Magnetic rotation
    Vec3 t = B*h;
    Vec3 s = t*(2.0 / (1.0 + t.norm2()));

    Vec3 vp = vm + cross(vm, t);
    Vec3 vr = vm + cross(vp, s);

    // Half electric acceleration
    p.v = vr + E*h;
}

// Drift-kick-drift particle advance
void push(Particle& p, const Grid& g, const Fields& F, double dt) {
    p.x = g.wrap(p.x + 0.5*dt*p.v.x);

    Vec3 E = F.electric(g, p.x);
    Vec3 B = F.magnetic(g, p.x);

    boris(p, E, B, dt);

    p.x = g.wrap(p.x + 0.5*dt*p.v.x);
}

// Uniform positions and Maxwellian velocities
std::vector<Particle> loadParticles(
    int Np, double L, double T, Vec3 u0) {

    std::mt19937 rng(42);
    std::uniform_real_distribution<double> pos(0.0, L);
    std::normal_distribution<double> vel(0.0, std::sqrt(T));

    std::vector<Particle> particles;

    for (int i = 0; i < Np; i++) {
        particles.push_back({
            pos(rng),
            {u0.x + vel(rng),
             u0.y + vel(rng),
             u0.z + vel(rng)},
            1.0, 1.0
        });
    }

    return particles;
}
