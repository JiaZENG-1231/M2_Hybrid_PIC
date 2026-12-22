#include "particle.hpp"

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
