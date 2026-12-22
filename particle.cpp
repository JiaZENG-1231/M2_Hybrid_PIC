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
