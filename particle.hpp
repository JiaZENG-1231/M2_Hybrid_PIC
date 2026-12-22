#pragma once
#include "vec3.hpp"

struct Particle {
    double x;
    Vec3 v;
    double q;
    double m;
};

void boris(Particle& p, const Vec3& E, const Vec3& B, double dt);
