#pragma once
#include "vec3.hpp"
#include "fields.hpp"

struct Particle {
    double x;
    Vec3 v;
    double q;
    double m;
};

void boris(Particle& p, const Vec3& E, const Vec3& B, double dt);

void push(Particle& p, const Grid& g, const Fields& F, double dt);

std::vector<Particle> loadParticles(
    int Np, double L, double T, Vec3 u0);
