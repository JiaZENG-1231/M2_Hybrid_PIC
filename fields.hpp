#pragma once
#include "grid.hpp"
#include "vec3.hpp"

struct Fields {
    std::vector<double> Ex, Ey, Ez;
    std::vector<double> Bx, By, Bz;

    Fields(int N)
        : Ex(N), Ey(N), Ez(N),
          Bx(N), By(N), Bz(N) {}

    // Electric field at particle position
    Vec3 electric(const Grid& g, double x) const {
        return {
            g.gather(Ex, x, 0.5),
            g.gather(Ey, x, 0.0),
            g.gather(Ez, x, 0.0)
        };
    }

    // Magnetic field at particle position
    Vec3 magnetic(const Grid& g, double x) const {
        return {
            g.gather(Bx, x, 0.0),
            g.gather(By, x, 0.5),
            g.gather(Bz, x, 0.5)
        };
    }
};
