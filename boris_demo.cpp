#include <iostream>
#include <fstream>
#include "particle.hpp"

int main() {
    Particle p{0.0, {1.0, 0.0, 0.0}, 1.0, 1.0};

    Vec3 E{0.0, 0.0, 0.0};
    Vec3 B{0.0, 0.0, 1.0};

    double dt = 0.05;
    int nsteps = 400;

    std::ofstream out("boris.csv");
    out << "t,vx,vy,vz,energy\n";

    for (int n = 0; n <= nsteps; n++) {
        double energy = 0.5*p.m*p.v.norm2();

        out << n*dt << "," << p.v.x << ","
            << p.v.y << "," << p.v.z << ","
            << energy << "\n";

        if (n < nsteps)
            boris(p, E, B, dt);
    }

    std::cout << "Results saved to boris.csv\n";
    return 0;
}
