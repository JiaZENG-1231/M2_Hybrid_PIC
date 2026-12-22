#include <iostream>
#include <fstream>
#include <iomanip>
#include "simulation.hpp"

int main() {
    Grid g(64, 32.0);
    Fields F(g.N);

    double Ti = 0.1;
    double Te = 0.1;
    double dt = 0.01;
    int nsteps = 500;

    auto particles = loadParticles(
        32000, g.L, Ti, {0.0, 0.0, 0.0}
    );

    // Uniform background magnetic field
    for (int i = 0; i < g.N; i++) {
        F.Bx[i] = 1.0;
    }

    ohm(g, F, deposit(particles, g), Te);

    std::ofstream out("simulation.csv");
    out << std::setprecision(12);
    out << "t,density,kinetic,magnetic\n";

    for (int n = 0; n <= nsteps; n++) {

        // Particle kinetic energy
        double kinetic = 0.0;

        for (const auto& p : particles) {
            kinetic += 0.5*p.v.norm2();
        }

        kinetic *= g.L/particles.size();

        // Magnetic energy
        double magnetic = 0.0;

        for (int i = 0; i < g.N; i++) {
            magnetic += 0.5*g.dx*(
                F.Bx[i]*F.Bx[i] +
                F.By[i]*F.By[i] +
                F.Bz[i]*F.Bz[i]);
        }

        Moments M = deposit(particles, g);

        double density = 0.0;
        for (double ni : M.n) density += ni;
        density /= g.N;

        out << n*dt << "," << density << ","
            << kinetic << "," << magnetic << "\n";

        if (n % 100 == 0) {
            std::cout << "Step " << n
                      << "/" << nsteps << "\n";
        }

        if (n < nsteps) {
            step(particles, g, F, Te, dt);
        }
    }

    std::cout << "Simulation finished\n";
}
