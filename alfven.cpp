#include <iostream>
#include <fstream>
#include <iomanip>
#include "simulation.hpp"

int main() {
    Grid g(128, 64.0);
    Fields F(g.N);

    double A = 0.05;
    double Ti = 0.01;
    double Te = 0.01;
    double dt = 0.02;
    double k = 2*std::acos(-1.0)/g.L;

    int nsteps = 1600;

    auto particles = loadParticles(
        128000, g.L, Ti, {0.0, 0.0, 0.0}
    );

    // Initial magnetic perturbation
    for (int i = 0; i < g.N; i++) {
        double x = (i+0.5)*g.dx;

        F.Bx[i] = 1.0;
        F.By[i] = A*std::sin(k*x);
    }

    // Initial velocity perturbation
    for (auto& p : particles) {
        p.v.y -= A*std::sin(k*p.x);
    }

    ohm(g, F, deposit(particles, g), Te);

    std::ofstream out("alfven.csv");
    out << std::setprecision(12);
    out << "t,x,By,Bz\n";

    for (int n = 0; n <= nsteps; n++) {

        // Save magnetic field profiles
        if (n % 20 == 0) {
            for (int i = 0; i < g.N; i++) {
                double x = (i+0.5)*g.dx;

                out << n*dt << "," << x << ","
                    << F.By[i] << "," << F.Bz[i] << "\n";
            }
        }

        if (n % 200 == 0) {
            std::cout << "Step " << n
                      << "/" << nsteps << "\n";
        }

        if (n < nsteps) {
            step(particles, g, F, Te, dt);
        }
    }

    std::cout << "Simulation finished\n";
}
