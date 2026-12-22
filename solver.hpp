#pragma once
#include "moments.hpp"

// Current density from Ampere's law
inline std::vector<Vec3> ampere(const Grid& g,
                               const Fields& F) {
    std::vector<Vec3> J(g.N);

    for (int i = 0; i < g.N; i++) {
        int im = g.index(i-1);

        J[i].x = 0.0;
        J[i].y = -(F.Bz[i]-F.Bz[im])/g.dx;
        J[i].z =  (F.By[i]-F.By[im])/g.dx;
    }

    return J;
}

#include <algorithm>

// Electric field from generalized Ohm's law
inline void ohm(const Grid& g, Fields& F,
                const Moments& M, double Te) {

    auto J = ampere(g, F);
    std::vector<Vec3> A(g.N);

    for (int i = 0; i < g.N; i++) {
        int im = g.index(i-1);

        // Magnetic field on nodes
        Vec3 B{
            F.Bx[i],
            0.5*(F.By[i]+F.By[im]),
            0.5*(F.Bz[i]+F.Bz[im])
        };

        double n = std::max(M.n[i], 1e-8);

        // Convective and Hall terms
        A[i] = cross(J[i]*(1.0/n)-M.u[i], B);

        F.Ey[i] = A[i].y;
        F.Ez[i] = A[i].z;
    }

    for (int i = 0; i < g.N; i++) {
        int ip = g.index(i+1);

        // Density and pressure gradient at cell centers
        double n = std::max(
            0.5*(M.n[i]+M.n[ip]), 1e-8);

        double dp = Te*(M.n[ip]-M.n[i])/g.dx;

        F.Ex[i] = 0.5*(A[i].x+A[ip].x)-dp/n;
    }
}

// Magnetic field time derivative from Faraday's law
inline std::vector<Vec3> faraday(const Grid& g,
                                const Fields& F) {
    std::vector<Vec3> dB(g.N);

    for (int i = 0; i < g.N; i++) {
        int ip = g.index(i+1);

        dB[i].x = 0.0;
        dB[i].y =  (F.Ez[ip]-F.Ez[i])/g.dx;
        dB[i].z = -(F.Ey[ip]-F.Ey[i])/g.dx;
    }

    return dB;
}

// Magnetic field advance with two ICN corrections
inline void advanceB(const Grid& g, Fields& F,
                     const Moments& M, double Te, double dt) {

    // Initial fields and time derivative
    Fields F0 = F;
    ohm(g, F, M, Te);
    auto dB0 = faraday(g, F);

    // Euler predictor
    for (int i = 0; i < g.N; i++) {
        F.By[i] = F0.By[i] + dt*dB0[i].y;
        F.Bz[i] = F0.Bz[i] + dt*dB0[i].z;
    }

    // ICN correctors
    for (int k = 0; k < 2; k++) {
        ohm(g, F, M, Te);
        auto dB = faraday(g, F);

        for (int i = 0; i < g.N; i++) {
            F.By[i] = F0.By[i]
                      + 0.5*dt*(dB0[i].y+dB[i].y);

            F.Bz[i] = F0.Bz[i]
                      + 0.5*dt*(dB0[i].z+dB[i].z);
        }
    }

    // Electric field at the updated time
    ohm(g, F, M, Te);
}
