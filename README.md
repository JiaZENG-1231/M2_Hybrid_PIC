# 1D3V Hybrid Particle-in-Cell Code

HPC project for the M2 Astrophysics programme at Paris Observatory.

This project implements a one-dimensional, three-velocity-component
hybrid particle-in-cell model. Ions are represented by macroparticles,
while electrons are treated as a massless isothermal fluid.

## Physical model

The ion macroparticles satisfy

$$
\frac{dx_p}{dt}=v_{x,p},
\qquad
\frac{d\mathbf{v}_p}{dt}
=
\mathbf{E}+\mathbf{v}_p\times\mathbf{B}.
$$

The electromagnetic fields are obtained from

$$
\mathbf{J}=\nabla\times\mathbf{B},
$$

$$
\mathbf{E}
=
-\mathbf{u}_i\times\mathbf{B}
+\frac{\mathbf{J}\times\mathbf{B}}{n}
-\frac{T_e\nabla n}{n},
$$

$$
\frac{\partial\mathbf{B}}{\partial t}
=
-\nabla\times\mathbf{E}.
$$

The code uses normalized units with
$q_i=m_i=e=\mu_0=k_B=1$ and initial density $n_0=1$.

The electrons are isothermal. Resistivity and hyper-resistivity are
set to zero, corresponding to the collisionless limit used here.

## Numerical method

- Periodic one-dimensional domain
- Yee staggered grid
- Cloud-in-cell interpolation and moment deposition
- Drift-kick-drift Boris particle pusher
- Three-step iterated Crank-Nicolson coupling
- OpenMP particle pushing
- Thread-local OpenMP moment deposition

The Yee layout is

| Grid nodes | Cell centres |
|---|---|
| $E_y,E_z,B_x$ | $E_x,B_y,B_z$ |

## Programs

- `boris_demo`: single-particle motion in a uniform magnetic field
- `pic`: uniform plasma equilibrium
- `alfven`: propagation of a long-wavelength Alfvén wave

## Serial build and run

    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    cmake --build build

    ./build/boris_demo
    ./build/pic
    ./build/alfven

## OpenMP build and run

On macOS with Homebrew `libomp`:

    cmake -S . -B build_omp \
        -DCMAKE_BUILD_TYPE=Release \
        -DENABLE_OPENMP=ON \
        -DCMAKE_PREFIX_PATH="$(brew --prefix libomp)"

    cmake --build build_omp
    OMP_NUM_THREADS=4 ./build_omp/alfven

## Validation results

### Boris pusher

In a uniform magnetic field, the numerical velocity follows the
analytical cyclotron motion and the kinetic energy remains constant.

### Uniform plasma

The mean density remains exactly equal to one. The relative variation
of ion kinetic plus magnetic energy is approximately

$$
4.92\times10^{-5}.
$$

This is a stability diagnostic rather than the complete energy of the
isothermal-electron model.

### Alfvén wave

For a theoretical normalized Alfvén speed $v_A=1$, the measured
Fourier phase velocity is

$$
v_{\mathrm{phase}}=1.00039,
$$

corresponding to a relative difference of approximately $0.039\%$.

### OpenMP performance

For the Alfvén-wave case on four threads:

| Version | Wall time |
|---|---:|
| Serial | 19.588 s |
| OpenMP, 4 threads | 7.096 s |

The measured speedup is 2.76, with a parallel efficiency of 69%.
The maximum serial-parallel field difference is of order $10^{-13}$.

The timing values are measurements from one run on an Apple Silicon Mac.
