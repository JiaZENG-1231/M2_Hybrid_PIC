import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("alfven.csv", delimiter=",", skiprows=1)

t = np.unique(data[:, 0])
x = np.unique(data[:, 1])

By = data[:, 2].reshape(len(t), len(x))
Bz = data[:, 3].reshape(len(t), len(x))

L = len(x)*(x[1]-x[0])
k = 2*np.pi/L
A = 0.05
vA = 1.0

# Fourier coefficient of the fundamental mode
C = np.mean(By*np.exp(-1j*k*x), axis=1)

phase = np.unwrap(np.angle(C))
phase -= phase[0]

# Measure frequency and phase velocity
slope, intercept = np.polyfit(t, phase, 1)

omega = -slope
vphase = omega/k

print("Theoretical Alfven speed:", vA)
print("Measured phase speed:", vphase)
print("Relative difference:", abs(vphase-vA)/vA*100, "%")

fig, ax = plt.subplots(1, 3, figsize=(15, 4))

# Magnetic field profiles
for time in [0, 16, 32]:
    i = np.argmin(abs(t-time))

    line, = ax[0].plot(
        x, By[i], label=f"t = {t[i]:g}"
    )

    exact = A*np.sin(k*(x-vA*t[i]))

    ax[0].plot(
        x, exact, "--", color=line.get_color(),
        alpha=0.6
    )

ax[0].set_xlabel("x")
ax[0].set_ylabel(r"$B_y$")
ax[0].set_title("Magnetic field profiles")
ax[0].legend()

# Space-time evolution
im = ax[1].pcolormesh(
    x, t, By, shading="auto",
    cmap="RdBu_r", vmin=-A, vmax=A
)

ax[1].set_xlabel("x")
ax[1].set_ylabel("Time")
ax[1].set_title("Wave propagation")

fig.colorbar(im, ax=ax[1], label=r"$B_y$")

# Fourier phase
ax[2].plot(t, phase, label="Hybrid PIC")
ax[2].plot(t, -k*vA*t, "--", label="Ideal MHD")
ax[2].plot(t, slope*t+intercept, ":", label="Linear fit")

ax[2].set_xlabel("Time")
ax[2].set_ylabel("Phase shift [rad]")
ax[2].set_title("Fourier phase")
ax[2].legend()

plt.tight_layout()
plt.savefig("alfven.png", dpi=200)
plt.show()
