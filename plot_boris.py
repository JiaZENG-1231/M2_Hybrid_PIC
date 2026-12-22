import numpy as np
import matplotlib.pyplot as plt

t, vx, vy, vz, energy = np.loadtxt(
    "boris.csv", delimiter=",", skiprows=1, unpack=True
)

fig, ax = plt.subplots(1, 2, figsize=(10, 4))

# Velocity compared with the analytical solution
ax[0].plot(t, vx, label="Boris")
ax[0].plot(t, np.cos(t), "--", label="Analytical")
ax[0].set_xlabel("Time")
ax[0].set_ylabel("$v_x$")
ax[0].legend()

# Kinetic energy
ax[1].plot(t, energy)
ax[1].set_xlabel("Time")
ax[1].set_ylabel("Kinetic energy")
ax[1].set_ylim(0.49, 0.51)

plt.tight_layout()
plt.savefig("boris.png", dpi=150)
plt.show()
