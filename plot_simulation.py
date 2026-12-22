import numpy as np
import matplotlib.pyplot as plt

t, n, K, UB = np.loadtxt(
    "simulation.csv", delimiter=",", skiprows=1
).T

fig, ax = plt.subplots(2, 2, figsize=(10, 7))

# Mean density
ax[0, 0].plot(t, n)
ax[0, 0].set_ylabel("Mean density")
ax[0, 0].set_ylim(0.99, 1.01)

# Ion kinetic energy
ax[0, 1].plot(t, K)
ax[0, 1].set_ylabel("Ion kinetic energy")

# Magnetic energy
ax[1, 0].plot(t, UB)
ax[1, 0].set_ylabel("Magnetic energy")

# Relative energy variation
energy = K + UB
error = (energy - energy[0])/energy[0]

ax[1, 1].plot(t, error)
ax[1, 1].set_ylabel(r"$\Delta(K+U_B)/(K_0+U_{B,0})$")

for a in ax.flat:
    a.set_xlabel("Time")
    a.grid(alpha=0.2)

plt.tight_layout()
plt.savefig("simulation.png", dpi=200)
plt.show()
