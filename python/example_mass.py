"""Plot the free response of the mass-spring-damper system in Figure 6.9."""

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal


if __name__ == "__main__":
    m, k, beta = 1.0, 10.0, 1.0
    A = [[0.0, 1.0], [-k / m, -beta / m]]
    B = [[0.0], [1.0 / m]]
    system = signal.StateSpace(A, B, [[1.0, 0.0]], [[0.0]])
    t = np.linspace(0.0, 10.0, 201)
    x0 = [1.0, 0.0]     # release from rest at a displacement of one metre
    t, _, x = signal.lsim(system, U=0.0, T=t, X0=x0)

    fig, (position, velocity) = plt.subplots(2, 1, sharex=True)
    position.plot(t, x[:, 0])
    position.set_ylabel("Position (m)")
    velocity.plot(t, x[:, 1])
    velocity.set_ylabel("Velocity (m/s)")
    velocity.set_xlabel("Time (s)")
    for ax in (position, velocity):
        ax.grid(True)
    fig.tight_layout()
    plt.show()
