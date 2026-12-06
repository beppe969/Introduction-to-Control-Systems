"""Plot the capacitor voltage for the step input in Figure 6.8(b)."""

import matplotlib.pyplot as plt
import numpy as np


if __name__ == "__main__":
    rc = 2.0          # RC time constant in seconds
    x0 = 0.0          # initial capacitor voltage
    ubar = 3.0        # constant input voltage after t = 0
    t = np.linspace(0.0, 20.0, 401)
    decay = np.exp(-t / rc)
    x = x0 * decay + ubar * (1.0 - decay)

    plt.plot(t, x)
    plt.xlabel("Time (s)")
    plt.ylabel("Capacitor voltage (V)")
    plt.grid(True)
    plt.tight_layout()
    plt.show()
