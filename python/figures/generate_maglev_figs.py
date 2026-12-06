"""Generate the magnetic-levitator plots in Figures 14.4 to 14.6."""
from pathlib import Path

import numpy as np
from scipy import signal
import matplotlib.pyplot as plt

outdir = Path("generated_figures")
outdir.mkdir(exist_ok=True)

# Linearized magnetic levitator parameters from the book examples
g = 9.8
ubar = 3.1927
xbar1 = 0.01
a = 2*g/xbar1
b = 2*g/ubar

# Lead controller parameters used in the design example
k = 2000.0
alpha = 0.1
tau = 0.02
tr = 0.03

# Transfer functions (high-to-low polynomial coefficients)
D = np.array([alpha*tau, 1.0, -a*alpha*tau, -a])
N = np.array([0.0, 0.0, b*k*tau, b*k])
P = D + N
F0 = (b*k-a)/(b*k)

# Frequency response
w = np.logspace(-1, 5, 4000)
def loop(frequency):
    s = 1j * frequency
    return b * k * (tau * s + 1) / ((s*s - a) * (alpha * tau * s + 1))


L = loop(w)
mag = 20*np.log10(np.abs(L))
phase = np.angle(L, deg=True)
# choose a continuous-looking phase branch around the crossover
phase = np.unwrap(np.deg2rad(phase))*180/np.pi
# shift branch so that low frequency starts near -180 deg
if phase[0] > -90:
    phase -= 360
absL = np.abs(L)
# gain crossover by log interpolation
wc = None
for i in range(len(w)-1):
    if (absL[i]-1)*(absL[i+1]-1) <= 0:
        x1, x2 = np.log(w[i]), np.log(w[i+1])
        y1, y2 = np.log(absL[i]), np.log(absL[i+1])
        wc = float(np.exp(x1 - y1*(x2-x1)/(y2-y1)))
        break
pm = None
phc = None
if wc is not None:
    Lc = loop(wc)
    phc = np.angle(Lc, deg=True)
    if phc > 0:
        phc -= 360
    pm = 180 + phc

plt.figure(figsize=(6.3, 5.4))
plt.subplot(2, 1, 1)
plt.semilogx(w, mag)
plt.axhline(0, linewidth=0.8)
if wc is not None:
    plt.axvline(wc, linestyle='--', linewidth=0.8)
    plt.plot([wc], [0], marker='o')
    plt.text(wc*1.12, 3, r'$\omega_c\simeq %.0f$ rad/s' % wc)
plt.ylabel(r'$20\log_{10}|L(j\omega)|$ [dB]')
plt.grid(True, which='both', linewidth=0.3)
plt.subplot(2, 1, 2)
plt.semilogx(w, phase)
plt.axhline(-180, linewidth=0.8)
if wc is not None:
    plt.axvline(wc, linestyle='--', linewidth=0.8)
    plt.plot([wc], [phc], marker='o')
    plt.text(wc*1.12, phc+8, r'PM $\simeq %.0f^\circ$' % pm)
plt.ylabel(r'$\angle L(j\omega)$ [deg]')
plt.xlabel(r'frequency $\omega$ [rad/s]')
plt.grid(True, which='both', linewidth=0.3)
plt.tight_layout()
plt.savefig(outdir / 'fr-maglev-bode.pdf')
plt.close()

# Nyquist diagram. Start at the origin for omega = -infinity and follow
# the contour in order of increasing frequency.
response = np.r_[0j, np.conj(L[::-1]), loop(0), L, 0j]
fig, ax = plt.subplots(figsize=(6, 4.7))
color = "#20556D"
ax.axhline(0, color="0.7", linewidth=0.65)
ax.axvline(0, color="0.7", linewidth=0.65)
ax.plot(response.real, response.imag, color=color)
for w0, w1 in [(-153, -138), (-27, -22), (20, 25), (138, 153)]:
    z0, z1 = loop(w0), loop(w1)
    ax.annotate("", (z1.real, z1.imag), (z0.real, z0.imag),
                arrowprops=dict(arrowstyle="-|>", color=color))
ax.plot(-1, 0, "kx")
ax.text(-1.3, 0.18, r"$-1$")
ax.plot(loop(0).real, 0, "o", color=color, markersize=4)
ax.text(-6.1, 0.2, r"$L_m(0) \simeq -6.26$")
ax.text(-3.4, 1.8, r"$\omega < 0$", color=color)
ax.text(-3.4, -1.8, r"$\omega > 0$", color=color)
ax.set(xlabel=r"$\mathrm{Re}\, L_m(j\omega)$", ylabel=r"$\mathrm{Im}\, L_m(j\omega)$",
       xlim=(-6.85, .65), ylim=(-2.85, 2.85), aspect="equal")
fig.tight_layout()
fig.savefig(outdir / "fr-maglev-nyquist.pdf")
plt.close(fig)

# Step response with prefilter for a 1 mm position reference change.
# y/r = F0*N / ((tr*s+1)*(D+N)); u/r = F0*K*S/(tr*s+1).
den_y = np.polymul([tr, 1.0], P)
num_y = F0*np.pad(N, (1, 0))
num_u = F0*(-k)*np.polymul([tau, 1.0], [1.0, 0.0, -a])
sys_y = signal.TransferFunction(np.trim_zeros(num_y, "f"), den_y)
sys_u = signal.TransferFunction(num_u, den_y)
t = np.linspace(0, 0.25, 2500)
_, y = signal.step(sys_y, T=t)
_, u = signal.step(sys_u, T=t)
reference_mm = 1.0
y_mm = reference_mm*y
u_A = 0.001*u  # 1 mm = 0.001 m

plt.figure(figsize=(6.3, 5.2))
plt.subplot(2, 1, 1)
plt.plot(t, y_mm)
plt.axhline(reference_mm, linestyle='--', linewidth=0.8)
plt.ylabel(r'position change [mm]')
plt.grid(True, linewidth=0.3)
plt.subplot(2, 1, 2)
plt.plot(t, u_A)
plt.axhline(0, linewidth=0.8)
plt.ylabel(r'current change [A]')
plt.xlabel(r'time [s]')
plt.grid(True, linewidth=0.3)
plt.tight_layout()
plt.savefig(outdir / 'fr-maglev-step.pdf')
plt.close()

print('a=',a,'b=',b,'closed-loop poles=',np.roots(P),'F0=',F0,'wc=',wc,'pm=',pm)
print(f"Saved the Nyquist, Bode and step-response plots in {outdir}.")
