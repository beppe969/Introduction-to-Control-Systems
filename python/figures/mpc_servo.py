#!/usr/bin/env python3
"""Constrained receding-horizon MPC for the servo in Figures 16.5 to 16.7.

The plant is the sampled double integrator x(k+1)=A x(k)+B u(k), with
x=[p,v]^T, T=0.1 s, reference x_r=[1,0]^T, and hard constraints
|u| <= 2 and |p| <= 1.03. The script compares an LQR loop with a clipped
actuator and an MPC loop with the same actuator and travel bounds.

The MPC quadratic program is solved in condensed form with a small active-set
solver included below, so the script only needs NumPy, SciPy, and Matplotlib.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_discrete_are


@dataclass
class Problem:
    T: float
    A: np.ndarray
    B: np.ndarray
    xr: np.ndarray
    Q: np.ndarray
    R: float
    P: np.ndarray
    K: np.ndarray
    umax: float
    pmax: float
    N: int
    Phi: np.ndarray
    Gamma: np.ndarray
    Qbar: np.ndarray
    H: np.ndarray
    Cpos: np.ndarray
    Gpos: np.ndarray
    Xrbar: np.ndarray


def prediction_matrices(A: np.ndarray, B: np.ndarray, N: int) -> tuple[np.ndarray, np.ndarray]:
    """Return Phi,Gamma such that [x1;...;xN] = Phi*x0 + Gamma*U."""
    n = A.shape[0]
    Apow = [np.eye(n)]
    for _ in range(N):
        Apow.append(Apow[-1] @ A)
    Phi = np.vstack([Apow[i] for i in range(1, N + 1)])
    Gamma = np.zeros((N * n, N))
    for i in range(1, N + 1):
        for j in range(i):
            Gamma[(i - 1) * n:i * n, j] = (Apow[i - 1 - j] @ B).ravel()
    return Phi, Gamma


def build_problem(T: float = 0.1, N: int = 30) -> Problem:
    A = np.array([[1.0, T], [0.0, 1.0]])
    B = np.array([[0.5 * T * T], [T]])
    xr = np.array([1.0, 0.0])
    Q = np.diag([10.0, 1.0e-2])
    R = 1.0e-3
    umax = 2.0
    pmax = 1.03

    P = solve_discrete_are(A, B, Q, np.array([[R]]))
    K = np.linalg.solve(B.T @ P @ B + np.array([[R]]), B.T @ P @ A)

    Phi, Gamma = prediction_matrices(A, B, N)
    n = A.shape[0]
    Qbar = np.zeros((N * n, N * n))
    for i in range(N):
        Qbar[i * n:(i + 1) * n, i * n:(i + 1) * n] = P if i == N - 1 else Q
    H = 2.0 * (Gamma.T @ Qbar @ Gamma + R * np.eye(N))

    Cpos = np.zeros((N, N * n))
    Cpos[np.arange(N), 2 * np.arange(N)] = 1.0
    Gpos = Cpos @ Gamma
    return Problem(T, A, B, xr, Q, R, P, K, umax, pmax, N,
                   Phi, Gamma, Qbar, H, Cpos, Gpos, np.tile(xr, N))


def constraints(problem: Problem, x0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return G,h for the condensed inequalities G U <= h."""
    N = problem.N
    G_input = np.vstack((np.eye(N), -np.eye(N)))
    h_input = np.r_[problem.umax * np.ones(N), problem.umax * np.ones(N)]
    p_free = problem.Cpos @ (problem.Phi @ x0)
    G = np.vstack((G_input, problem.Gpos, -problem.Gpos))
    h = np.r_[h_input, problem.pmax - p_free, problem.pmax + p_free]
    return G, h


def active_set_qp(H: np.ndarray, f: np.ndarray, G: np.ndarray, h: np.ndarray,
                  U0: np.ndarray, tol: float = 1e-9,
                  max_iter: int = 500) -> tuple[np.ndarray, bool, int]:
    """Solve min 0.5 U'HU + f'U subject to G U <= h from feasible U0."""
    U = U0.copy()
    if np.max(G @ U - h) > 1e-7:
        raise RuntimeError("The active-set solver was initialized from an infeasible point.")

    active: list[int] = []
    m, n = G.shape
    for it in range(max_iter):
        Aeq = G[active, :] if active else np.zeros((0, n))
        grad = H @ U + f
        if active:
            kkt = np.block([[H, Aeq.T], [Aeq, np.zeros((len(active), len(active)))]] )
            rhs = -np.r_[grad, np.zeros(len(active))]
            try:
                sol = np.linalg.solve(kkt, rhs)
            except np.linalg.LinAlgError:
                sol = np.linalg.lstsq(kkt, rhs, rcond=None)[0]
            d = sol[:n]
        else:
            d = -np.linalg.solve(H, grad)

        if np.linalg.norm(d) < tol:
            if active:
                lam = np.linalg.lstsq(Aeq.T, -grad, rcond=None)[0]
                j = int(np.argmin(lam))
                if lam[j] < -1e-7:
                    active.pop(j)
                    continue
            return U, True, it

        Gd = G @ d
        GU = G @ U
        alpha = 1.0
        blocking = None
        for j in range(m):
            if j in active:
                continue
            if Gd[j] > 1e-12:
                alpha_j = (h[j] - GU[j]) / Gd[j]
                if alpha_j < alpha:
                    alpha = alpha_j
                    blocking = j
        alpha = max(0.0, min(1.0, alpha))
        U = U + alpha * d
        if blocking is not None and alpha < 1.0 - 1e-12:
            active.append(blocking)
    return U, False, max_iter


def solve_mpc(problem: Problem, x0: np.ndarray, warm: np.ndarray) -> tuple[np.ndarray, bool, int]:
    G, h = constraints(problem, x0)
    c = problem.Phi @ x0 - problem.Xrbar
    f = 2.0 * problem.Gamma.T @ problem.Qbar @ c
    return active_set_qp(problem.H, f, G, h, warm)


def simulate_lqr(problem: Problem, steps: int, saturate: bool) -> tuple[np.ndarray, np.ndarray]:
    x = np.zeros(2)
    X = [x.copy()]
    U = []
    for _ in range(steps):
        u = float((-problem.K @ (x - problem.xr)).item())
        if saturate:
            u = float(np.clip(u, -problem.umax, problem.umax))
        U.append(u)
        x = problem.A @ x + problem.B.ravel() * u
        X.append(x.copy())
    return np.asarray(X), np.asarray(U)


def simulate_mpc(problem: Problem, steps: int) -> tuple[np.ndarray, np.ndarray, list[tuple[int, np.ndarray, np.ndarray, np.ndarray]]]:
    x = np.zeros(2)
    X = [x.copy()]
    Uapplied = []
    warm = np.zeros(problem.N)
    predictions = []
    snapshots = {0, 5, 10, 15}
    for k in range(steps):
        U, ok, _ = solve_mpc(problem, x, warm)
        if not ok:
            raise RuntimeError(f"MPC QP did not converge at k={k}.")
        Xpred = (problem.Phi @ x + problem.Gamma @ U).reshape(problem.N, 2)
        if k in snapshots:
            predictions.append((k, x.copy(), U.copy(), Xpred.copy()))
        u = float(U[0])
        Uapplied.append(u)
        x = problem.A @ x + problem.B.ravel() * u
        X.append(x.copy())
        warm = np.r_[U[1:], U[-1]]
    return np.asarray(X), np.asarray(Uapplied), predictions


def settling_time(X: np.ndarray, T: float, p_ref: float = 1.0) -> float | None:
    for k in range(X.shape[0]):
        if np.all(np.abs(X[k:, 0] - p_ref) < 0.02) and np.all(np.abs(X[k:, 1]) < 0.02):
            return k * T
    return None


def make_response_plot(outdir: Path, problem: Problem, sat, mpc) -> None:
    Xsat, Usat = sat
    Xmpc, Umpc, _ = mpc
    tx = problem.T * np.arange(Xmpc.shape[0])
    tu = problem.T * np.arange(Umpc.size)
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 5.2), sharex=True)

    axes[0].plot(tx, Xsat[:, 0], linestyle="--", label="saturated LQR")
    axes[0].plot(tx, Xmpc[:, 0], label="constrained MPC")
    axes[0].axhline(problem.xr[0], linestyle=":", linewidth=0.9, label=r"$p_r$")
    axes[0].axhline(problem.pmax, linestyle=":", linewidth=0.9, label=r"$p_{\max}$")
    axes[0].set_ylabel(r"position $p$ [m]")
    axes[0].set_xlim(0.0, 5.0)
    axes[0].set_ylim(-0.05, 1.70)
    axes[0].grid(True, linestyle=":", linewidth=0.6)
    axes[0].legend(loc="best", fontsize=8)

    axes[1].step(tu, Usat, where="post", linestyle="--", label="saturated LQR")
    axes[1].step(tu, Umpc, where="post", label="constrained MPC")
    axes[1].axhline(problem.umax, linestyle=":", linewidth=0.9, label=r"$\pm u_{\max}$")
    axes[1].axhline(-problem.umax, linestyle=":", linewidth=0.9)
    axes[1].set_ylabel(r"input $u$ [m/s$^2$]")
    axes[1].set_xlabel("time [s]")
    axes[1].set_ylim(-2.45, 2.45)
    axes[1].grid(True, linestyle=":", linewidth=0.6)
    axes[1].legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / "mpc-servo-mpc-closedloop.pdf", bbox_inches="tight")
    plt.close(fig)


def make_prediction_plot(outdir: Path, problem: Problem, Xmpc: np.ndarray, Umpc: np.ndarray,
                         predictions: list[tuple[int, np.ndarray, np.ndarray, np.ndarray]]) -> None:
    tx = problem.T * np.arange(Xmpc.shape[0])
    tu = problem.T * np.arange(Umpc.size)
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 5.4), sharex=False)
    axes[0].plot(tx, Xmpc[:, 0], linewidth=1.8, label="closed-loop MPC")
    for k, x, _, Xpred in predictions:
        tpred = problem.T * np.arange(k, k + problem.N + 1)
        axes[0].plot(tpred, np.r_[x[0], Xpred[:, 0]], linestyle="--", linewidth=1.0,
                     label=rf"prediction at $k={k}$")
    axes[0].axhline(problem.xr[0], linestyle=":", linewidth=0.9)
    axes[0].axhline(problem.pmax, linestyle=":", linewidth=0.9)
    axes[0].set_ylabel(r"position $p$ [m]")
    axes[0].set_xlim(0.0, 4.5)
    axes[0].set_ylim(0.0, 1.08)
    axes[0].grid(True, linestyle=":", linewidth=0.6)
    axes[0].legend(loc="lower right", fontsize=7)

    axes[1].step(tu, Umpc, where="post", linewidth=1.8, label="applied MPC input")
    for k, _, U, _ in predictions:
        tpred = problem.T * np.arange(k, k + problem.N)
        axes[1].step(tpred, U, where="post", linestyle="--", linewidth=1.0,
                     label=rf"plan at $k={k}$")
    axes[1].axhline(problem.umax, linestyle=":", linewidth=0.9)
    axes[1].axhline(-problem.umax, linestyle=":", linewidth=0.9)
    axes[1].set_ylabel(r"input $u$ [m/s$^2$]")
    axes[1].set_xlabel("time [s]")
    axes[1].set_xlim(0.0, 4.5)
    axes[1].set_ylim(-2.45, 2.45)
    axes[1].grid(True, linestyle=":", linewidth=0.6)
    axes[1].legend(loc="best", fontsize=7)
    fig.tight_layout()
    fig.savefig(outdir / "mpc-servo-receding-horizon-plans.pdf", bbox_inches="tight")
    plt.close(fig)


def make_intersample_plot(outdir: Path, problem: Problem, states, inputs) -> None:
    """Trace the held-input trajectory between the samples at 1.4 and 1.5 s."""
    k = 14
    position, velocity = states[k]
    acceleration = inputs[k]
    tau = np.linspace(0.0, problem.T, 101)
    p = position + tau * velocity + 0.5 * tau**2 * acceleration
    tau_peak = -velocity / acceleration
    peak = position + tau_peak * velocity + 0.5 * tau_peak**2 * acceleration
    sample_time = k * problem.T

    fig, ax = plt.subplots(figsize=(6.3, 3.5))
    ax.plot(sample_time + tau, 1000 * p, label="held-input trajectory")
    ax.axhline(1000 * problem.pmax, linestyle="--", color="tab:red", label="travel limit")
    ax.plot([sample_time, sample_time + problem.T], 1000 * states[k:k+2, 0],
            "o", color="tab:blue", markerfacecolor="white", label="sampled position")
    ax.plot(sample_time + tau_peak, 1000 * peak, "o", color="tab:blue")
    ax.annotate(f"Peak {1000 * peak:.2f} mm", (sample_time + tau_peak, 1000 * peak),
                xytext=(8, 7), textcoords="offset points")
    ax.set(xlabel="Time (s)", ylabel="Position (mm)", ylim=(1026, 1032.7))
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="lower left", fontsize=8)
    fig.tight_layout()
    fig.savefig(outdir / "mpc-servo-intersample.pdf")
    plt.close(fig)
    print(f"Intersample peak {peak:.5f} m at {sample_time + tau_peak:.5f} s")


def main() -> None:
    outdir = Path("generated_figures")
    outdir.mkdir(exist_ok=True)
    problem = build_problem(T=0.1, N=30)
    steps = 80
    lqr = simulate_lqr(problem, steps, saturate=False)
    sat = simulate_lqr(problem, steps, saturate=True)
    mpc = simulate_mpc(problem, steps)
    make_response_plot(outdir, problem, sat, mpc)
    make_prediction_plot(outdir, problem, mpc[0], mpc[1], mpc[2])

    make_intersample_plot(outdir, problem, mpc[0], mpc[1])

    lines = [f"LQR gain K = [{problem.K[0,0]:.6f}, {problem.K[0,1]:.6f}]"]
    for name, X, U in [
        ("unconstrained LQR", lqr[0], lqr[1]),
        ("saturated LQR", sat[0], sat[1]),
        ("constrained MPC", mpc[0], mpc[1]),
    ]:
        settled = settling_time(X, problem.T)
        settling = f"{settled:.1f} s" if settled is not None else "outside the simulation horizon"
        lines.append(f"{name:18s}: max p = {X[:,0].max():.6f}, "
                     f"max |u| = {np.abs(U).max():.6f}, "
                     f"settling time = {settling}")
    lines.append("First ten MPC inputs = " + np.array2string(mpc[1][:10], precision=4))
    print("\n".join(lines))
    print(f"Saved three servo plots in {outdir}.")


if __name__ == "__main__":
    main()
