# Companion code for *Introduction to Systems and Automatic Control*

## Running a first example

Open MATLAB in the repository root and enter

```matlab
addpath('matlab')
example_rc
```

The plot shows the capacitor voltage approaching 3 V with a time constant of 2 s. Type `help eigplace`, for example, to see the inputs and outputs of the interactive pole-placement routine. The state-space simulation in Chapter 6 and the Kalman decomposition and pole-placement functions use Control System Toolbox. The pendulum, Markov-chain and queueing examples run in base MATLAB.

For the Python simulation in Chapter 22, run this command from the repository root

```sh
python3 python/mm1_batch_means.py
```

Each output row gives the number of batches, the estimated occupancy and the two endpoints of its approximate 95% confidence interval. The script uses the Python standard library. The plotting examples also use NumPy and Matplotlib. The mass–spring, magnetic-levitator and servo simulations use SciPy. You can install the plotting dependencies in your Python environment with `python3 -m pip install numpy scipy matplotlib`.

## Files by chapter

Section and figure numbers refer to the English edition. Paths in the table are relative to this folder.

| Where in the book | Companion files | What to run or look for |
|---|---|---|
| Ch. 2, Fig. 2.2 | [make_fig_borsa.py](python/figures/make_fig_borsa.py) · [price data](python/figures/fig-borsa-msft-april2026.csv) | Recreate the sampled stock-price signal from the 21 daily closing prices supplied with the script. |
| Ch. 1, §1.4.1 and Ch. 3, Example 3.1 and §3.2.3 | [pendolo_sim.m](matlab/pendolo_sim.m) · [pendolo_dyn.m](matlab/pendolo_dyn.m) | Run `pendolo_sim` to integrate the damped pendulum from a 45° release and plot its state trajectory. The second file supplies the differential equations. |
| Ch. 6, §6.4, Fig. 6.8(b) | [example_rc.m](matlab/example_rc.m) · [example_rc.py](python/example_rc.py) | Plot the closed-form response of the RC circuit to a voltage step. |
| Ch. 6, §6.4, Fig. 6.9 | [example_mass.m](matlab/example_mass.m) · [example_mass_initial.m](matlab/example_mass_initial.m) · [example_mass.py](python/example_mass.py) | Compare the printed modal formula with a free response computed from the state equations. The latter two files implement the state-space simulation. |
| Ch. 8, §8.4.1 | [kalman_rag.m](matlab/kalman_rag.m) | Compute the reachability decomposition with the reachable states first, as in the book. |
| Ch. 9, §§9.3–9.4 | [kalman_oss.m](matlab/kalman_oss.m) · [ragoss.m](matlab/ragoss.m) | Compute the observability decomposition or extract the reachable and observable subsystem. |
| Ch. 11, §11.2.3.1 | [eigplace.m](matlab/eigplace.m) | Assign the reachable poles. At the prompt, enter either polynomial coefficients or the desired roots. |
| Ch. 12, §12.2.2.1 | [ossplace.m](matlab/ossplace.m) | Assign the observable poles of the estimation error using the same two input options. |
| Ch. 14, §14.8, Figs. 14.4–14.6 | [generate_maglev_figs.py](python/figures/generate_maglev_figs.py) | Trace the levitator's Nyquist encirclement and reproduce its Bode and step-response plots. |
| Ch. 16, Figs. 16.5–16.7 | [mpc_servo.py](python/figures/mpc_servo.py) | Compare constrained MPC with saturated LQR. The servo reaches its 1.03 m travel limit at the sample instants and crosses it briefly between samples. |
| Ch. 18, §18.3 | [stationary_dtmc.m](matlab/stationary_dtmc.m) | Run the three-state weather example and normalize the null vector of (P-I). |
| Ch. 18, §18.4.2 | [hitprob.m](matlab/hitprob.m) · [hittime.m](matlab/hittime.m) | Compute the probability of reaching a target and the expected number of steps to reach it. The help examples use gambler's ruin. Both routines call [hitting_system.m](matlab/private/hitting_system.m) in MATLAB's `private` subfolder. |
| Ch. 19, §§19.2–19.3 | [cmd_embedded.m](matlab/cmd_embedded.m) · [stationary_ctmc.m](matlab/stationary_ctmc.m) | Form the jump chain from a continuous-time generator, or compute the stationary law of the repairable component. |
| Ch. 20, §20.5.1.3 | [mmm.m](matlab/mmm.m) | Compute the occupancy probability and mean sojourn time for an M/M/m queue. |
| Ch. 20, §20.6.2.1 | [ErlangB.m](matlab/ErlangB.m) · [ErlangC.m](matlab/ErlangC.m) | Evaluate blocking and waiting probabilities. `ErlangB` takes the offered load `lambda/mu`. `ErlangC` takes the per-server utilization `lambda/(m*mu)`. |
| Ch. 20, §§20.7–20.8 | [jackson.m](matlab/jackson.m) · [retichiuse_normalization.m](matlab/retichiuse_normalization.m) | Reproduce the open network's mean traversal time (0.2465 h) and the closed network's normalization constant for four customers (14.4925). |
| Ch. 22, §22.3.8 | [mm1_batch_means.py](python/mm1_batch_means.py) | Run both parts of the printed listing together. With seed 4711, the estimate is 3.79 customers. The intervals are [3.36, 4.21] for twenty batches and [3.26, 4.31] for ten. |

The Markov routines follow the book's column convention. Entry `P(i,j)` gives the probability of moving **from j to i**. A start in the target set counts as a visit at step zero. If a target can be missed forever with positive probability, `hittime` returns `Inf` for that initial state.

The three programs under `python/figures/` save their PDFs in `generated_figures/` under the directory from which you run them. The stock-price script reads the CSV beside it and works offline. The servo script includes its quadratic-program solver.

## Sources and filenames

All 14 MATLAB files supplied in `Archivio.zip` are represented here. The two filenames below follow the spellings used in the English manuscript. The other twelve retain their archive filenames.

| Archive name | Filename in this edition |
|---|---|
| `esempio_rc.m` | `example_rc.m` |
| `esempio_massa.m` | `example_mass.m` |

The numerical mass–spring MATLAB example and the two stationary-distribution examples turn unnamed printed listings into scripts. The three Markov-chain functions named in Chapters 18 and 19 were implemented from the book's definitions. The Chapter 6 Python scripts implement the computations described in the text. The Chapter 22 script joins its two printed listings. The other Python programs are adapted from the book's figure sources.

## Software named in the text

| Chapters | Commands or packages mentioned |
|---|---|
| 5–7 | MATLAB `lyap`, `expm`, `eig` and `roots`. The text also points to SciPy's `scipy.linalg.expm` and its numerical linear algebra routines. |
| 8–9 | MATLAB `null`, `svd`, `ctrbf`, `obsvf` and `minreal`. |
| 11–12 | MATLAB `place`, `acker`, `lqr` and `dlqr`. |
| 16 | MATLAB `quadprog` and the Python packages CVXPY and OSQP. |
| 17 | SimPy, SimEvents in MATLAB/Simulink, and the graphical simulators Arena, AnyLogic and FlexSim. |
| 18–20 | MATLAB `null` for invariant distributions and `factorial` in the discussion of overflow. |
| 22 | MATLAB `tcdf` and `tinv` for Student's distribution, and `chi2cdf` and `chi2inv` for chi-squared probabilities and quantiles. |
| Appendices A–B | MATLAB `cond`, `rank`, `svd`, `schur` and `pinv` for matrix computations. The incomplete-gamma example uses `gamma` and `gammainc`. |
