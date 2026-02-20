# Templates & Examples

Ready-to-use MATLAB templates for common periodic control and analysis tasks. Each template is self-contained — copy, paste, replace the problem data, and solve.

> [!NOTE]
> All LMI templates require [YALMIP](https://yalmip.github.io/) + an SDP solver (MOSEK, SeDuMi, SDPT3). See [Interfacing with YALMIP](Interfacing-with-YALMIP) for setup.

## Available Templates

### [Optimal Control](Templates-Optimal-Control)
| § | Template | Method |
|:-:|:---|:---|
| 1 | Periodic LQR (Schur LMI) | Change-of-variable $Y = KQ$, Schur complement |
| 2 | Periodic LQR (iterative Riccati) | `RicHarmonicKlein` — Lyapunov fixed-point |
| 3 | H₂ optimal control | Bounded-Real LMI |
| 4 | Periodic Riccati LMI | Schur form of the algebraic Riccati inequality |

### [Robust Control](Templates-Robust-Control)
| § | Template | Method |
|:-:|:---|:---|
| 1 | Polytopic stability | Common Lyapunov function over frequency polytope |
| 2 | Polytopic LQR synthesis | Gain-scheduled $K(\theta)$ over $[\omega_{\min}, \omega_{\max}]$ |
| 3 | Polytopic H₂ synthesis | Frequency-modulated performance outputs |
| 4 | μ-analysis | Bisection on structured singular value bound |

### [Periodic Observers](Templates-Periodic-Observer)
| § | Template | Method |
|:-:|:---|:---|
| 1 | Periodic Kalman filter (LMI) | Dual Schur-complement of LQR |
| 2 | Iterative Riccati observer | Dual `RicHarmonicKlein` |
| 3 | H₂ observer | Dual H₂ LMI for optimal noise rejection |

### [SPMSM End-to-End Example](Templates-SPMSM-Example)
| § | Template | Method |
|:-:|:---|:---|
| 1 | Motor model in αβ frame | Concordia transform, multi-harmonic back-EMF |
| 2 | Augmented system (integral action) | Speed tracking with integrator state |
| 3 | Polytopic LQR synthesis | Frequency-affine LMI over speed range |
| 4 | Closed-loop LPV simulation | `PhasorSS.setLPV` with $\theta = x_\text{end}$ |

### [AC/DC Converter Example](Templates-ACDC-Converter-Example)
| § | Template | Method |
|:-:|:---|:---|
| 1 | Converter model in abc frame | Bilinear average model with Laplacian $C_{33}$ |
| 2 | Multi-frequency dq transforms & output selection | Generalized Park $T_k$ at order $k$, unified output $\mathcal{C}$ |
| 3 | Harmonic equilibrium & setpoint | dq steady-state → abc phasor setpoint |
| 4 | Stabilizing harmonic state feedback | Lyapunov equation, $D = D^e - H_1 G^* P \overline{X}$ |
| 5 | Integral actions & harmonic rejection | Forwarding + pure integrators ($O = 0$) via $T_k$ in $C(t)$ |
| 6 | Time-domain control & simulation | Coincidence condition, ODE45 simulation |

---
[Return to Home](Home)
