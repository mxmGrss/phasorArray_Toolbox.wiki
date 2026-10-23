# Solvers

The PhasorArray Toolbox provides several solvers for handling **Harmonic Matrix Equations**, which are essential for analysis and control design (Lqr, $H_2$, etc.).

---

## 0. Time-Domain ODE Solvers

The toolbox relies on two distinct solver engines depending on the mathematical object being simulated.

### Matrix-Level Solver (`hmq_sim`)
The **`hmq_sim`** engine is the custom backbone for direct differential equations handled by `PhasorArray` objects (e.g., $`\dot{x}(t) = A(t)x(t) + U(t)`$).
*   **Analytical Jacobian**: Because the system is linear in $x$ with $J(t) = A(t)$, the toolbox provides the Jacobian directly to MATLAB's solvers. This allows **`ode15s`** to solve stiff periodic systems with high precision and speed.
*   **Fixed-Step Options**: Supports custom implementations of `'RK4'`, `'forward-euler'`, `'backward-euler'`, and `'trapezoidal'`.
*   **Optimization**: If **`isreal`** is true, it uses a Sine/Cosine evaluation kernel to avoid complex arithmetic, resulting in significant speedups (5x-10x).

### System-Level Solvers (MATLAB Native)
`PhasorSS` objects use the **MATLAB Control System Toolbox** backends (`ltvss` and `lpvss`).
*   **Mechanism**: The Fourier representation is converted into optimized Sin/Cos callback functions.
*   **Advantage**: Compatible with standard control tools; uses MATLAB's built-in time-varying solvers.

---

## 0b. Harmonic Division Solver (Adaptive)

The toolbox features a high-performance solver for harmonic matrix equations, which optimizes the number of harmonics $h$ dynamically to meet a precision target.

### Adaptive Convergence Engine
- **Regime Detection**: Automatically switches between **Exponential** convergence (for healthy, invertible systems) and **Algebraic** convergence (for singular or near-singular systems).
- **Log-Extrapolation Jumps**: Instead of incrementing $h$ one by one, the solver predicts the required $h$ to reach the target residual and "jumps" ahead safely.
- **Safety Jumps**: Jumps are capped at a 50% increase or +50 harmonics to prevent memory overruns.
- **Early Exit**: If a system is purely algebraic and the target $h$ is mathematically unattainable, the solver stops early to avoid wasting cycles.

Used by default in `mldivide` (`\`) and `mrdivide` (`/`).

---

## 1. Stability Analysis (Floquet)

To determine the stability of a periodic system $\dot{x}(t) = A(t)x(t)$, we compute the characteristic exponents (Floquet exponents) of the Harmonic State Matrix.

### `HmqNEig`
Computes the eigenvalues of the truncated harmonic matrix $(\mathcal{A} - \mathcal{N})$.

```matlab
eigenvalues = HmqNEig(A, h, T, [method])
```

*   **`A`**: Periodic matrix `PhasorArray`.
*   **`h`**: Truncation order (number of harmonics).
*   **`T`**: System period.

**Interpretation:**

*   If `real(eigenvalues) < 0`: System is **Stable**.
*   If `real(eigenvalues) > 0`: System is **Unstable**.

> [!WARNING]
> A finite section of a Hurwitz harmonic operator need not be Hurwitz: spurious eigenvalues appear near the extremities of the section, with the largest imaginary parts, and some may have a positive real part. Only the eigenvalues in the fundamental strip $`|\mathrm{Im}\,\lambda| \le \omega/2`$ approximate the Floquet exponents. `HmqNEig` is a numerical diagnostic, not a stability certificate; a certified Lyapunov or Riccati solution (below) proves stability.

---

## 2. Lyapunov & Sylvester Equations

Solves the periodic Lyapunov equation $`\dot P + A^\top P + PA + Q = 0`$, i.e. $`(\mathcal{A} - \mathcal{N})^* \mathcal{P} + \mathcal{P} (\mathcal{A} - \mathcal{N}) + \mathcal{Q} = 0`$ with $`\mathcal{P} = \mathcal{T}(P)`$, and the Sylvester equation $`\dot X + AX + XB + C = 0`$.

### `lyap`

```matlab
[P, info] = lyap(A, Q, 'T', T)          % Lyapunov
[X, info] = lyap(A, B, C, 'T', T)       % Sylvester
```

The unknown is the symbol $`P(t)`$, a trigonometric polynomial of order $`h`$, so the Toeplitz structure of $`\mathcal{P}`$ holds by construction. Its coefficients solve the coefficient equations by **least squares**, with all the equations kept (`'systemType', 'rectangle'`, the default): every product $`A_k P_l`$ lands in a row, up to order $`h + h_A`$. The order $`h`$ is increased until the residual meets `thresholdResidual`.

This truncation is consistent in operator norm: the error on $`\sup_t \|P(t) - P_\star(t)\|`$ tends to zero with $`h`$, geometrically for trigonometric-polynomial data (Riedinger & Daafouz, *Solving infinite-dimensional harmonic Lyapunov and Riccati equations*, corrected version). The square truncation (`'square'`), which drops the rows beyond order $`h`$, is the scheme of the published version and has no such guarantee; it is kept for comparison.

`info` carries `status`, `h`, `resnorm`, `resrelnorm` and the refinement histories; the contract is the same for `lyap`, `lyapG`, `place` and `mlHmcDivide`.

### `SylvHarmonic`

The kernel behind `lyap`, for direct use on coefficient arrays:

```matlab
X = SylvHarmonic(A, B, C, h, omega)     % dX/dt + AX + XB + C = 0, rectangle by default
```

Right multiplication uses $`B_k^\top`$ without conjugation, so complex-valued data are handled exactly.

---

## 3. Riccati Equation (LQR)

Solves $`\dot P + A^\top P + PA - PBR^{-1}B^\top P + Q = 0`$ for the stabilizing periodic solution, and returns $`K = R^{-1}B^\top P`$.

### `hare`

```matlab
[K, P, info] = hare(A, B, Q, R, 'T', T)
[K, P, info] = hare(A, B, Q, R, 'T', T, 'certify', true)
```

`hare` runs the Kleinman iteration, each step being a least-squares `lyap` solve of the closed loop $`A - BK_j`$. Started from a stabilizing gain `K0` (a DC LQR fallback is used when none is given), the iteration produces **candidates**: approximate evaluations do not inherit the monotonicity of the exact Kleinman sequence, and no unconditional convergence is claimed for it.

The guarantee comes from the a posteriori certification of the returned candidate (step 2 of Algorithm 1 in the corrected paper), run by `'certify', true` or directly:

```matlab
report = certifyHare(A, B, Q, R, P, 'T', T);
```

With $`A_c = A - SP`$, $`S = BR^{-1}B^\top`$, and $`F`$ the full Riccati residual of $`P`$, two least-squares Lyapunov solves of the closed loop, $`\dot W + A_c^\top W + WA_c = -I`$ and $`\dot Z + A_c^\top Z + ZA_c = -F`$, give the majorants $`\beta`$ and $`\delta`$ of Proposition 7. If $`\theta = 4\beta s \delta < 1`$, with $`s = \sum_k \|S_k\|`$, Theorem 8 applies:

$$ \sup_t \|P(t) - P_+(t)\| \le \varepsilon = \frac{2\delta}{1 + \sqrt{1-\theta}} , $$

and `report.costGapBound` bounds the cost excess of the implemented gain. Closed-loop stability is established by $`W(t) \succ 0`$ and $`r_W = \sum_k \|R_{W,k}\| < 1`$, a Lyapunov argument that needs no integration of the monodromy matrix and therefore holds on stiff systems.

| Field of `report` | Description |
| :--- | :--- |
| `accepted` | `true` when Theorem 8 applies |
| `status` | `"accepted"`, `"stability_not_established"`, `"small_gain_failed"` or `"nonfinite"` |
| `errorBound` | $`\varepsilon`$, bound on $`\sup_t \|P - P_+\|`$ |
| `costGapBound` | bound on the cost excess of $`K = R^{-1}B^\top P`$ |
| `beta`, `delta`, `s`, `theta` | constants of Proposition 7 and Theorem 8 |
| `auxiliaryOrder` | order of the two auxiliary Lyapunov solves (`'h'`, default: degree of $`F`$) |

When the certificate is rejected, increase the order of the iteration, or the auxiliary order `'h'` when $`\beta`$ or $`\delta`$ are pessimistic. A constant change of coordinates $`z = Tx`$ can reduce the constants on badly scaled problems. The certificate concerns the polynomial model of $`A`$, $`B`$, $`Q`$ supplied.

### `RicHarmonicKlein`

The engine behind `hare`, with the full set of tuning options (`updateMethod`, `stagnationWindow`, descriptor mass matrix `E`, forward direction for the periodic Kalman filter):

```matlab
[K, S, info] = RicHarmonicKlein(A, B, Q, R, K0, T)
```

| Field | Description |
| :--- | :--- |
| `info.status` | 0 residual target met, 1 frozen iterate, 2 stagnated, 3 `maxIter` reached |
| `info.h` | harmonic order of the returned iterate |
| `info.iter` | number of Kleinman iterations |
| `info.resRicnorm` | normalised Riccati residual of the returned iterate |
| `info.relChange` | relative change at the returned iterate |

On a stagnation or iteration-limit exit, the best iterate is returned and the scalar diagnostics describe that iterate; the histories retain every step.

---

## 4. Robust Control with LMIs (YALMIP)

The toolbox works with **YALMIP** and **MOSEK** to solve periodic LMIs. A periodic inequality is built on the symbols and imposed exactly by a Gram certificate, with no truncation order:

```matlab
P = PhasorArray.ndsdpvar(nx, nx, q);                  % real symmetric P(t) of degree q
L = -(P.d(T) + A' * P + P * A);                       % Lyapunov inequality L(t) >= mu*I
[FL, GL, cL] = L.gramConstraint(1e-3, "real");
[FP, GP, cP] = P.gramConstraint(1e-3, "real");
optimize([FL, FP], trace(phas(P, 0)), sdpsettings('solver', 'mosek'));
report = sdpval(L).checkGramCertificate(1e-3, value(GL), cL);
```

A finite Toeplitz section `T_tb(M,h) >= 0` is only a necessary condition. The full workflow, the validation of numerical certificates and a complete example are on the [Interfacing with YALMIP](Interfacing-with-YALMIP) page.

## References

1.  P. Riedinger and J. Daafouz, *"Solving infinite-dimensional harmonic Lyapunov and Riccati equations,"* IEEE TAC, 2023; corrected version deposited on HAL/arXiv.
2.  F. Vernerey, P. Riedinger and J. Daafouz, *"A TBLMI framework for harmonic robust control,"* IEEE TAC, 2025; corrected version deposited on HAL/arXiv.
3.  **[YALMIP](https://yalmip.github.io/)**: Löfberg, J. (2004). *YALMIP : A Toolbox for Modeling and Optimization in MATLAB*. In Proceedings of the CACSD Conference (pp. 284–289). Taipei, Taiwan.
