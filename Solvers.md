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
`PhasorSS` objects leverage the **MATLAB Control System Toolbox** backends (`ltvss` and `lpvss`).
*   **Mechanism**: The Fourier representation is converted into optimized Sin/Cos callback functions.
*   **Advantage**: Ensures high compatibility with standard control tools and leverages MATLAB's robust internal time-varying solvers.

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

![Floquet Exponents Convergence](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/floquet_convergence.gif?raw=true)

---

## 2. Lyapunov & Sylvester Equations

Solves equations of the form:
$(\mathcal{A} - \mathcal{N})^* \mathcal{P} + \mathcal{P} (\mathcal{A} - \mathcal{N}) + \mathcal{Q} = 0 $

### `Lyap_Harmonique`
Solves the continuous-time Harmonic Lyapunov equation.

```matlab
X = Lyap_Harmonique(A, Q, h, w)
```

*   **`A`**: Periodic state matrix `PhasorArray`.
*   **`Q`**: State weighting matrix `PhasorArray`.
*   **`h`**: Truncation order.
*   **`w`**: Angular frequency ($\omega = 2\pi/T$).

### `Sylv_harmonique`
Solves the Harmonic Sylvester equation: $(\mathcal{A} + \mathcal{N}) \mathcal{X} + \mathcal{X} (\mathcal{B} - \mathcal{N}) + \mathcal{C} = 0$.

```matlab
X = Sylv_harmonique(A, B, C, h, w)
```

*   **`A, B, C`**: Periodic matrices `PhasorArray`.

---

## 3. Riccati Equation (LQR)

Solves the Harmonic Algebraic Riccati Equation (HARE) for optimal control: $(\mathcal{A} - \mathcal{N})^* \mathcal{X} + \mathcal{X} (\mathcal{A} - \mathcal{N}) - \mathcal{X} \mathcal{B} \mathcal{R}^{-1} \mathcal{B}^* \mathcal{X} + \mathcal{Q} = 0 $

### `RicHarmonicKlein`
Iterative solver using Kleinman's method .

```matlab
[K, S] = RicHarmonicKlein(A, B, Q, R, K0, T)
```

*   **`A, B`**: System matrices.
*   **`Q`**: State weighting matrix ($Q \ge 0$).
*   **`R`**: Input weighting matrix ($R > 0$).
*   **`K0`**: Initial stabilizing gain (Required for Newton's method).
*   **`T`**: System period.

**Returns:**
*   **`K`**: Optimal feedback gain $K(t) = R^{-1}B^T S(t)$.
*   **`S`**: Unique positive definite solution $S(t)$.

---

## 4. Robust Control with LMIs (YALMIP)

The toolbox is fully compatible with **YALMIP** and **MOSEK**, allowing you to formulate and solve Linear Matrix Inequalities (LMIs) directly in the harmonic domain.

### Example: Stability Analysis via LMI
To check if a periodic system $\dot{x} = A(t)x$ is stable, we look for a periodic Lyapunov matrix $P(t) > 0$ such that $\dot{P} + A^T P + P A < 0$.

In the harmonic domain, this becomes:

$$ (\mathcal{A} - \mathcal{N})^* \mathcal{P} + \mathcal{P} (\mathcal{A} - \mathcal{N}) < 0 $$

```matlab
% 1. Define variables
h = 10; % Harmonic order
P = PhasorArray.ndsdpvar(nx, nx, h, "PhasorType", 'symmetric', "isreal", true);

% 2. Build the LMI
% Symbolic derivative in the harmonic domain: sum( jk*omega * Pk * exp(jk*theta) )
H_stab = P.d(T) + A' * P + P * A;

% Apply Toeplitz Block (TB) formalism
LMI = [ P.T_tb(h) >= 1e-6*eye(size(P.T_tb(h),1)), ...
        H_stab.T_tb(h) <= -1e-6*eye(size(H_stab.T_tb(h),1)) ];

% 3. Solve
optimize(LMI, [], sdpsettings('solver', 'mosek'));

% 4. Analyze result
P_val = sdpval(P); 
plot(P_val, T); % Visualize the periodic Lyapunov matrix over one period
```

## References

If you use the YALMIP integration in your research, please cite:
1.  **[YALMIP](https://yalmip.github.io/)**: Löfberg, J. (2004). *YALMIP : A Toolbox for Modeling and Optimization in MATLAB*. In Proceedings of the CACSD Conference (pp. 284–289). Taipei, Taiwan.
