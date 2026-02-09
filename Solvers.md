# Solvers

The PhasorArray Toolbox provides several solvers for handling **Harmonic Matrix Equations**, which are essential for analysis and control design (Lqr, $H_2$, etc.).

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
*   **`method`**: (Optional) Calculation method. `"fundamental"` is recommended.

**Interpretation:**
*   If `real(eigenvalues) < 0`: System is **Stable**.
*   If `real(eigenvalues) > 0`: System is **Unstable**.

---

## 2. Lyapunov & Sylvester Equations

Solves equations of the form:
$$ (\mathcal{A} - \mathcal{N})^H\mathcal{X} + \mathcal{X}(\mathcal{A} - \mathcal{N}) + \mathcal{Q} = 0 $$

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
Solves the Harmonic Sylvester equation: $(\mathcal{A} + \mathcal{N})\mathcal{X} + \mathcal{X}(\mathcal{B} - \mathcal{N}) + \mathcal{C} = 0$.

```matlab
X = Sylv_harmonique(A, B, C, h, w)
```

*   **`A, B, C`**: Periodic matrices `PhasorArray`.

---

## 3. Riccati Equation (LQR)

Solves the Harmonic Algebraic Riccati Equation (HARE) for optimal control:
$$ (\mathcal{A} - \mathcal{N})^*\mathcal{X} + \mathcal{X}(\mathcal{A} - \mathcal{N}) - \mathcal{X}\mathcal{B}\mathcal{R}^{-1}\mathcal{B}^*\mathcal{X} + \mathcal{Q} = 0 $$

### `RicHarmonicKlein`
Iterative solver using Kleinman's method (Newton's method).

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
