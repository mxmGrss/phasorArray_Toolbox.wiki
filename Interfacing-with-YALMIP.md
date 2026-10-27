# Interfacing with YALMIP

## Goal

The PhasorArray Toolbox integrates with **[YALMIP](https://yalmip.github.io/)** to solve **Linear Matrix Inequality (LMI)** problems directly on periodic systems:

1. **Declare** periodic decision variables (e.g., a Lyapunov matrix $`P(t)`$ ) as `PhasorArray` objects whose coefficients are YALMIP `sdpvar`.
2. **Build** the periodic inequality on the symbols, with the same arithmetic (`+`, `*`, `'`, `.d(T)`) as for numeric `PhasorArray` objects.
3. **Impose** $`M(t) \succeq \mu I`$ for all $`t`$ exactly, by a Gram certificate (`gramConstraint`).
4. **Solve** with a standard SDP solver (MOSEK, SeDuMi, SDPT3).
5. **Extract** the numerical result back as a `PhasorArray` of doubles, and validate the certificate (`checkGramCertificate`).

> [!NOTE]
> **Prerequisites.** [YALMIP](https://yalmip.github.io/) (Johan Löfberg) and at least one SDP solver must be installed. The toolbox has been tested with MOSEK, SeDuMi, and SDPT3.

## The Workflow at a Glance

```matlab
%% 1. Problem data
T   = 0.1;                        % period
n   = 3; q = 4;                   % state dimension, degree of P(t)
A   = PhasorArray(...);           % known periodic system matrix

%% 2. Decision variable: real symmetric periodic Lyapunov matrix
P = PhasorArray.ndsdpvar(n, n, q);           % default symmetry ["real" "symmetric"]

%% 3. Periodic Lyapunov inequality on the symbols
%    -(dP/dt + A'P + PA) >= mu*I   and   P >= mu*I,   for all t
L = -(P.d(T) + A' * P + P * A);
[FL, GL, cL] = L.gramConstraint(1e-3, "real");
[FP, GP, cP] = P.gramConstraint(1e-3, "real");

%% 4. Solve
optimize([FL, FP], trace(phas(P, 0)), sdpsettings('solver', 'mosek'));

%% 5. Extract and validate
P_opt  = sdpval(P);                                         % PhasorArray of double
report = sdpval(L).checkGramCertificate(1e-3, value(GL), cL);
report.lower                                                % certified min_t lambda_min(L(t))
```

This workflow is the backbone for stability analysis, $`H_2`$/$`H_\infty`$ synthesis, and observer design, detailed in the [Templates](Templates) section.

## 1. Creating Optimization Variables

### `ndsdpvar`, the entry point

The static method `PhasorArray.ndsdpvar` creates a `PhasorArray` whose Fourier coefficients are YALMIP decision variables.

```
P = PhasorArray.ndsdpvar(n, m, h, 'symmetry', symmetryNames)
```

Symmetries are stated on $`P(t)`$ in the time domain, never on the coefficients.

| You want… | Constructor | Result $`P(t)`$ |
|:---|:---|:---|
| Real symmetric $`P(t) = P^\top(t) \in \mathbb{R}^{n\times n}`$ | `ndsdpvar(n,n,h)` | Typical Lyapunov variable (default) |
| Real general $`K(t) \in \mathbb{R}^{n\times m}`$ | `ndsdpvar(n,m,h, 'symmetry', "real")` | Gain / feedback matrix |
| Complex general $`G(t) \in \mathbb{C}^{n\times m}`$ | `ndsdpvar(n,m,h, 'symmetry', [])` | Independent $`P_k`$ |
| Complex Hermitian $`P(t) = P^H(t)`$ | `ndsdpvar(n,n,h, 'symmetry', "hermitian")` | Lyapunov variable of a complex system |
| Complex symmetric $`P(t)^\top = P(t)`$ | `ndsdpvar(n,n,h, 'symmetry', "symmetric")` | Not Hermitian |
| Real skew-symmetric $`P(t)^\top = -P(t)`$ | `ndsdpvar(n,n,h, 'symmetry', ["real" "skewSymmetric"])` | |

The 14 symmetry names and their meaning are listed by `help phasorSymmetry`. The second output of `ndsdpvar` reports the properties the variable actually satisfies.

### Building composite structures

Once created, `ndsdpvar` variables behave like numeric `PhasorArray` objects. They combine with all standard toolbox operations:

```matlab
h = 2;
P_vec  = PhasorArray.ndsdpvar(3, 1, h, 'symmetry', "real");
A_full = PhasorArray.ndsdpvar(3, 3, h, 'symmetry', "real");

D = diag(P_vec);                                        % diagonal matrix from vector
M = [A_full, PhasorArray.zeros(3,1); P_vec.', 0];    % block concatenation
S = blkdiag(A_full, D);                                 % block-diagonal
```

## 2. Imposing a Periodic Inequality

A periodic inequality $`M(t) \succeq \mu I`$ for all $`t`$ cannot be passed directly to a solver. When $`M`$ is a Hermitian trigonometric polynomial of degree $`d`$, the matrix Fejér–Riesz theorem turns it into a finite LMI without approximation: $`M(t) \succeq \mu I`$ for all $`t`$ if and only if there exists a Gram matrix $`G \succeq 0`$ of order $`n(d+1)`$ with

$$M(t) - \mu I = V(t)^H\, G\, V(t), \qquad V(t) = \begin{bmatrix} I & e^{jt} I & \cdots & e^{jdt} I \end{bmatrix}^\top .$$

Matching Fourier coefficients gives $`d+1`$ linear equalities between $`G`$ and the coefficients of $`M`$ (Vernerey, Riedinger, Daafouz, *A TBLMI framework for harmonic robust control*, corrected version, Theorem 9). `gramConstraint` writes them:

```matlab
[F, G, cert] = M.gramConstraint(mu)            % complex Hermitian Gram, order n(d+1)
[F, G, cert] = M.gramConstraint(mu, "real")    % real symmetric Gram, order n(d+1)
```

The `"real"` basis (Proposition 3 of the same paper) requires $`M(t)`$ real symmetric. The Hermitian Gram matrix is handed to the solver as a real cone of order $`2n(d+1)`$; the real basis describes the same set of polynomials with a cone of order $`n(d+1)`$. The margin `mu` may itself be an `sdpvar`, to maximise a decay rate or to run a bisection.

> [!IMPORTANT]
> A finite Toeplitz section $`\mathcal{T}_{tb}(M, r) \succeq 0`$ is a **necessary** condition only, for any $`r`$: it tests the averages of $`x(t)^H M(t) x(t)`$ for trigonometric polynomials $`x`$ of degree $`r`$, and does not imply $`M(t) \succeq 0`$ pointwise. For example $`m(t) = 1 + 1.2\cos t`$ is negative around $`t=\pi`$, yet its section of order $`0`$ (its mean) equals $`1`$. A solution of a section-based LMI is therefore not guaranteed to satisfy the periodic inequality, whatever the order $`r`$.

### Validating the numerical certificate

A solver returns $`G`$ and the coefficients of $`M`$ only up to its tolerances: $`G`$ may be slightly indefinite and the coefficient equalities slightly violated. `checkGramCertificate` turns the numerical solution into a lower bound (Proposition 4 of the TBLMI paper). With $`E = M - \mu I - V^H G V`$ the coefficient defect,

$$M(t) \succeq \Big(\mu + (d+1)\,\lambda_{\min}(G) - \sum_k \|E_k\|\Big) I \quad \text{for all } t .$$

```matlab
report = sdpval(M).checkGramCertificate(mu, value(G), cert);
report.lower       % certified lower bound of min_t lambda_min(M(t))
report.accepted    % report.lower > 0
```

The bound is evaluated in floating point, without interval arithmetic. When `accepted` is false for a strict inequality, increase the margin `mu` and solve again.

### Supported arithmetic on `sdpvar` PhasorArrays

The following operations work as in the numeric case and produce valid YALMIP expressions:

| Operation | Example |
|:---|:---|
| Addition / subtraction | `P + Q`, `A - B` |
| Multiplication (Cauchy product) | `A * P`, `P * A` |
| Transpose / conjugate transpose | `A.'`, `A'` |
| Derivative | `P.d(T)` |
| Gram certificate | `M.gramConstraint(mu)` |
| Toeplitz section | `P.T_tb(h)` (necessary condition only) |
| `diag`, `blkdiag`, `[A; B]`, `[A, B]` | structural assembly |
| Harmonic access | `P{i,j}`, `P{i,j,k}`, `phas(P, k)` |

### Operations **not** supported with `sdpvar`

> [!WARNING]
> Operations that require a time-domain FFT/IFFT pass cannot work on decision variables:
> `inv`, `det`, `mpower` (non-integer), `logm`, `expm`.
>
> **Workaround:** reformulate the problem with a **Schur complement** or the **KYP lemma** to avoid non-linear terms. The Riccati inequality $`\dot P + A^\top P + PA - PBR^{-1}B^\top P + Q \succeq 0`$ becomes, for instance:
> ```matlab
> M = [P.d(T) + A'*P + P*A + Q, P*B; (P*B)', R];
> F = M.gramConstraint(0);
> ```

## 3. Extracting Results

After `optimize(...)` returns successfully, convert the decision variable back to numeric:

```matlab
P_opt = sdpval(P);    % PhasorArray of double
```

`sdpval(P)` is equivalent to `PhasorArray(value(P.Value))`.

## 4. Complete Example: Certified Periodic Lyapunov Stability

The system $`\dot x = A(t)x`$ is uniformly exponentially stable if there exists a periodic $`P(t) \succeq \mu I`$ with $`\dot P + A^\top P + PA \preceq -\mu I`$ for all $`t`$. Both inequalities are imposed exactly, for increasing degrees $`q`$ of $`P(t)`$, and each solution is validated:

```matlab
%% System: dx/dt = A(t)x,  A(t) real, T = 0.1
T  = 0.1;
A0 = [-5 1 0; 0 -10 1; -1 0 -15];
A1 = [0 0.5 0; 0.5 0 0; 0 0 0.3];
A  = PhasorArray(A0, A1, 'isreal', true);
n  = size(A0, 1);
mu = 1e-3;                                   % margin of both strict inequalities

for q = [1 2 4]
    % Decision variable of degree q
    P = PhasorArray.ndsdpvar(n, n, q);

    % Periodic Lyapunov inequality, degree q + A.h, imposed exactly
    L = -(P.d(T) + A' * P + P * A);
    [FL, GL, cL] = L.gramConstraint(mu, "real");
    [FP, GP, cP] = P.gramConstraint(mu, "real");

    sol = optimize([FL, FP], trace(phas(P, 0)), sdpsettings('solver', 'mosek', 'verbose', 0));
    assert(sol.problem == 0, 'Gram:Solver', 'SDP failed: %s', sol.info);

    % Certified lower bounds of min_t lambda_min(L(t)) and of P(t)
    rL = sdpval(L).checkGramCertificate(mu, value(GL), cL);
    rP = sdpval(P).checkGramCertificate(mu, value(GP), cP);
    assert(rL.accepted && rP.accepted, 'Gram:Certificate', 'Numerical certificate rejected.');
    fprintf('q = %d : %s, Gram orders %d and %d, bounds %.2e and %.2e\n', ...
        q, sol.info, size(GL,1), size(GP,1), rL.lower, rP.lower);
end
```

With MOSEK, every degree is feasible and both bounds are positive (about $`9\times 10^{-3}`$ for $`L`$, $`10^{-3}`$ for $`P`$), so stability is certified for the periodic system itself, not for a truncation of it. The Gram orders are $`n(q + 2)`$ for $`L`$ (degree $`q + 1`$) and $`n(q+1)`$ for $`P`$.

## 5. Symmetry Reference

The structure of the phasor coefficients $`A_k`$ determines the time-domain properties of $`A(t)`$. The table below gives the correspondence used by the `symmetry` names of `ndsdpvar`.

### Real-valued signals ( $`A_{-k} = \overline{A_k}`$ )

| $`A_k`$ structure | $`A(t)`$ property |
|:---|:---|
| Full (general) | Real, no symmetry |
| Symmetric ( $`A_k^\top = A_k`$ ) | Real symmetric |
| Hermitian ( $`A_k^H = A_k`$ ) | Real, $`A^\top(t) = A(-t)`$ |
| Skew-symmetric ( $`A_k^\top = -A_k`$ ) | Real skew-symmetric |
| Diagonal | Real diagonal |

### Complex-valued signals ( $`A_k`$ independent)

If every $`A_k`$ belongs to a matrix subspace (symmetric, diagonal, Toeplitz, …), then $`A(t)`$ stays in that subspace, with complex entries.

| $`A_k`$ structure | $`A(t)`$ property |
|:---|:---|
| Symmetric | Complex symmetric ( $`A(t)^\top = A(t)`$, but $`\neq A(t)^H`$ ) |
| Skew-symmetric | Complex skew-symmetric, zero diagonal |
| Hermitian ( $`A_k^H = A_k`$, `"paraHermitian"`) | $`A(t)^H = A(-t)`$, **not** pointwise Hermitian |
| $`A_{-k} = A_k^H`$ (`"hermitian"`) | Pointwise Hermitian $`A(t) = A(t)^H`$ |
| Diagonal | Complex diagonal |

## 6. Problem Size

A Gram certificate of an $`n \times n`$ inequality of degree $`d`$ adds one semidefinite cone of order $`n(d+1)`$ (real basis) or $`2n(d+1)`$ (Hermitian basis, as seen by the solver), plus the coefficient equalities. The degree is that of the inequality: for $`\dot P + A^\top P + PA`$ it is $`q + h_A`$, with $`q`$ the degree of $`P`$ and $`h_A`$ that of $`A`$. No truncation order has to be chosen.

> [!TIP]
> Start with a small degree $`q`$ for the unknowns and increase it if the problem is infeasible. `pageEnergy` shows whether the high harmonics of the data carry negligible energy: if they do, a banded model of lower degree $`h_A`$ shrinks every certificate.
