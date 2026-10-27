# YALMIP and Gram certificates

Use Fourier coefficients as decision variables to find a periodic Lyapunov function or design feedback. `gramConstraint` converts a polynomial matrix inequality into a semidefinite program; `checkGramCertificate` checks the resulting numerical bound.

Install [YALMIP](https://yalmip.github.io/) and an SDP solver. The example below uses MOSEK.

## A periodic Lyapunov function

The system $`\dot x = A(t)x`$ is uniformly exponentially stable if there exists a periodic $`P(t) \succeq \mu I`$ with $`\dot P + A^\top P + PA \preceq -\mu I`$ for all $`t`$. For the three-state model below, minimize the mean trace of $`P`$ at degrees $`q=1,2,4`$:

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

With MOSEK, every degree is feasible and both bounds are positive (about $`9\times 10^{-3}`$ for $`L`$, $`10^{-3}`$ for $`P`$), which certifies stability of this periodic model. The Gram orders are $`n(q + 2)`$ for $`L`$ (degree $`q + 1`$) and $`n(q+1)`$ for $`P`$.

## Creating optimization variables

The static method `PhasorArray.ndsdpvar` creates a `PhasorArray` whose Fourier coefficients are YALMIP decision variables.

```
P = PhasorArray.ndsdpvar(n, m, h, 'symmetry', symmetryNames)
```

The `symmetry` option specifies the time-domain matrix $`P(t)`$.

| You want… | Constructor | Result $`P(t)`$ |
|:---|:---|:---|
| Real symmetric $`P(t) = P^\top(t) \in \mathbb{R}^{n\times n}`$ | `ndsdpvar(n,n,h)` | Typical Lyapunov variable (default) |
| Real general $`K(t) \in \mathbb{R}^{n\times m}`$ | `ndsdpvar(n,m,h, 'symmetry', "real")` | Gain / feedback matrix |
| Complex general $`G(t) \in \mathbb{C}^{n\times m}`$ | `ndsdpvar(n,m,h, 'symmetry', [])` | Independent $`P_k`$ |
| Complex Hermitian $`P(t) = P^H(t)`$ | `ndsdpvar(n,n,h, 'symmetry', "hermitian")` | Lyapunov variable of a complex system |
| Complex symmetric $`P(t)^\top = P(t)`$ | `ndsdpvar(n,n,h, 'symmetry', "symmetric")` | Transpose symmetry |
| Real skew-symmetric $`P(t)^\top = -P(t)`$ | `ndsdpvar(n,n,h, 'symmetry', ["real" "skewSymmetric"])` | |

The 14 symmetry names and their meaning are listed by `help phasorSymmetry`. The second output of `ndsdpvar` reports the properties the variable actually satisfies.

### Building composite structures

Assemble diagonal and block matrices from these variables:

```matlab
h = 2;
P_vec  = PhasorArray.ndsdpvar(3, 1, h, 'symmetry', "real");
A_full = PhasorArray.ndsdpvar(3, 3, h, 'symmetry', "real");

D = diag(P_vec);                                        % diagonal matrix from vector
M = [A_full, PhasorArray.zeros(3,1); P_vec.', 0];    % block concatenation
S = blkdiag(A_full, D);                                 % block-diagonal
```

## Imposing a periodic inequality

Let $`M`$ be an $`n\times n`$ Hermitian trigonometric polynomial of degree $`d`$. By the matrix Fejér–Riesz theorem, $`M(t) \succeq \mu I`$ at every $`t`$ is equivalent to the existence of a Gram matrix $`G \succeq 0`$ of order $`n(d+1)`$ satisfying

$$M(t) - \mu I = V(t)^H\, G\, V(t), \qquad V(t) = \begin{bmatrix} I & e^{j\theta} I & \cdots & e^{jd\theta} I \end{bmatrix}^\top .$$

Here $\theta=2\pi t/T$. Matching Fourier coefficients gives $`d+1`$ linear equalities between $`G`$ and the coefficients of $`M`$ ([Vernerey, Riedinger and Daafouz](https://arxiv.org/abs/2311.05934)). `gramConstraint` writes them:

```matlab
[F, G, cert] = M.gramConstraint(mu)            % complex Hermitian Gram, order n(d+1)
[F, G, cert] = M.gramConstraint(mu, "real")    % real symmetric Gram, order n(d+1)
```

The `"real"` basis requires $`M(t)`$ real symmetric. The Hermitian Gram matrix is handed to the solver as a real cone of order $`2n(d+1)`$; the real basis describes the same set of polynomials with a cone of order $`n(d+1)`$. The margin `mu` may itself be an `sdpvar` to optimize a uniform lower bound.

### Finite Toeplitz sections

Positivity of a finite Toeplitz section is a necessary condition for pointwise positivity. For example, `m(t)=1+1.2*cos(t)` has a positive mean (the order-zero section) and takes the value `-0.2` at `t=pi`. Use `gramConstraint` to impose positivity at every phase.

### Validating the numerical certificate

A solver returns $`G`$ and the coefficients of $`M`$ only up to its tolerances: $`G`$ may be slightly indefinite and the coefficient equalities slightly violated. `checkGramCertificate` turns the numerical solution into a lower bound (Proposition 4 of the TBLMI paper). With $`E = M - \mu I - V^H G V`$ the coefficient defect,

$$M(t) \succeq \Big(\mu + (d+1)\,\lambda_{\min}(G) - \sum_k \|E_k\|\Big) I \quad \text{for all } t .$$

```matlab
report = sdpval(M).checkGramCertificate(mu, value(G), cert);
report.lower       % certified lower bound of min_t lambda_min(M(t))
report.accepted    % report.lower > 0
```

The bound is evaluated in floating-point arithmetic. When `accepted` is false for a strict inequality, increase the margin `mu` and solve again.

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

<a id="limitations-non-linear-operations"></a>

### Keeping the optimization affine

For an SDP, keep each coefficient affine in the decision variables. Products such as `A*P` are affine when `A` is known. Inverse and matrix-function operations (`inv`, `det`, non-integer powers, `logm`, `expm`) require numeric coefficients.

With known `A`, `B`, `Q` and constant positive-definite `R`, express the Riccati inequality through its Schur complement:

```matlab
M = [P.d(T) + A'*P + P*A + Q, P*B; (P*B)', R];
F = M.gramConstraint(0);
```

This imposes $\dot P+A^\top P+PA+Q-PBR^{-1}B^\top P\succeq0$ at every phase.

## Extracting results

After `optimize(...)` returns successfully, convert the decision variable back to numeric:

```matlab
P_opt = sdpval(P);    % PhasorArray of double
```

`sdpval(P)` is equivalent to `PhasorArray(value(P.Value))`.

## Symmetry reference

The structure of the phasor coefficients $`A_k`$ determines the time-domain properties of $`A(t)`$. The table below gives the correspondence used by the `symmetry` names of `ndsdpvar`.

### Real-valued signals ( $`A_{-k} = \overline{A_k}`$ )

| $`A_k`$ structure | $`A(t)`$ property |
|:---|:---|
| Full (general) | Real, no symmetry |
| Symmetric ( $`A_k^\top = A_k`$ ) | Real symmetric |
| Hermitian ( $`A_k^H = A_k`$ ) | Real, $`A^\top(t) = A(-t)`$ |
| Skew-symmetric ( $`A_k^\top = -A_k`$ ) | Real skew-symmetric |
| Diagonal | Real diagonal |

<a id="the-complex-hermitian-case-at--aht"></a>

### Complex-valued signals ( $`A_k`$ independent)

If every $`A_k`$ belongs to a matrix subspace (symmetric, diagonal, Toeplitz, …), then $`A(t)`$ stays in that subspace, with complex entries.

| $`A_k`$ structure | $`A(t)`$ property |
|:---|:---|
| Symmetric | Complex symmetric ( $`A(t)^\top = A(t)`$ ) |
| Skew-symmetric | Complex skew-symmetric, zero diagonal |
| Hermitian ( $`A_k^H = A_k`$, `"paraHermitian"`) | $`A(t)^H = A(-t)`$, Conjugate-transpose time reversal |
| $`A_{-k} = A_k^H`$ (`"hermitian"`) | Pointwise Hermitian $`A(t) = A(t)^H`$ |
| Diagonal | Complex diagonal |

## Problem size

A Gram certificate of an $`n \times n`$ inequality of degree $`d`$ adds one semidefinite cone of order $`n(d+1)`$ (real basis) or $`2n(d+1)`$ (Hermitian basis, as seen by the solver), plus the coefficient equalities. The degree is that of the inequality: for $`\dot P + A^\top P + PA`$ it is $`q + h_A`$, with $`q`$ the degree of $`P`$ and $`h_A`$ that of $`A`$.

Start with a small degree $`q`$ for the unknowns and increase it if the problem is infeasible. `pageEnergy` shows whether the high harmonics of the data carry negligible energy: if they do, a banded model of lower degree $`h_A`$ shrinks every certificate.
