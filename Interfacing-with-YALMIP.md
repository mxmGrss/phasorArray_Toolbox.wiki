# Interfacing with YALMIP

## Goal

The PhasorArray Toolbox integrates with **[YALMIP](https://yalmip.github.io/)** to solve **Linear Matrix Inequality (LMI)** problems directly on periodic systems. The idea is simple:

1. **Declare** periodic decision variables (e.g., a Lyapunov matrix $`P(t)`$ ) as `PhasorArray` objects whose coefficients are YALMIP `sdpvar`.
2. **Build** constraints using the same arithmetic (`+`, `*`, `'`, `.d(T)`) as for numeric `PhasorArray` objects.
3. **Lift** periodic inequalities into static LMIs via the Toeplitz-Block formalism (`.T_tb(h)`).
4. **Solve** with a standard SDP solver (MOSEK, SeDuMi, SDPT3).
5. **Extract** the numerical result back as a `PhasorArray` of doubles.

> [!NOTE]
> **Prerequisites.** [YALMIP](https://yalmip.github.io/) (Johan Löfberg) and at least one SDP solver must be installed. The toolbox has been tested with MOSEK, SeDuMi, and SDPT3.

---

## The Workflow at a Glance

```matlab
%% 1. Problem data
T   = 0.1;                        % period
n   = 3; h = 5;                   % state dimension, harmonic order
A   = PhasorArray(...);            % known periodic system matrix

%% 2. Decision variable — real symmetric periodic Lyapunov matrix
P = PhasorArray.ndsdpvar(n, n, h, 'PhasorType', 'symmetric', 'real', true);

%% 3. Symbolic constraint (Periodic Lyapunov Inequality)
%    dP/dt + A'P + PA < 0   and   P > 0
H = P.d(T) + A' * P + P * A;

sz = size(H.T_tb(h), 1);
Constraints = [ P.T_tb(h) >=  1e-6 * eye(sz), ...
                H.T_tb(h) <= -1e-6 * eye(sz) ];

%% 4. Solve
optimize(Constraints, [], sdpsettings('solver', 'mosek'));

%% 5. Extract result
P_opt = sdpval(P);     % PhasorArray of double
plot(P_opt, T);         % visualize P(t) over one period
```

This workflow is the backbone for stability analysis, $`H_2`$/$`H_\infty`$ synthesis, and observer design — all detailed in the [Templates](Templates) section.

---

## 1. Creating Optimization Variables

### `ndsdpvar` — the entry point

The static method `PhasorArray.ndsdpvar` creates a `PhasorArray` whose Fourier coefficients are YALMIP decision variables.

```
P = PhasorArray.ndsdpvar(n, m, h, [PhasorType], [Name, Value])
```

**Quick recipe table:**

| You want… | Constructor | Result $A(t)$ |
|:---|:---|:---|
| Real symmetric $P(t) = P^\top(t) \in \mathbb{R}$ | `ndsdpvar(n,n,h, 'symmetric', 'real', true)` | Typical Lyapunov variable |
| Real general $K(t) \in \mathbb{R}$ | `ndsdpvar(n,m,h, 'full', 'real', true)` | Gain / feedback matrix |
| Complex general $G(t) \in \mathbb{C}$ | `ndsdpvar(n,m,h, 'full', 'real', false)` | Independent $A_k$ |
| Complex symmetric | `ndsdpvar(n,n,h, 'symmetric', 'real', false)` | $A(t)^\top = A(t) \in \mathbb{C}$ |
| Diagonal | `ndsdpvar(n,n,h, 'diagonal', 'real', true)` | Periodic diagonal weighting |
| Skew-symmetric | `ndsdpvar(n,n,h, 'skew', 'real', true)` | $A(t)^\top = -A(t)$ |

All `PhasorType` options: `'full'`, `'symmetric'` (default), `'skew'`, `'diagonal'`, `'toeplitz'`, `'hankel'`, `'rhankel'` are passed directly to YALMIP's sdpvar option. 

> [!WARNING]
> It is hence non direct to construct a HERMITIAN $`A(t) = A^H(t)`$ for complex dynamical system analysis, as it requires $`A_{-k} = A^H_k`$, use for exemple :
> ```matlab
> n = 5; h = 8;
> 
> % Positive harmonics: arbitrary complex matrices
> A_pos = ndsdpvar(n, n, h, 'full') + 1i*ndsdpvar(n, n, h, 'full');
> % DC: Hermitian
> A0 = ndsdpvar(n, n, 'hermitian');
> 
> % Assemble: A_{-k} = A_k^H
> A = PhasorArray(cat(3, flip(pagectranspose(A_pos), 3), A0, A_pos));
> ```
>

### Real-valued vs. Complex-valued

Setting `'real', true` (the default) enforces the conjugate-symmetry constraint $A_{-k} = \overline{A_k}$ and forces `imag(A_0) = 0`. This guarantees a **real-valued** time-domain signal $A(t) \in \mathbb{R}$ and halves the number of decision variables.

Setting `'real', false` makes the phasor coefficients fully independent — use this only when $A(t)$ is genuinely complex-valued.

### Building composite structures

Once created, `ndsdpvar` variables behave exactly like numeric `PhasorArray` objects. You can combine them with all standard toolbox operations:

```matlab
P_vec  = PhasorArray.ndsdpvar(5, 1, h);
A_full = PhasorArray.ndsdpvar(3, 3, h, 'PhasorType', 'full');

D = diag(P_vec);                                        % diagonal matrix from vector
M = [A_full, PhasorArray.zeros(3,1,h); P_vec.', 0];    % block concatenation
S = blkdiag(A_full, D);                                 % block-diagonal
```

---

## 2. From Periodic Inequality to Static LMI

A periodic inequality like $P(t) > 0,\;\forall t$ cannot be passed directly to a solver. The toolbox converts it into an equivalent **finite-dimensional** LMI using the Toeplitz-Block formalism:

$$P(t) > 0 \;\;\forall t \quad\Longleftrightarrow\quad \mathcal{T}_{tb}(P, h) \succ 0$$

In MATLAB:

```matlab
sz = size(P.T_tb(h), 1);          % = n × (2h+1)
Constraints = [P.T_tb(h) >= eps * eye(sz)];
```

> [!IMPORTANT]
> Always use `.T_tb(h)` (or `.T_bt(h)`) to lift periodic constraints. A raw positivity check on individual slices $P_k$ is **not** equivalent to $P(t) > 0$.

### Supported arithmetic on `sdpvar` PhasorArrays

The following operations work identically to the numeric case and produce valid YALMIP expressions:

| Operation | Example |
|:---|:---|
| Addition / subtraction | `P + Q`, `A - B` |
| Multiplication (Cauchy product) | `A * P`, `P * A` |
| Transpose / Hermitian | `A.'`, `A'` |
| Symbolic derivative | `P.d(T)` |
| Toeplitz lifting | `P.T_tb(h)`, `H.T_tb(h)` |
| `diag`, `blkdiag`, `[A; B]`, `[A, B]` | structural assembly |
| Harmonic access | `P{i,j}`, `P{i,j,k}` |

### Operations **not** supported with `sdpvar`

> [!WARNING]
> Operations that require a time-domain FFT/IFFT pass cannot work on symbolic variables:
> `inv`, `det`, `mpower` (non-integer), `logm`, `expm`.
>
> **Workaround:** reformulate the problem using the **Schur Complement** or the **KYP Lemma** to avoid non-linear terms. For example, instead of $P > 0,\; PA^{-1}P > Q$, write:
> ```matlab
> % Schur complement: [P, P; P, Q+PA+A'P] >= 0
> ```

---

## 3. Extracting Results

After `optimize(...)` returns successfully, convert symbolic `PhasorArray` back to numeric:

### Recommended: `sdpval`

```matlab
P_opt = sdpval(P);    % PhasorArray of double
```

### Manual alternative

```matlab
P_num_3D = value(P.Value);           % YALMIP's value() on the raw 3D array
P_opt    = PhasorArray(P_num_3D);    % re-wrap
```

> [!TIP]
> `sdpval(P)` is equivalent to `PhasorArray(value(P.Value))` — prefer the shorthand.

---

## 4. Complete Example: Periodic Lyapunov Stability

```matlab
%% System: dx/dt = A(t)x,  A(t) real, T = 0.1
T = 0.1;
A0 = [-5 1 0; 0 -10 1; -1 0 -15];
A1 = [0 0.5 0; 0.5 0 0; 0 0 0.3];
A  = PhasorArray(A0, A1, 'isreal', true);
n  = size(A0, 1);

%% Sweep over increasing harmonic orders
for h = [2, 5, 10]
    % Decision variable
    P = PhasorArray.ndsdpvar(n, n, h, 'PhasorType', 'symmetric', 'real', true);

    % Periodic Lyapunov Inequality
    H  = P.d(T) + A' * P + P * A;
    sz = size(H.T_tb(h), 1);

    Constraints = [ P.T_tb(h) >=  1e-6 * eye(sz), ...
                    H.T_tb(h) <= -1e-6 * eye(sz) ];

    % Solve
    sol = optimize(Constraints, [], sdpsettings('solver', 'mosek', 'verbose', 0));

    if sol.problem == 0
        P_opt = sdpval(P);
        fprintf('h = %d : FEASIBLE — energy(P) = %.4f\n', h, energy(P_opt));
    else
        fprintf('h = %d : %s\n', h, sol.info);
    end
end
```

---

## 5. Symmetry Reference

The structure of phasor coefficients $A_k$ directly determines the time-domain properties of $A(t)$. This section summarises the correspondence — essential when choosing the right `PhasorType`.

### Real-valued signals ($A_{-k} = \overline{A_k}$)

| $A_k$ structure | $A(t)$ property |
|:---|:---|
| Full (general) | Real, no symmetry |
| Symmetric ($A_k^\top = A_k$) | Real symmetric |
| Hermitian ($A_k^H = A_k$) | Real, $A^\top(t) = A(-t)$ |
| Skew-symmetric ($A_k^\top = -A_k$) | Real anti-symmetric |
| Diagonal | Real diagonal |

### Complex-valued signals ($A_k$ independent)

If every $A_k$ belongs to a matrix subspace (symmetric, diagonal, Toeplitz, …), then $A(t)$ stays in that subspace — but with complex-valued entries.

| $A_k$ structure | $A(t)$ property |
|:---|:---|
| Symmetric | Complex symmetric ($A(t)^\top = A(t)$, but $\neq A(t)^H$) |
| Skew-symmetric | Complex anti-symmetric, zero diagonal |
| Hermitian | $A(t)^H = A(-t)$ — **not** pointwise Hermitian |
| Diagonal | Complex diagonal |

<details>
<summary><b>Advanced: Making </b>$A(t)$<b> pointwise Hermitian ( </b>$A(t) = A^H(t)$<b> )</b></summary>

For $A(t) = A^H(t)$, the phasors must satisfy $A_{-k} = A_k^H$.

- With `'real', true` and `'symmetric'`, you get a **real symmetric** $A(t)$ — the simplest case.
- For a **complex Hermitian** $A(t)$, you must assemble the harmonics manually:

```matlab
n = 5; h = 8;

% Positive harmonics: arbitrary complex matrices
A_pos = ndsdpvar(n, n, h, 'full') + 1i*ndsdpvar(n, n, h, 'full');
% DC: Hermitian
A0 = ndsdpvar(n, n, 'hermitian');

% Assemble: A_{-k} = A_k^H
A = PhasorArray(cat(3, flip(pagectranspose(A_pos), 3), A0, A_pos));
```
</details>

<details>
<summary><b>Advanced: Skew-Symmetric + Conjugate case</b></summary>

When $A_k^\top = -A_k$ **and** $A_{-k} = \overline{A_k}$:

- $A_0$ is real skew-symmetric.
- $A(t)$ is a **real skew-symmetric** matrix for all $t$ (diagonal always zero).
- Eigenvalues of $A(t)$ are purely imaginary or zero.

| | Hermitian + Conjugate | Skew-symmetric + Conjugate |
|:---|:---|:---|
| $A(t)$ real? | Yes | Yes |
| Diagonal of $A(t)$ | Non-zero possible | Always zero |
| $A(t)^\top$ | $= A(-t)$ | $= -A(t)$ |
| Eigenvalues | Real (if symmetric) | Purely imaginary |
</details>

---

## 6. Performance Considerations

The `.T_tb(h)` operator produces a matrix of size $n(2h+1) \times n(2h+1)$. SDP solvers scale roughly as $O(n^3 h^3)$ per iteration.

![Toeplitz Block Structure](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/toeplitz_structure_spy.svg?raw=true)

| $n$ | $h$ | LMI size | Approx. solve time* |
|:---:|:---:|:---:|:---|
| 3 | 5 | 33 × 33 | < 1 s |
| 3 | 20 | 123 × 123 | ~ 5 s |
| 6 | 20 | 246 × 246 | ~ 30 s |
| 6 | 50 | 606 × 606 | minutes |

*Rough order of magnitude with MOSEK on a modern laptop.

> [!TIP]
> **Practical guideline:** start with a small $h$ to validate feasibility, then increase. Use `pageEnergy` to check whether the high harmonics of your system carry negligible energy — if they do, a smaller $h$ is sufficient.
