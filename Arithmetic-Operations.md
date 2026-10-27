# Arithmetic & Operations

This page explains what each arithmetic operation **actually does** to the harmonic coefficients of `PhasorArray` objects. Some operations (like `*`) involve harmonic convolution and **increase** the number of harmonics, while others (like `inv`) go through the time domain.

---

## 1. Addition & Subtraction: `+`, `-`

### Time domain

$$ C(t) = A(t) \pm B(t) $$

### Harmonic domain
Slice-by-slice addition of the phasor coefficients:

$$ C_k = A_k \pm B_k, \quad \forall k \in \{-h, \ldots, h\} $$

If `A` and `B` have different harmonic orders, `PhasorUnif` **zero-pads** the smaller one automatically.

```matlab
A = PhasorArray.random(2, 2, 3);   % h=3
B = PhasorArray.random(2, 2, 5);   % h=5
C = A + B;                          % h=5 (A is zero-padded to h=5)
```

> [!NOTE]
> This is the only operation that preserves the harmonic order exactly (modulo padding).

---

## 2. Matrix Multiplication: `*` (mtimes)

### Time domain
$$C(t) = A(t)   B(t)$$

### Harmonic domain
**Cauchy product** (discrete convolution) of the phasor sequences:
$$C_k = \sum_{\ell} A_{k-\ell}   B_\ell$$

This is why multiplication is the central operation: a simple pointwise product in the time domain becomes an infinite convolution in the harmonic domain.

```matlab
A = PhasorArray.random(2, 3, 3);   % 2×3, h=3
B = PhasorArray.random(3, 2, 5);   % 3×2, h=5
C = A * B;                          % 2×2, h=8 (harmonic order grows!)
```

> [!WARNING]
> **Harmonic growth:** if $A$ has $h_A$ harmonics and $B$ has $h_B$, then $C = A \cdot B$ has up to $h_A + h_B$ harmonics. Repeated multiplications cause harmonic order to grow rapidly.

![Harmonic Growth after Multiplication](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/harmonic_growth_multiplication.svg?raw=true)

Internally, `mtimes` delegates to `PhasorArrayTimes`, which computes the convolution along the third dimension.

---

## 3. Element-wise Multiplication: `.*` (times)

Same Cauchy product as `*`, but applied **element-by-element** instead of matrix-wise. Same harmonic growth rule.

```matlab
C = A .* B;   % element-wise, h_C = h_A + h_B
```

---

## 4. Inverse: `inv`

### Time domain
$$C(t) = A(t)^{-1}$$

### Computation
The inverse is computed **pointwise in the time domain** via a three-step process:

1. **IFFT**: convert $A$ phasors → $A(t_k)$ at many time samples
2. **Pointwise inversion**: compute $A(t_k)^{-1}$ at each sample (via `pageinv`)
3. **FFT**: convert $A^{-1}(t_k)$ back to phasors

```matlab
Ainv = inv(A);
% or equivalently:
Ainv = A^(-1);
```

> [!IMPORTANT]
> Unlike `*`, the inverse is **not** computed purely in the harmonic domain. The FFT/IFFT round-trip introduces a truncation that depends on the number of samples used. The function `PhasorInv` handles this, with options for controlling precision (`'nT'`, `'m'`, `'autoTrunc'`).

> [!WARNING]
> **YALMIP Limitation:** `inv(A)` is **not supported** when `A` contains `sdpvar` variables, as it requires a time-domain pass. See [Interfacing with YALMIP](Interfacing-with-YALMIP#limitations-non-linear-operations) for details and workarounds (Schur Complement).

> [!NOTE]
> The theoretical inverse of a periodic matrix with $h$ harmonics has **infinitely many** harmonics in general. The toolbox automatically reduces the result to keep only significant coefficients.

---

## 5. Matrix Division: `/`, `\`

### Right division `A / B` (mrdivide)
Solves $X(t) \cdot B(t) = A(t)$ directly in the harmonic domain using **adaptive harmonic scaling**.
By default, it uses `mrHmcDivide` with `autoUpdateh = true`.

```matlab
C = A / B;    % Harmonic-domain solve with adaptive h
C = mrdivide(A, B, 'thresholdResidual', 1e-9); % Pass options via the functional form
```

### Left division `A \ B` (mldivide)
Solves $A(t) \cdot X(t) = B(t)$ directly in the harmonic domain using **adaptive harmonic scaling**.
By default, it uses `mlHmcDivide` with `autoUpdateh = true`.

```matlab
C = A \ B;    % Harmonic-domain solve with adaptive h
```

> [!IMPORTANT]
> **Operator Update:** These operators now default to a **harmonic domain solve** instead of a pointwise time-domain inversion. This is more accurate and robust for periodic systems.

> [!NOTE]
> **Time-Domain Fallback:** To force the old pointwise behavior, use **`A * inv(B)`** or **`inv(A) * B`**. The `inv` function remains pointwise to allow for this specific use case.

### Element-wise division `./`, `.\`
Inverts each scalar element individually, then multiplies element-wise.

---

## 6. Transpose & Hermitian: `.'`, `'`

### Transpose `A.'`
- **Time domain**: $C(t) = A(t)^T$
- **Harmonic domain**: transpose each slice $C_k = A_k^T$

### Hermitian (conjugate transpose) `A'`
- **Time domain**: $C(t) = A(t)^H = \overline{A(t)}^T$
- **Harmonic domain**: conjugate transpose **with harmonic reversal**:
$$C_k = \overline{A_{-k}}^T$$

```matlab
A = PhasorArray.random(3, 2, 5);
At = A.';    % 2×3, h=5
Ah = A';     % 2×3, h=5 — note the harmonic reversal
```

> [!NOTE]  
> The Hermitian `'` is the adjoint with respect to the $L^2$ inner product over one period. For real-valued signals (`isreal(A) == true`), `A' == A.'`.
> See [Complex Hermitian Recipe](Interfacing-with-YALMIP#the-complex-hermitian-case-at--aht) for mirroring optimization variables.

---

## 7. Determinant & Trace: `det`, `trace`

### Determinant `det(A)`
- **Time domain**: $c(t) = \det(A(t))$
- Computed pointwise: IFFT → `det` at each sample → FFT (same mechanism as `inv`)
- Returns a **scalar PhasorArray**
- The result has infinitely many harmonics in general; auto-truncated

> [!WARNING]
> **YALMIP Limitation:** `det(A)` is **not supported** for `sdpvar` variables due to the time-domain pass required.

```matlab
A = PhasorArray.random(3, 3, 5);
[PhDet, det_t] = det(A);    % scalar PhasorArray + time-domain values

% With options (same as inv/PhasorInv):
[PhDet, det_t] = det(A, 'nT', 2, 'autoTrunc', true);
[PhDet, det_t] = det(A, 'reduceThreshold', 1e-15, 'reduceMethod', 'absolute');
```

### Trace `trace(A)`
- **Time domain**: $c(t) = \mathrm{tr}(A(t)) = \sum_i A_{ii}(t)$
- **Harmonic domain**: $c_k = \sum_i (A_{ii})_k$ (sum of diagonal phasors via `diag`)
- Computed purely in the harmonic domain (no FFT needed)

```matlab
A = PhasorArray.random(3, 3, 5);
t = trace(A);        % full phasor trace (scalar PhasorArray)
t0 = trace(A, '0');  % DC component only (scalar numeric value)
```

---

## 7b. Diagonal: `diag`

Dual semantics, like MATLAB's built-in `diag`:

- **Vector → Diagonal matrix**: if `A` is a vector PhasorArray, `diag(A)` constructs a diagonal matrix
- **Square matrix → Diagonal vector**: if `A` is square, `diag(A)` extracts the diagonal
- Supports **diagonal offset** `K`: `diag(A, K)` places/extracts on the $K$-th diagonal

```matlab
% Build a diagonal PhasorArray from a vector
v = PhasorArray.random(3, 1, 5);
D = diag(v);        % 3×3 diagonal PhasorArray
D1 = diag(v, 1);    % 4×4 with v on the +1 diagonal

% Extract the diagonal of a square PhasorArray
A = PhasorArray.random(3, 3, 5);
diagonalA = diag(A);         % 3×1 vector PhasorArray
```

> [!TIP]
> `diag` accepts **`ndsdpvar`** and **symbolic** PhasorArrays. Combined with `blkdiag`, `[A; B]`, `[A, B]`, and other constructors that also support these types, this allows building large structured optimization problems (LMIs, SDP) directly in the PhasorArray formalism.

---

## 7c. Harmonic Division Solvers: `mlHmcDivide` and `mrHmcDivide`

The core engines behind the `\` and `/` operators. They solve the system:
- `mlHmcDivide(A, B)`: $A(t)X(t) = B(t)$
- `mrHmcDivide(B, A)`: $X(t)A(t) = B(t)$

These solvers feature **Adaptive Harmonic Updates**:
1. Start with initial $h = \max(h_A, h_B) + h_A$.
2. Detect convergence regime (**Exponential** or **Algebraic**).
3. Jump forward in $h$ using log-linear extrapolation.
4. Stop when `thresholdResidual` (default $5 \cdot 10^{-4}$) is met.

```matlab
% Advanced usage with diagnostics
A = PhasorArray(3*eye(3)) + 0.05*PhasorArray.random(3,3,2);
B = PhasorArray(eye(3));
[X, info] = mlHmcDivide(A, B, 'autoUpdateh', true);
disp(info.statusMsg);
semilogy(info.h_history, max(info.resrel_history, eps), '-o');
xlabel('Harmonic order'); ylabel('Relative residual');
```

> [!TIP]
> Use the operators `\` or `/` for 99% of use cases. Direct calls to `mlHmcDivide` are mainly for retrieving the `residual` structure or forcing specific solver parameters.

---

## 8. Derivative: `d(A, T)`

### Time domain
$$C(t) = \frac{dA}{dt}(t)$$

### Harmonic domain
Multiplication by $jk\omega$:
$$C_k = jk\omega   A_k$$

where $\omega = 2\pi/T$.

```matlab
A = PhasorArray.random(3, 3, 5);
dA = d(A, 2*pi);    % derivative with period T = 2π
```

> [!NOTE]
> The derivative **preserves the harmonic order** $h$. The DC component ($k=0$) is always mapped to zero: a constant has zero derivative.

---

## 9. Anti-derivative (Integral): `antiD(A, T)`

### Time domain
$$C(t) = \int A(t)  dt \quad \text{(zero-mean primitive)}$$

### Harmonic domain
Division by $jk\omega$, **with DC forced to zero**:

$$C_k = \begin{cases} \dfrac{A_k}{jk\omega} & k \neq 0 \\\\ 0 & k = 0 \end{cases}$$

The DC component is explicitly set to zero because integrating a constant produces a linearly growing term ($A_0 \cdot t$), which is **not periodic** and therefore not representable as a `PhasorArray`. The result is the unique **zero-mean** periodic primitive.

```matlab
A = PhasorArray.random(3, 3, 5);
intA = antiD(A, 2*pi);
% intA has DC = 0 regardless of A's DC content
```

---

## 10. Matrix Power: `^` (mpower)

### Time domain
$$C(t) = A(t)^m = \underbrace{A(t) \cdot A(t) \cdots A(t)}_{m \text{ times}}$$

### Harmonic domain
Repeated Cauchy product (for integer $m > 0$):

```matlab
A2 = A^2;    % = A * A, h_C = 2*h_A
A3 = A^3;    % = A * A * A, h_C = 3*h_A
Ainv2 = A^(-2);  % = inv(A) * inv(A)
```

For **non-integer** exponents, the computation goes through the time domain via `PhasorPow`:
1. IFFT → evaluate $A(t_k)$
2. Compute $A(t_k)^m$ pointwise (matrix power)
3. FFT → reconstruct phasors

---

## 11. Element-wise Power: `.^` (power)

Applies `^` to each individual matrix element $A_{ij}(t)$ separately:

```matlab
A2 = A.^2;    % squares each element's time-domain signal
```

Internally, this iterates over `{i,j}` and calls `A{i,j}^m` (scalar mpower) for each.

---

## 12. Kronecker Operations: `kron`, `oplus`

### `kron(A, B)` — Kronecker product
$$C(t) = A(t) \otimes B(t)$$

### `oplus(A, B)` — Kronecker sum
$$C(t) = A(t) \otimes I + I \otimes B(t)$$

Also available: `troplus` ($A^T \oplus B$), `ctroplus` ($A^H \oplus B$).

---

## Quick Reference

| Operation | Time domain | Harmonic domain | Harmonic growth |
|:---|:---|:---|:---:|
| `A + B` | $A(t) + B(t)$ | $C_k = A_k + B_k$ | $\max(h_A, h_B)$ |
| `A * B` | $A(t) B(t)$ | $C_k = \sum_\ell A_{k-\ell} B_\ell$ | $h_A + h_B$ |
| `A .* B` | $A_{ij}(t) B_{ij}(t)$ | element-wise convolution | $h_A + h_B$ |
| `inv(A)` | $A(t)^{-1}$ | IFFT → invert → FFT | $\infty$ (truncated) |
| `A.'` | $A(t)^T$ | $C_k = A_k^T$ | $h_A$ |
| `A'` | $A(t)^H$ | $C_k = \overline{A_{-k}}^T$ | $h_A$ |
| `det(A)` | $\det(A(t))$ | IFFT → det → FFT | $\infty$ (truncated) |
| `trace(A)` | $\mathrm{tr}(A(t))$ | $c_k = \sum_i (A_{ii})_k$ | $h_A$ |
| `diag(v)` | $\mathrm{diag}(v(t))$ | slice-by-slice diagonal | $h_A$ |
| `lqinv(A,B)` | $\min\|A-XB\|^2$ | symbolic least-squares | configurable |
| `d(A,T)` | $\dot{A}(t)$ | $C_k = jk\omega A_k$ | $h_A$ |
| `antiD(A,T)` | $\int A(t) dt$ | $C_k = A_k/(jk\omega)$, DC → 0 | $h_A$ |
| `A^m` | $A(t)^m$ | repeated convolution | $m \cdot h_A$ |
| `A.^m` | $A_{ij}(t)^m$ | element-wise via time domain | depends |
