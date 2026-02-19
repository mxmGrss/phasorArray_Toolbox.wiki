# Interfacing with YALMIP for Optimal Control

> [!NOTE]
> This feature relies heavily on **[YALMIP](https://yalmip.github.io/)** (developed by Johan Löfberg). Proper installation of YALMIP and a compatible solver (e.g., MOSEK, SeDuMi, SDPT3) is required for optimization.

The `PhasorArray` class seamlessly integrates with YALMIP by allowing its internal storage (`Phasor3D`) to hold `sdpvar` or `ndsdpvar` objects.

## Quick Recipes: Common Optimization Variables

| Objective | Constructor Selection | Properties of $A(t)$ |
| :--- | :--- | :--- |
| **Real Symmetric LMI** | `PhasorArray.ndsdpvar(n, n, h, 'PhasorType', 'symmetric', 'real', true)` | $A(t) = A^\top(t) \in \mathbb{R}$ |
| **Real General Matrix** | `PhasorArray.ndsdpvar(n, m, h, 'PhasorType', 'full', 'real', true)` | $A(t) \in \mathbb{R}$ |
| **Complex General Matrix**| `PhasorArray.ndsdpvar(n, m, h, 'PhasorType', 'full', 'real', false)` | $A(t) \in \mathbb{C}$ (independent $A_k$) |
| **Complex Symmetric** | `PhasorArray.ndsdpvar(n, n, h, 'PhasorType', 'symmetric', 'real', false)` | $A(t) = A^\top(t) \in \mathbb{C}$ |

> [!IMPORTANT]
> To ensure a matrix is **Positive Definite** ($A(t) > 0$), use the Toeplitz formalism: `Constraints = [A.T_tb(h) >= eps * eye(...)]`.

## Construction of Optimization Variables

Use the static method `ndsdpvar` to create the basic building blocks. The class is designed to be **fully compatible** with standard MATLAB/PhasorArray operations, allowing you to build complex ("fancy") optimization structures.

```matlab
% 1. Create building blocks
P_vec = PhasorArray.ndsdpvar(5, 1, h); % Vector-valued optimization variable
A_full = PhasorArray.ndsdpvar(3, 3, h, 'PhasorType', 'full');

% 2. Build "fancy" structures using toolbox routines
% Construct a diagonal periodic matrix from a vector variable
D = diag(P_vec); 

% Concatenate optimization variables and numeric arrays
M_fancy = [A_full, PhasorArray.zeros(3,1,h) ; 
           P_vec.', 0 ];

% Create block-diagonal matrices of sdpvars
S = blkdiag(A_full, D);
```

### Supported Variable Structures in `ndsdpvar`
The `ndsdpvar` method follows a signature compatible with YALMIP's `sdpvar`, supporting both positional and Name-Value pairs:
`ndsdpvar(n, m, h, [PhasorType], [Name, Value])`

Supported `'PhasorType'` parametrizations:
- `'full'`: Full $n \times m$ matrix (no internal symmetry).
- `'symmetric'` (default): Symmetric $n \times n$ matrix ($X_k = X_k^\top$).
- `'skew'`: Skew-symmetric ($X_k = -X_k^\top$).
- `'diagonal'`: Diagonal matrix.
- `'toeplitz'`: Symmetric Toeplitz.
- `'hankel'`: General Hankel (zero below the first anti-diagonal).
- `'rhankel'`: Symmetric Hankel.

### Real-valued vs. Complex-valued
By default, `ndsdpvar(..., 'real', true)` ensures that the resulting `PhasorArray` represents a **real-valued periodic signal** in the time domain. 
- It reduces the number of decision variables by enforcing $A_{-k} = \text{conj}(A_k)$.
- It automatically ensures `imag(A0) == 0`.

## Symmetries and Time-Domain Properties

The structure of the phasor coefficients ($A_k$) directly determines the properties of the time-domain matrix $A(t)$.

### 1. Real-Valued Signals ( $A_{-k} = \text{conj}(A_k)$ )

| If $A_k$ are... | Then $A(t)$ is... | Time-Domain Property |
| :--- | :--- | :--- |
| **Full (General)** | Real | General $A(t)$ |
| **Symmetric** ($A_k^\top = A_k$) | Real Symmetric | $A(t) = A(-t)$ (Even Function) |
| **Hermitian** ($A_k^\text{H} = A_k$) | **Real** | $A^\top(t) = A(-t)$ |
| **Imaginary + Hermitian** | **Real Anti-symmetric** | $A(t) = -A(-t)$ (Odd Function) |
| **Diagonal** | Real Diagonal | $A(t)$ is a diagonal of real signals |
| **Toeplitz** | Real Toeplitz | Shift structure is preserved |

### 2. Complex-Valued Signals ($A_k$ independent)

Since $A(t)$ is a linear combination of matrices, if all $A_k$ belong to a vector space (Symmetric, Diagonal, Toeplitz, etc.), **$A(t)$ remains in that space**, but with complex coefficients.

| If $A_k$ are... | $A(t)$ will be... | Mathematical Property |
| :--- | :--- | :--- |
| **Full** | **Complex Full** | No specific symmetry |
| **Symmetric** | **Complex Symmetric** | $A(t)^\top = A(t)$ |
| **Skew-symmetric** | **Complex Anti-symmetric** | $A(t)^\top = -A(t)$ |
| **Diagonal** | **Complex Diagonal** | $A(t)_{i,j} = 0$ if $i \neq j$ |
| **Toeplitz / Hankel** | **Complex Toeplitz / Hankel** | Repetition structure is preserved |
| **Hermitian** | **General Complex** | **$A(t)^\text{H} = A(-t)$** |
| **Purely Imaginary** | **Purely Imaginary** | $A(t) = j \times (\text{Real Matrix})$ |

---

### Technical Notes on Subtleties

#### The "Hermitian" case ($A_k^\text{H} = A_k$)
If each $A_k$ is Hermitian, $A(t)$ is **NOT** Hermitian in the classical sense. Indeed, $(A_k e^{jk\theta})^\text{H} = A_k^\text{H} e^{-jk\theta} = A_k e^{-jk\theta}$. Summing them up gives $A(t)^\text{H} = A(-t)$. The Hermiticity of the coefficients creates a link between positive and negative time.

#### The "Symmetric" case ($A_k^\top = A_k$)
$A(t)$ is a complex symmetric matrix ($A = A^\top$, but $A \neq A^\text{H}$). Unlike the real case, its eigenvalues are not necessarily real.

#### The "Skew-symmetric" case ($A_k^\top = -A_k$)
$A(t)$ is complex anti-symmetric, and its diagonal consists of zeros (even if $A_0$ is complex).

#### The "Complex Hermitian" case ( $A(t) = A^\text{H}(t)$ )
For $A(t)$ to be Hermitian in the time domain, phasors must satisfy $A_{-k} = A_k^\text{H}$.
- If using `'real', true`, $A(t)$ is Hermitian **if and only if** $A_k$ is symmetric ( $A_k = A_k^\top$ ). This produces a **real symmetric** periodic matrix.
- In this case, `A.isreal` is **`true`**, as the toolbox property specifically denotes the reality of the **time-domain signal** $A(t)$ (guaranteed by the conjugate symmetry $A_{-k} = \text{conj}(A_k)$).
- For a **complex Hermitian** $A(t)$, you must manually link the harmonics. A common workaround is to construct it from positive harmonics:

```matlab
% Dimensions and harmonic order
n = 5; 
h = 8;

% 1. Create building blocks (k > 0)
A_pos = ndsdpvar(n, n, h, 'full') + 1i*ndsdpvar(n, n, h, 'full'); 
% k = 0: Hermitian DC component
A0    = ndsdpvar(n, n, 'hermitian'); 

% 2. Assemble the full Hermitian PhasorArray: A_neg = A_pos^H
A = PhasorArray(cat(3, flip(pagectranspose(A_pos), 3), A0, A_pos));
```

---

## Advanced: Symmetries Deep Dive

<details>
<summary><b>Skew-Symmetric + Conjugate Case (Click to expand)</b></summary>

Analysis of the case where **$A_k$ are pairwise conjugate ($A_{-k} = \bar{A}_k$)** AND **skew-symmetric ($A_k^\top = -A_k$)**.

### 1. Analysis of the coefficients $A_k$
*   **$A_k^\top = -A_k$**: The base matrices are complex skew-symmetric. Their diagonal is zero, and $(A_k)_{ij} = -(A_k)_{ji}$ .
*   **$A_{-k} = \bar{A}_k$**: Reality condition for the total sum.
*   **$A_0$**: Since $A_0 = \bar{A}_0$ and $A_0^\top = -A_0$, then **$A_0$ is a real skew-symmetric matrix**.

### 2. Nature of $A(t)$
Since skew-symmetry is linear, the structure is preserved by the sum:
1.  **Reality:** $A(t)$ is **real** for all $t$.
2.  **Anti-symmetry:** $A(t)$ is a **real skew-symmetric matrix** for all $t$.
    *   $A(t)^\top = -A(t)$.
    *   Consequence: The diagonal of $A(t)$ is **zero** at all times.
3.  **Time Evolution:**
    With $A_k = R_k + j I_k$ (where $R_k, I_k$ are real skew-symmetric matrices):
    $$A(t) = A_0 + 2 \sum_{k=1}^m \left( R_k \cos(k\theta) - I_k \sin(k\theta) \right)$$
    *   $A(t)$ has an **even part** (cosine) and an **odd part** (sine).
    *   $A(t)$ has no specific temporal symmetry unless $I_k$ or $R_k$ are zero.

### 3. Comparison: Hermitian vs Skew-Symmetric (Conjugate Case)

| Property | $A_k$ Hermitian + Conjugate | $A_k$ Skew-Symmetric + Conjugate |
| :--- | :--- | :--- |
| **Is $A(t)$ real?** | **Yes** | **Yes** |
| **Diagonal of $A(t)$** | Can be non-zero | **Always zero** |
| **Relation $A(t)^\top$** | $A(t)^\top = A(-t)$ | **$A(t)^\top = -A(t)$** |
| **Temporal Relation** | None (Even + Odd) | None (Even + Odd) |
| **Eigenvalues** | Real (if $A^\top=A$) or complex | **Purely imaginary** (or zero) |
</details>

### Comparison of the "Two Worlds" Summary

| Property | Case $A_{-k} = \text{conj}(A_k)$ (Conjugate) | Case $A_k$ are independent |
| :--- | :--- | :--- |
| **Values of $A(t)$** | Real | Complex |
| **Spectrum (Eigenvalues)** | Real (if symmetric) or complex | Always complex |
| **Physical Meaning** | Classical temporal signal | Phase field / Analytical signal |
| **Link $t \to -t$** | Determined by conjugation | No link (unless $A_k$ is Hermitian) |

## Extracting Optimization Results

Once a solver has successfully finished (`optimize(Constraints, Objective)`), you need to extract the numerical values from the `PhasorArray` of `sdpvar`.

## Limitations: Non-Linear Operations

> [!WARNING]
> **YALMIP Restriction:**
> Operations that involve time-domain transformations or non-linear mapping (such as `inv`, `det`, `mpower` with non-integer exponents, or `logm`) are **not supported** on `PhasorArray` objects containing `sdpvar`. 
> - These operations typically require an IFFT/FFT cycle which YALMIP variables cannot pass through.
> - **Workaround:** For matrix inversion in LMIs, use the **Schur Complement** or the **KYP Lemma** to linearize the problem.

### 1. Shorthand: `sdpval`
The most direct way to get a numerical `PhasorArray` back:
```matlab
% X is a PhasorArray of sdpvar
X_opt = sdpval(X); 
% Returns a PhasorArray of double
```

### 2. Manual evaluation
If you need to access the underlying 3D numerical matrix or perform manual wrapping:
```matlab
% X.Value (or X.value) extracts the internal 3D ndsdpvar array
% value() is the standard YALMIP evaluation function
X_num_3D = value(X.Value); 

% Re-wrap into a PhasorArray of doubles
X_opt = PhasorArray(X_num_3D);
```

> [!TIP]
> The pattern `PhasorArray(value(X.Value))` is equivalent to `sdpval(X)`. Using `sdpval` is recommended for cleaner code.

## LMI Construction Examples

### Harmonic Lyapunov Equation
To find a periodic Lyapunov matrix $P(t) > 0$ such that $\dot{P}(t) + A^\top(t)P(t) + P(t)A(t) < 0$:

```matlab
% P is a real symmetric periodic matrix
P = PhasorArray.ndsdpvar(n, n, h, 'PhasorType', 'symmetric', 'real', true);

% 1. Derive the Periodic Lyapunov Inequality (PLI)
% .d(T) computes the symbolic time derivative: sum( jk*omega * Pk * exp(jk*theta) )
H_stab = P.d(T) + A' * P + P * A;

% 2. Apply Toeplitz Block (TB) formalism for exact harmonic constraints
% The resulting matrix size is n(2h+1) x n(2h+1)
sz_TB = size(H_stab.T_tb(h), 1);
Constraints = [H_stab.T_tb(h) <= -1e-6 * eye(sz_TB)];
Constraints = [Constraints, P.T_tb(h) >= 1e-6 * eye(sz_TB)];
```

## Useful Indexing Semantics

- **Harmonic access**: `X{k}` where $k$ is the harmonic order returns an `sdpvar` representing that specific harmonic slice.

## Performance Considerations

> [!WARNING]
> **Scaling with Harmonic Order $h$:**
> The `T_tb` operator transforms a periodic operation into a static matrix inequality of size $n(2h+1) \times n(2h+1)$. 

![Toeplitz Block Structure](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/toeplitz_structure_spy.svg?raw=true)

> - **Memory:** Toeplitz constructions scale as $O(h^2)$.
> - **Solver Complexity:** Standard SDP solvers (MOSEK, SeDuMi) typically scale cubically with the size of the constraint. 
> - **Recommendation:** For very high $h$ (> 100), consider using frequency-domain discretization or localized constraints to maintain performance.
