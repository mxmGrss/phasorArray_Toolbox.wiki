# Theory: Harmonic Modeling & Analysis

This page provides the theoretical background for the PhasorArray Toolbox, based on the **Sliding Fourier Decomposition** and **Harmonic State-Space (HSS)** modeling.

> **Reference**: M. Grosso, P. Riedinger, J. Daafouz, et al., *"Harmonic Control of Three-Phase AC/DC Converter With Time-Domain Guarantees,"* IEEE Transactions on Control Systems Technology, 2025.

---

## 1. Sliding Fourier Decomposition

For a complex-valued function $x \in L^2_{loc}(\mathbb{R}, \mathbb{C})$, the **Sliding Fourier Decomposition** over a window $T$ is defined as the time-varying infinite sequence $X = \mathcal{F}(x)$:

$$ X_k(t) = \frac{1}{T} \int_{t-T}^t x(\tau) e^{-j k \omega \tau} d\tau, \quad k \in \mathbb{Z} $$

where $\omega = \frac{2\pi}{T}$. Each component $X_k(t)$ is called the **$k$-th phasor**.

### The Space $\mathcal{H}$
The image of this transformation is characterised componentwise. The sliding Fourier decomposition of $x \in L^2_{loc}$ is continuous with values in $\ell^2$, and each phasor $X_k$ is locally absolutely continuous; the sequence $X$ itself is in general **not** absolutely continuous in $\ell^2$ (only when $x$ is $T$-periodic). The harmonic space is therefore

$$ \mathcal{H} = \left\{ X \in C^0(\mathbb{R}, \ell^2(\mathbb{C}^n)) \;:\; \forall k \in \mathbb{Z},\; X_k \in AC_{loc}(\mathbb{R}, \mathbb{C}^n),\;\; \dot{X}_k(t) = \dot{X}_0(t) e^{-j k \omega t} \ \text{a.e.} \right\}. $$

> **Theorem (Coincidence)**: A sequence $X \in C^0(\mathbb{R}, \ell^2(\mathbb{C}^n))$ is the sliding Fourier decomposition of some $x \in L^2_{loc}(\mathbb{R}, \mathbb{C}^n)$ if and only if $X \in \mathcal{H}$. The map $x \mapsto X$ is then a bijection between $L^2_{loc}$ and $\mathcal{H}$.
>
> *Implication*: Designing a control law in the harmonic domain $\mathcal{H}$ guarantees that a valid time-domain controller exists.

For a linear system $\dot x = A(t)x$, the harmonic model $\dot X = (\mathcal{A} - \mathcal{N})X$ holds componentwise, equivalently in the weak sense in $h^{-1}$, and $X = \mathcal{F}(x)$ is a **mild** solution: $X(t) = e^{(t-t_0)(\mathcal{A}-\mathcal{N})} X(t_0)$ in $\ell^2$. It is a classical solution in $\ell^2$ only at equilibria, because $\dot X$ belongs to $\ell^\infty$ but in general not to $\ell^2$.

> **Reference for this section**: N. Blin, P. Riedinger, J. Daafouz, L. Grimaud, P. Feyel, *"Necessary and sufficient conditions for harmonic control in continuous time,"* IEEE TAC, 2021; corrected version deposited on HAL/arXiv, which restates the functional setting above.

---

## 2. Toeplitz Transformation

The multiplication of two time-domain signals $y(t) = A(t)x(t)$ corresponds to a convolution in the frequency domain. In vector notation, this can be expressed as a linear operator using an **infinite-dimensional Toeplitz matrix** $\mathcal{A} = \mathcal{T}(A)$:

$$ {Y} = \mathcal{A} {X} $$

where $`X = \mathcal{F}(x)`$ is the fourier decomposition of x(t), and the toeplitz matrix $\mathcal{A}$ has the Block Toeplitz Stucture :

$$
\mathcal{A} = \begin{bmatrix}
\ddots & \vdots & \vdots & \vdots & \dots \\\\
\dots & A_0 & A_{-1} & A_{-2} & \dots \\\\
\dots & A_1 & A_0 & A_{-1} & \dots \\\\
\dots & A_2 & A_1 & A_0 & \dots \\\\
\dots & \vdots & \vdots & \vdots & \ddots
\end{bmatrix}
$$

Or in a Toeplitz Block formalism : 


$$
\mathcal{A} = \begin{bmatrix}
\mathcal{T}(a_{11}) & \mathcal{T}(a_{12}) & \ldots & \ldots & \mathcal{T}(a_{1m}) \\\\
\dots &  \dots &  \dots&  \dots & \dots \\\\
\mathcal{T}(a_{n1}) & \ldots & \ldots &\ldots  & \mathcal{T}(a_{nm}) 
\end{bmatrix}
$$

![Toeplitz Block Structure (Spy Plot)](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/toeplitz_structure_spy.svg?raw=true)
![Toeplitz Block Structure (Bar Mapping)](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/toeplitz_structure_barsurf.svg?raw=true)

### Two equivalent formalisms: `_tb` vs `_bt`

The toolbox provides two ways to organize this operator as a finite-dimensional matrix, depending on how the Kronecker product is structured:

| Formalism | Suffix | Structure | Function |
|:---|:---:|:---|:---|
| **Toeplitz Block** | `_tb` | $\mathcal{T}_{tb}(A) = \sum_k A_k \otimes E_k$ | `A.T_tb(h)` |
| **Block Toeplitz** | `_bt` | $\mathcal{T}_{bt}(A) = \sum_k E_k \otimes A_k$ | `A.T_bt(h)` |

where $E_k$ is the shift matrix with ones on the $k$-th diagonal.

> [!IMPORTANT]
> The two formalisms are **equivalent up to a permutation**: they represent the same operator but order the basis differently. They are **not mixable** within the same computation — always stay consistent with either `_tb` or `_bt`.

#### Comparison: TB vs BT Ordering
Visually, the difference lies in the grouping: `T_tb` groups by matrix elements (showing the blocked Toeplitz structure), while `T_bt` groups by harmonics (showing blocks of matrices).

![Comparison TB vs BT](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/toeplitz_tb_vs_bt.svg?raw=true)

### Usage

```matlab
Ar = PhasorArray.random(3, 3, 5, "symmetry", []);

% Truncated Toeplitz matrix (Toeplitz Block formalism)
T_A = Ar.T_tb(10);    % size: (2*10+1)*3 × (2*10+1)*3 = 63×63

% Block Toeplitz formalism  
B_A = Ar.T_bt(10);   % same size, different ordering

% Round-trip: PhasorArray → T_tb → fromTBMatrix → PhasorArray
A_reconstructed = PhasorArray.fromTBMatrix(T_A, 3, 'n1');
% A_reconstructed ≈ A (up to truncation at h=10)
```

> [!NOTE]
> `T_tb()` and `T_bt()` are convenience wrappers around `TB()` and `BT()`. All four names are live — use `T_tb()` / `T_bt()` in new code for readability.

### Sparse versions

For large-scale problems, use the sparse constructors:

```matlab
T_A_sparse = A.spTB(10);    % sparse Toeplitz Block
B_A_sparse = A.spBT(10);    % sparse Block Toeplitz
```

---

## 3. Harmonic State-Space Modeling

Consider a general nonlinear differential system $\dot{x} = f(t, x)$. Applying the Sliding Fourier Decomposition yields the **Harmonic State-Space** model:

$$ \dot{X} = \mathcal{F}(f(t, x)) - \mathcal{N}X $$

where $\mathcal{N}$ is the differential operator matrix:

$$ \mathcal{N} = \text{blkdiag}(\dots, -j\omega I, 0, j\omega I, \dots) $$

### Linear Time-Periodic (LTP) Systems
For an LTP system $\dot{x}(t) = A(t)x(t) + B(t)u(t)$, the harmonic model becomes a **Linear Time-Invariant (LTI)** system of infinite dimension:

$$ \dot{X} = (\mathcal{A} - \mathcal{N})X + \mathcal{B}U $$

This algebraic form allows the use of powerful LTI control techniques (Eigenvalue analysis, LMI, $H_\infty$) on periodic systems.

### Operator functions: $\mathcal{N}$ and $\mathcal{S}$

The toolbox provides the finite-dimensional truncations of the key operators:

#### Differentiation operator $\mathcal{N}$

| Function | Formalism | Formula |
|:---|:---:|:---|
| `N_tb(n, h, T)` | TB | $I_n \otimes \mathrm{diag}(jk\omega)_{k=-h}^{h}$ |
| `N_bt(n, h, T)` | BT | $\mathrm{diag}(jk\omega)_{k=-h}^{h} \otimes I_n$ |

```matlab
% Differentiation matrix for a 3-state system, h=10, period T=2π
N = N_tb(3, 10, 2*pi);   % size 63×63

% Or specify omega directly (don't provide T and omega simultaneously)
N = N_tb(3, 10, "omega", 2*pi);
```

#### Phase-shift operator $\mathcal{S}(\phi)$

| Function | Formalism | Formula |
|:---|:---:|:---|
| `S_tb(h, φ, n)` | TB | $I_n \otimes \mathrm{diag}(e^{jk\phi})_{k=-h}^{h}$ |
| `S_bt(h, φ, n)` | BT | $\mathrm{diag}(e^{jk\phi}) \cdot I_n$ (block diagonal) |

```matlab
% Phase-shift matrix for h=10, φ=2π/3, state dimension 3
S = S_tb(10, 2*pi/3, 3);
```

### Eigenvalue analysis

The **poles** of the LTP system are the eigenvalues of the Harmonic State Matrix $\mathcal{A} - \mathcal{N}$:

```matlab
A = PhasorArray.random(3, 3, 5);
T = 2*pi;

% Eigenvalues via the truncated operator (h=20)
E = eig(A.T_tb(20) - N_tb(3, 20, T));

% Or use the dedicated function:
E = HmqNEig(A, 20, T);
```

### Fourier vector representations

For working with vectorized signals in the Toeplitz formalism:

```matlab
% Fourier vector compatible with T_tb
fv = A.F_tb(10);

% Reconstruct from Fourier vector
A_back = PhasorArray.fromF_tb(fv, 3);
```

---

## 4. Exact Reconstruction

A key contribution of the toolbox theoretical foundation is the exact inverse formula. Unlike standard approximation which assumes $T$-periodicity, the exact state $x(t)$ can be recovered from harmonics $X(t)$ even during transients:

$$ x(t) = \sum_{k=-\infty}^{+\infty} X_k(t) e^{j k \omega t} + \frac{T}{2} \dot{X}_0(t) $$

The toolbox handles these transformations transparently.

---

## 5. Solving PDLMIs via the Fejér–Riesz Theorem

### From TBLMI to a pointwise inequality

A periodic differential LMI (PDLMI) such as $\dot P + A^\top P + PA \prec 0$ has, in the harmonic domain, the form of a Toeplitz-block LMI (TBLMI) $\mathcal{L}(\mathcal{P}) \preceq -\epsilon I$ on $\ell^2$, with $\mathcal{P} = \mathcal{T}(P)$. The TBLMI holds if and only if its symbol satisfies the same inequality for almost every $t$ [1, Ths. 7 and 9], so the infinite-dimensional problem is the pointwise inequality

$$ M(t) = -L\big(P(t), \dot P(t)\big) - \epsilon I \succeq 0 \quad \forall t . $$

When the data and the unknown are trigonometric polynomials, $M$ is a Hermitian matrix trigonometric polynomial of degree $d$, $M(t) = \sum_{|k|\le d} M_k e^{jkt}$ with $M_{-k} = M_k^H$, and its coefficients are affine in those of $P$, computed exactly by convolution.

### Hermitian Gram form

Let $V_d(t) = \mathrm{col}(I_m, e^{jt} I_m, \dots, e^{jdt} I_m)$. The following are equivalent [1, Th. 8], [2], [3], [4]:

1. $M(t) \succeq 0$ for all $t$;
2. there exists a Hermitian $G \succeq 0$ of order $m(d+1)$, partitioned in $m \times m$ blocks $G_{a,b}$, such that
$$ M(t) = V_d(t)^H\, G\, V_d(t), \qquad \text{i.e.} \qquad \sum_{a=0}^{d-k} G_{a,\,a+k} = M_k, \quad k = 0,\dots,d ; $$
3. $M(t) = H(t)^H H(t)$ for a matrix polynomial $H$ of degree at most $d$.

The equivalence 1 ⟺ 3 is the matrix Fejér–Riesz theorem [2], [3]. Item 2 is its Gram (trace) parameterization, standard for nonnegative trigonometric polynomials [4]: writing $H = C V_d$ gives $G = C^H C$. Item 2 is a finite LMI in $G$ and in the coefficients of $P$, with no truncation order: its size is set by the degree $d$.

### Real symmetric case: real Gram matrix

When $M(t)$ is real symmetric for all $t$ (real data), the same certificate holds with a **real** symmetric Gram matrix $\Gamma \succeq 0$ of order $m(d+1)$ [1, Prop. 3]:

$$ M(t) = \Psi_d(t)^\top\, \Gamma\, \Psi_d(t), \qquad \Psi_d(t) = \mathrm{col}\big(\psi_0 I_m,\ \sqrt2\cos(\nu_1 t) I_m,\ \sqrt2 \sin(\nu_1 t) I_m,\ \dots\big), $$

with $\psi_0 = 1$ and integer frequencies $\nu_\ell = \ell$, $\ell = 1,\dots,d/2$, when $d$ is even, and no constant term and half-integer frequencies $\nu_\ell = \ell - \tfrac12$, $\ell = 1,\dots,\tfrac{d+1}{2}$, when $d$ is odd. Writing $H = (A + jB)\Psi_d$ gives $\Gamma = A^\top A + B^\top B = \mathrm{Re}(C^H C)$. The real form is the matrix version of the scalar results of Dumitrescu [4, Ths. 2.25 and 2.27, basis (2.82)]; the off-diagonal blocks coupling the cosine and sine terms are required, since $M(-t) \neq M(t)$ in general. The Hermitian $G$ is handed to a real SDP solver as a cone of order $2m(d+1)$; $\Gamma$ describes the same set of polynomials with a cone of order $m(d+1)$.

### Sections versus certificates

The dual of the Gram program is a moment problem whose multipliers form a positive semidefinite Toeplitz matrix [4, Th. 2.14], i.e. a finite section of the Toeplitz operator of a positive measure. The finite section $\mathcal{T}_r(M) \succeq 0$, on the other hand, only tests the averages $\frac1T\int_0^T x(t)^H M(t) x(t)\,dt$ over trigonometric polynomials $x$ of degree $r$: it is a necessary condition for every $r$, never a sufficient one [1, Sec. V-A].

A numerical solution is validated a posteriori [1, Prop. 4]: if $G \succeq -\eta I$ and $E = M - V_d^H G V_d$ is the coefficient defect left by the solver, then $M(t) \succeq \big(-(d+1)\eta - \sum_k \|E_k\|\big) I$ for all $t$.

In the toolbox, item 2 is `M.gramConstraint(margin)`, the real form `M.gramConstraint(margin, "real")`, and the validation `checkGramCertificate`; see [Interfacing with YALMIP](Interfacing-with-YALMIP).

### References

1. F. Vernerey, P. Riedinger, J. Daafouz, *A TBLMI framework for harmonic robust control*, IEEE TAC, 2025; corrected version, HAL/arXiv. Theorems 7–9, Propositions 3–4.
2. M. Rosenblum, J. Rovnyak, *Hardy Classes and Operator Theory*, Oxford University Press, 1985.
3. M. A. Dritschel, J. Rovnyak, "The operator Fejér–Riesz theorem," in *A Glimpse at Hilbert Space Operators*, Oper. Theory Adv. Appl. 207, Birkhäuser, 2010, pp. 223–254.
4. B. Dumitrescu, *Positive Trigonometric Polynomials and Signal Processing Applications*, 2nd ed., Springer, Cham, 2017.
