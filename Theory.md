# Fourier models, harmonic operators and Gram certificates

The toolbox represents periodic signals by their Fourier coefficients. These coefficients support arithmetic, differentiation, harmonic state-space analysis and semidefinite optimization.

## Fourier coefficients and phase

For a period $T$ and phase $\theta=\omega t$, with $\omega=2\pi/T$, a degree-$h$ model is

$$A(\theta)=\sum_{k=-h}^{h}A_k e^{jk\theta}.$$

`phas(A,k)` returns $A_k$. Real-valued signals satisfy $A_{-k}=\overline{A_k}$; pointwise Hermitian matrices satisfy $A_{-k}=A_k^H$.

Multiplication is the convolution $(AB)_k=\sum_\ell A_\ell B_{k-\ell}$. Time differentiation multiplies coefficient $A_k$ by $jk\omega$. In MATLAB, `A.d(T)` differentiates with respect to time; `A.d()` uses `T=2*pi` and gives the phase derivative.

For construction, arithmetic and simulation, see [Getting Started](Getting-Started).

## Toeplitz operators

Multiplication $y(t)=A(t)x(t)$ becomes $Y=\mathcal T(A)X$ in Fourier coordinates. The block at harmonic row $r$ and column $s$ is $A_{r-s}$:

$$
\mathcal T(A)=\begin{bmatrix}
\ddots&\vdots&\vdots&\vdots&\cdots\\
\cdots&A_0&A_{-1}&A_{-2}&\cdots\\
\cdots&A_1&A_0&A_{-1}&\cdots\\
\cdots&A_2&A_1&A_0&\cdots\\
\cdots&\vdots&\vdots&\vdots&\ddots
\end{bmatrix}.
$$

The toolbox provides two orderings of the finite section retaining harmonics $-h,\ldots,h$:

| Ordering | Basis grouping | Matrix |
|---|---|---|
| `A.T_tb(h)` | State, then harmonic | $\sum_k A_k\otimes E_k$ |
| `A.T_bt(h)` | Harmonic, then state | $\sum_k E_k\otimes A_k$ |

Here $(E_k)_{rs}=1$ when $r-s=k$ and zero otherwise. The two matrices are related by a permutation. Use the same ordering for all matrices and vectors in a calculation.

![Toeplitz orderings](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/toeplitz_tb_vs_bt.svg?raw=true)

```matlab
Ar = PhasorArray.random(3, 3, 5, "symmetry", []);
T_A = Ar.T_tb(10);                         % 63-by-63, state first
B_A = Ar.T_bt(10);                         % 63-by-63, harmonic first
A_reconstructed = PhasorArray.fromTBMatrix(T_A, 3, 'n1');
T_A_sparse = Ar.spTB(10);
B_A_sparse = Ar.spBT(10);
```

`TB` and `BT` are aliases of `T_tb` and `T_bt`. `F_tb` converts a PhasorArray to Fourier coordinates in the corresponding state-first ordering; `PhasorArray.fromF_tb` reconstructs the array.

## Differentiation and phase shifts

The differentiation matrix contains $jk\omega$ on its diagonal. The phase-shift matrix multiplies harmonic $k$ by $e^{jk\phi}$, representing $A(\theta+\phi)$.

| Function | Matrix, with $k=-h,\ldots,h$ |
|---|---|
| `N_tb(n,h,T)` | $I_n\otimes\operatorname{diag}(jk\omega)$ |
| `N_bt(n,h,T)` | $\operatorname{diag}(jk\omega)\otimes I_n$ |
| `S_tb(h,phi,n)` | $I_n\otimes\operatorname{diag}(e^{jk\phi})$ |
| `S_bt(h,phi,n)` | $\operatorname{diag}(e^{jk\phi})\otimes I_n$ |

```matlab
N = N_tb(3, 10, 2*pi);       % phase derivative, 63-by-63
S = S_tb(10, 2*pi/3, 3);     % phase shift of 2*pi/3
```

## Harmonic state-space analysis

For the periodic system $\dot x=A(t)x+B(t)u$, the sliding Fourier coefficients satisfy

$$\dot X=(\mathcal A-\mathcal N)X+\mathcal B U,$$

where $\mathcal A=\mathcal T(A)$ and $\mathcal B=\mathcal T(B)$. Finite sections give numerical approximations for analysis and design:

```matlab
A = PhasorArray.random(3, 3, 5);
T = 2*pi;
E = eig(A.T_tb(20) - N_tb(3, 20, T));
E = HmqNEig(A, 20, T);
```

Floquet exponents describe exponential growth or decay. The infinite harmonic spectrum contains their shifts by integer multiples of $j\omega$. `HmqNEig(A,h,T,'fundamental')` selects representatives in the fundamental strip. Check convergence as `h` increases; [Getting Started](Getting-Started) gives a stable two-state example and its response.

## Polynomial matrix inequalities

A periodic Lyapunov inequality has the form $\dot P+A^\top P+PA\preceq-\mu I$. For polynomial data and a polynomial unknown $P$, its left-hand side is a finite Fourier polynomial whose coefficients are affine in those of $P$.

A Hermitian symbol and its infinite Toeplitz operator have the same positivity condition almost everywhere. For a continuous polynomial symbol this is pointwise positivity. The matrix Fejér–Riesz theorem gives a finite Gram representation of that condition [1–4]. In this section all polynomials are written in phase $\theta$.

### Hermitian Gram form

Let $V_d(\theta) = \mathrm{col}(I_m, e^{j\theta} I_m, \dots, e^{jd\theta} I_m)$. The following are equivalent [1–4]:

1. $M(\theta) \succeq 0$ for all $\theta$;
2. there exists a Hermitian $G \succeq 0$ of order $m(d+1)$, partitioned in $m \times m$ blocks $G_{a,b}$, such that
$$ M(\theta) = V_d(\theta)^H\, G\, V_d(\theta), \qquad \text{i.e.} \qquad \sum_{a=0}^{d-k} G_{a,\,a+k} = M_k, \quad k = 0,\dots,d ; $$
3. $M(\theta) = H(\theta)^H H(\theta)$ for a matrix polynomial $H$ of degree at most $d$.

The equivalence 1 ⟺ 3 is the matrix Fejér–Riesz theorem [2], [3]. Item 2 is its Gram (trace) parameterization, standard for nonnegative trigonometric polynomials [4]: writing $H = C V_d$ gives $G = C^H C$. Item 2 is a finite LMI in $G$ and in the coefficients of $P$, whose size is set by the degree $d$.

### Real symmetric case: real Gram matrix

When $M(\theta)$ is real symmetric for all $\theta$, the certificate can use a real symmetric Gram matrix $\Gamma \succeq 0$ of order $m(d+1)$ [1]:

$$ M(\theta) = \Psi_d(\theta)^\top\, \Gamma\, \Psi_d(\theta), \qquad \Psi_d(\theta) = \mathrm{col}\big(\psi_0 I_m,\ \sqrt2\cos(\nu_1 \theta) I_m,\ \sqrt2 \sin(\nu_1 \theta) I_m,\ \dots\big), $$

with $\psi_0 = 1$ and integer frequencies $\nu_\ell = \ell$, $\ell = 1,\dots,d/2$, when $d$ is even, and no constant term and half-integer frequencies $\nu_\ell = \ell - \tfrac12$, $\ell = 1,\dots,\tfrac{d+1}{2}$, when $d$ is odd. The real form is the matrix version of the scalar results of Dumitrescu [4, Ths. 2.25 and 2.27, basis (2.82)]; the off-diagonal blocks couple cosine and sine terms to represent the odd part of $M$. The Hermitian $G$ is handed to a real SDP solver as a cone of order $2m(d+1)$; $\Gamma$ describes the same set of polynomials with a cone of order $m(d+1)$.

### Finite sections and numerical bounds

A finite Toeplitz section tests the averages $\frac1T\int_0^T x(t)^H M(t)x(t)\,dt$ over trigonometric polynomials $x$ of a fixed degree. Its positivity is a necessary condition for $M(t)\succeq0$. Pointwise positivity is imposed by the Gram representation above.

For a computed Gram matrix, let $E=M-\mu I-V_d^HGV_d$ be the coefficient defect. The bound

$$M(\theta)\succeq\left(\mu+(d+1)\lambda_{\min}(G)-\sum_k\|E_k\|\right)I$$

accounts for both the numerical eigenvalue of $G$ and the coefficient residuals. The toolbox evaluates it in floating-point arithmetic with `checkGramCertificate`.

Use `M.gramConstraint(mu)` for a Hermitian Gram matrix, or `M.gramConstraint(mu,"real")` for the real basis. [YALMIP and Gram certificates](Interfacing-with-YALMIP) gives a complete optimization example.

## Sliding Fourier decomposition

For a transient signal $x\in L^2_{loc}$, Fourier coefficients over a moving window of length $T$ are

$$X_k(t)=\frac1T\int_{t-T}^{t}x(\tau)e^{-jk\omega\tau}\,d\tau.$$

Each component is locally absolutely continuous and satisfies $\dot X_k(t)=\dot X_0(t)e^{-jk\omega t}$ almost everywhere. The image of this transform is the space

$$\mathcal H=\left\{X\in C^0(\mathbb R,\ell^2):\ X_k\in AC_{loc},\quad\dot X_k(t)=\dot X_0(t)e^{-jk\omega t}\ \text{a.e. for every }k\right\}.$$

The coincidence theorem identifies $L^2_{loc}$ with $\mathcal H$ [5]. Regularity here is componentwise; the sequence is generally not absolutely continuous as an $\ell^2$-valued function. The harmonic differential equation is interpreted componentwise, with the associated evolution understood as a mild solution in $\ell^2$.

For continuous, piecewise continuously differentiable signals, reconstruction at regular points includes the endpoint correction

$$x(t)=\sum_{k=-\infty}^{\infty}X_k(t)e^{jk\omega t}+\frac T2\dot X_0(t).$$

For a $T$-periodic signal, the phasors are constant and the correction vanishes, giving the usual Fourier reconstruction.

## References

1. F. Vernerey, P. Riedinger, J. Daafouz, [A TBLMI framework for harmonic robust control](https://arxiv.org/abs/2311.05934).
2. M. Rosenblum, J. Rovnyak, *Hardy Classes and Operator Theory*, Oxford University Press, 1985.
3. M. A. Dritschel, J. Rovnyak, "The operator Fejér–Riesz theorem," in *A Glimpse at Hilbert Space Operators*, Oper. Theory Adv. Appl. 207, Birkhäuser, 2010, pp. 223–254.
4. B. Dumitrescu, *Positive Trigonometric Polynomials and Signal Processing Applications*, 2nd ed., Springer, Cham, 2017.

5. N. Blin, P. Riedinger, J. Daafouz, L. Grimaud and P. Feyel, [Necessary and Sufficient Conditions for Harmonic Control in Continuous Time](https://arxiv.org/abs/2101.02987), IEEE TAC 67(8), 4013–4028, 2022.
