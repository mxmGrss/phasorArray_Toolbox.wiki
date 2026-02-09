# Theory: Harmonic Modeling & Analysis

This page provides the theoretical background for the PhasorArray Toolbox, based on the **Sliding Fourier Decomposition** and **Harmonic State-Space (HSS)** modeling.

> **Reference**: M. Grosso, P. Riedinger, J. Daafouz, et al., *"Harmonic Control of Three-Phase AC/DC Converter With Time-Domain Guarantees,"* IEEE Transactions on Control Systems Technology, 2025.

---

## 1. Sliding Fourier Decomposition

For a complex-valued function $x \in L^2_{loc}(\mathbb{R}, \mathbb{C})$, the **Sliding Fourier Decomposition** over a window $T$ is defined as the time-varying infinite sequence $X = \mathcal{F}(x)$:

$$ X_k(t) = \frac{1}{T} \int_{t-T}^t x(\tau) e^{-j k \omega \tau} d\tau, \quad k \in \mathbb{Z} $$

where $\omega = \frac{2\pi}{T}$. Each component $X_k(t)$ is called the **$k$-th phasor**.

### The Space $\mathcal{H}$
A fundamental result involves characterizing the image space of this transformation. We define the space $\mathcal{H}$ as the set of absolutely continuous functions $X \in C^a(\mathbb{R}, \ell^2(\mathbb{C}^n))$ satisfying:

$$ \dot{X}_k(t) = \dot{X}_0(t) e^{-j k \omega t} \quad \text{a.e.} $$

> **Theorem (Coincidence)**: There is a **one-to-one correspondence** (bijection) between the time-domain space $L^2_{loc}$ and the harmonic coefficient space $\mathcal{H}$.
>
> *Implication*: Designing a control law in the harmonic domain $\mathcal{H}$ guarantees that a valid time-domain controller exists.

---

## 2. Toeplitz Transformation

The multiplication of two time-domain signals $y(t) = A(t)x(t)$ corresponds to a convolution in the frequency domain. In vector notation, this can be expressed as a linear operator using an **infinite-dimensional Toeplitz matrix** $\mathcal{A} = \mathcal{T}(A)$:

$$ \mathcal{Y} = \mathcal{A} \mathcal{X} $$

where $\mathcal{A}$ has the structure:
$$
\mathcal{A} = \begin{bmatrix}
\ddots & \vdots & \vdots & \vdots & \iddots \\
\dots & A_0 & A_{-1} & A_{-2} & \dots \\
\dots & A_1 & A_0 & A_{-1} & \dots \\
\dots & A_2 & A_1 & A_0 & \dots \\
\iddots & \vdots & \vdots & \vdots & \ddots
\end{bmatrix}
$$

> **Note**: If `\iddots` does not render, use `\dots` or ommit. Here we use `\iddots` if supported, otherwise standard diagonal dots.

*(Actually, checking standard MathJax support)*: `\iddots` is not always supported. I will use a safer version with just `\ddots` and `\dots`.

$$
\mathcal{A} = \begin{bmatrix}
\ddots & \vdots & \vdots & \vdots & \dots \\
\dots & A_0 & A_{-1} & A_{-2} & \dots \\
\dots & A_1 & A_0 & A_{-1} & \dots \\
\dots & A_2 & A_1 & A_0 & \dots \\
\dots & \vdots & \vdots & \vdots & \ddots
\end{bmatrix}
$$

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

---

## 4. Exact Reconstruction

A key contribution of the toolbox theoretical foundation is the exact inverse formula. Unlike standard approximation which assumes $T$-periodicity, the exact state $x(t)$ can be recovered from harmonics $X(t)$ even during transients:

$$ x(t) = \sum_{k=-\infty}^{+\infty} X_k(t) e^{j k \omega t} + \frac{T}{2} \dot{X}_0(t) $$

The toolbox handles these transformations transparently, ensuring numerical consistency.
