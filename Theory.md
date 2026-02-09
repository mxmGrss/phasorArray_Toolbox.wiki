# Theory: Harmonic Modeling & Analysis

This page provides the theoretical background for the PhasorArray Toolbox.

## Use Case

The toolbox is designed for systems described by **Linear Time-Periodic (LTP)** differential equations:

$$ \dot{x}(t) = A(t)x(t) + B(t)u(t) $$

where $A(t) = A(t+T)$ and $B(t) = B(t+T)$.

Common examples include:
*   **Power Electronics**: Switched systems averaged over a switching period.
*   **Rotating Machinery**: Parameters vary with rotor position $\theta = \omega t$.
*   **Satellite Dynamics**: Motion in an elliptical orbit.

## The Harmonic Transformation

The core idea is to expand the state $x(t)$ and the matrices $A(t), B(t)$ into their **Fourier Series**:

$$ x(t) = \sum_{k=-\infty}^{\infty} X_k e^{jk\omega t}, \quad A(t) = \sum_{k=-\infty}^{\infty} A_k e^{jk\omega t} $$

By substituting these into the differential equation and balancing the harmonics, the periodic differential equation becomes an infinite system of algebraic equations:

$$ s\mathcal{X} = (\mathcal{A} - \mathcal{N})\mathcal{X} + \mathcal{B}\mathcal{U} $$

Where:
*   $\mathcal{X} = [\dots X_{-1}^T, X_0^T, X_1^T \dots]^T$ is the vector of harmonic coefficients.
*   $\mathcal{A}$ is a **Toeplitz matrix** formed by the coefficients of $A(t)$.
*   $\mathcal{N} = \text{blkdiag}(\dots -j\omega I, 0, j\omega I \dots)$ accounts for the derivative operation $\frac{d}{dt} \leftrightarrow j\omega$.

### Why is this useful?

This transformation converts a **Time-Varying (Periodic)** problem into a **Time-Invariant (Algebraic)** one. 

*   **Stability**: The eigenvalues of $(\mathcal{A} - \mathcal{N})$ determine the stability of the periodic system (Floquet Theory).
*   **Frequency Response**: The transfer function from $\mathcal{U}$ to $\mathcal{X}$ defines the **Harmonic Transfer Function (HTF)**.

## Truncation & Convergence

In practice, we must truncate the infinite series to a finite number of harmonics $h$. 

$$ \mathcal{A} \approx T_h(A) $$

The toolbox uses specific truncation algorithms that guarantee **consistency**: as $h \to \infty$, the properties of the truncated model converge to those of the original periodic system. 

> **Reference**: P. Riedinger and J. Daafouz, "Solving infinite-dimensional harmonic Lyapunov and Riccati equations," *IEEE Transactions on Automatic Control*, 2022.
