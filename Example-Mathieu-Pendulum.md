# Parametric Oscillators & The Mathieu Equation

Parametric resonators are a class of systems where a physical parameter (stiffness, length, inertia) varies periodically in time. Resonance occurs when the frequency of the parameter variation is close to a multiple of the system's natural frequency.

The **Mathieu Equation** is the canonical model for understanding parametric resonance and stability in Linear Time-Periodic (LTP) systems.

---

## 1. Problem Statement: The Mathieu Equation

The standard form of the Mathieu equation is given by:

$$ \ddot{x} + [a - 2q \cos(2t)] x = 0 $$

where:

- $a$ (the characteristic parameter) represents the "average" stiffness/restoring force.
- $q$ (the modulation depth) represents the amplitude of the parametric variation.
- The period of the modulation is $T = \pi$ (with angular frequency $\omega = 2$).

### Physical Interpretation: The Oscillating Pendulum

Consider a simple pendulum of length $L$ whose support point oscillates vertically with $y_s(t) = A \cos(\Omega t)$. The linearized governing equation is:

$$ \ddot{\theta} + \left[ \frac{g}{L} - \frac{A \Omega^2}{L} \cos(\Omega t) \right] \theta = 0 $$

By rescaling time (coordinate transformation), this equation maps directly to the Mathieu form. Unlike a standard resonance (forced by an external torque), here the **stability** of the equilibrium $(\theta = 0)$ is altered by the internal parameter variation.

---

## 2. Analysis via Floquet Theory (Time-Domain)

Floquet theory provides the foundational stability framework for LTP systems of the form $\dot{\mathbf{x}} = \mathbf{A}(t) \mathbf{x}$, with $\mathbf{A}(t+T) = \mathbf{A}(t)$.

### The Monodromy Matrix

The stability is determined by the behavior of the system over exactly one period $T$. Let $\Phi(t, 0)$ be the state transition matrix. The **Monodromy Matrix** is:

$$ \mathbf{M} = \Phi(T, 0) $$

The eigenvalues of $\mathbf{M}$ are called the **Floquet Multipliers** $\lambda_i$.

- **Exponential stability:** All $|\lambda_i| < 1$. Multipliers on the unit circle require semisimple Jordan blocks for bounded solutions.
- **Instability (Parametric Resonance):** At least one $|\lambda_i| > 1$.

### Floquet Exponents

The solutions can be expressed in the form $x(t) = P(t) e^{\mu t}$, where $P(t)$ is $T$-periodic and $\mu$ is the **Floquet Exponent**. The relationship between multipliers and exponents is:

$$ \lambda = e^{\mu T} \implies \text{Re}(\mu) = \frac{1}{T} \ln |\lambda| $$

---

## 3. Analysis via Harmonic State-Space (HSS)

The **Harmonic State-Space (HSS)** framework (also known as the lifting method) provides an algebraic frequency-domain alternative to time-domain integration.

### Lifting to the Harmonic Domain

By applying the **Sliding Fourier Decomposition** (see [Theory](Theory.md)), we transform the LTP system into an infinite-dimensional LTI system:

$$ \dot{\mathbf{X}} = (\mathcal{A} - \mathcal{N}) \mathbf{X} $$

Where:

- $\mathbf{X} = [\dots, X_{-h}, \dots, X_0, \dots, X_h, \dots]^T$ is the state phasor vector.
- $\mathcal{A} = \mathcal{T}(A(t))$ is the **Toeplitz matrix** of the periodic state matrix.
- $\mathcal{N} = \text{diag}( \dots, -j\omega I, 0, j\omega I, \dots)$ is the **differentiation operator**.

### The Eigenvalue Bridge

A fundamental property connects these two worlds:

> **The eigenvalues of the operator $(\mathcal{A} - \mathcal{N})$ are exactly the Floquet Exponents $\mu_i$.**

In the HSS domain, the Floquet exponents appear as "harmonic strings": if $\mu$ is an eigenvalue, then $\mu + jk\omega$ is also an eigenvalue for all $k \in \mathbb{Z}$.

### Advantages of HSS

- **No integration:** Stability is determined by a single algebraic eigenvalue problem (`eig`).
- **Scalability:** Handles high-order systems more efficiently than calculating state transition matrices.
- **Spectral Rigor:** Using the truncation principles of **Zhou (2008)** and **Vernerey (2023)**, we can compute stability with guaranteed convergence.

---

## 4. Stability Boundaries: The Strutt-Ince Diagram

The stability of the Mathieu equation depends on the parameters $(a, q)$. This dependency is traditionally visualized in the **Strutt-Ince Diagram** (or "Stability Tongues").

![Strutt-Ince Diagram](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/mathieu_stability_tongues.svg?raw=true)

- **Stability Regions:** Combinations of $(a, q)$ where all solutions are bounded (Green).
- **Unstable Regions:** Combinations where solutions grow exponentially (Red).

> [!TIP]
> **HSS for Stability Mapping:** Instead of multiple time-integrations to find the boundary, HSS allows for a "fast scan" by checking only the sign of $\text{max}(\text{Re}(\mu))$ for a grid of $(a, q)$ values.

---

## 5. Generalization: The Hill Equation

The Mathieu equation is a specific case of the broader **Hill Equation**, which allows for arbitrary periodic coefficients and damping:

$$ \ddot{x} + \beta(t) \dot{x} + \alpha(t) x = 0 $$

where $\alpha(t)$ and $\beta(t)$ are periodic. This form is common in:

- **Electrical Machines:** Harmonic modeling of torque ripple.
- **Power Converters:** Dynamics of switched-inductor systems.
- **Acoustics:** Vibrations in periodically structured media.

Using the `phasorArray_Toolbox`, the damping term $\beta(t)$ is simply another Toeplitz operator $\mathcal{B} \mathcal{N}$ added to the state matrix, maintaining the linear, algebraic nature of the solution.

---

## 6. Comparison of Workflows

![Mathieu Time Evolution](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/mathieu_time_evolution.svg?raw=true)

Above: Comparison between a stable trajectory (left) and an unstable exponential growth (right) triggered by parametric resonance.

```mermaid
graph TD
    A[LTP System: A(t)] --> B{Stability Analysis}
    
    B -->|Time Domain| C[Floquet Theory]
    C --> D[Integrate Over T]
    D --> E[Monodromy Matrix M]
    E --> F[Eigenvalues: Multipliers λ]
    F --> G[Re(μ) = ln|λ|/T]
    
    B -->|Frequency Domain| H[Harmonic State Space]
    H --> I[Fourier Expansion]
    I --> J[Truncated Toeplitz A - N]
    J --> K[Algebraic Eigenvalue Problem]
    K --> L[Eigenvalues: Exponents μ]
    
    G ---|Equivalent| L
```

### The HSS Spectrum

In the Harmonic State Space, the stability is assessed by looking at the real part of the eigenvalues of the operator $(\mathcal{A} - \mathcal{N})$.

![HSS Spectrum](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/mathieu_hss_spectrum.svg?raw=true)

---

## 7. MATLAB Implementation: Stability Check

Using the `phasorArray_Toolbox`, the stability of the Mathieu Equation can be assessed numerically as follows:

```matlab
% Mathieu parameters
a = 1.0; 
q = 0.5;
omega = 2; T = pi;

% 1. Build the LTP state matrix A(t)
% System: x_dot = [0 1 ; - (a - 2q*cos(2t)) 0 ] x
A0 = [0 1 ; -a 0];
A1 = [0 0 ; q 0];  % coefficients for exp(j*omega*t) and exp(-j*omega*t)
Ar = PhasorArray(zeros(2,2,3));
Ar = Ar.setHarmonic(0, A0);
Ar = Ar.setHarmonic(1, A1);
Ar = Ar.setHarmonic(-1, A1);

% 2. Compute Floquet Exponents via HSS (Truncation h=10)
h = 10;
mu = HmqNEig(Ar, h, T);

% 3. Check stability (extract the fundamental exponent)
max_real_mu = max(real(mu));
if max_real_mu > 1e-6
    stability_label = "UNSTABLE";
elseif max_real_mu < -1e-6
    stability_label = "EXPONENTIALLY STABLE";
else
    stability_label = "NEAR THE STABILITY BOUNDARY: check monodromy";
end

fprintf('Max Re(mu): %.4f -> %s\n', max_real_mu, ...
    stability_label);
```

---

## 8. References

1. **Zhou, J.** (2008). *Derivation and Solution of Harmonic Riccati Equations via Contraction Mapping Theorem*.
2. **Vernerey, F., et al.** (2023). *On solving infinite-dimensional Toeplitz Block LMIs*. CDC.
3. **PhasorArray Theory Guide**: See [Theory](Theory.md) for deeper details on the Toeplitz operator $\mathcal{A}$.
