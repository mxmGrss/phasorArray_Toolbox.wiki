# PhasorSS Class

The `PhasorSS` class represents a **periodic State-Space model** of the form:

$$
\begin{cases}
\dot{x}(t) = A(\theta)x(t) + B(\theta)u(t) \\
y(t) = C(\theta)x(t) + D(\theta)u(t)
\end{cases}
$$

where matrices $A, B, C, D$ are $2\pi$-periodic in $\theta$.

The parameter $\theta$ determines the nature of the system:
*   **LTV (Linear Time-Varying)**: $\theta = \omega t$. The system is driven by a fixed frequency.
*   **LPV (Linear Parameter-Varying)**: $\theta = p(t, x, u)$. The system's periodicity depends on a varying parameter (e.g., rotor angle, phase).

## Constructor

### `PhasorSS`

```matlab
sys = PhasorSS(A, B, C, D, T, [options])
```

**Inputs:**
*   `A, B, C, D`: `PhasorArray` objects or compatible numeric matrices.
*   `T`: Period of the system (in seconds).
*   `options`: Name-value pairs:
    *   `"isReal", true`: Specifies if the system is real-valued in time domain.
    *   `"StateName"`, `"InputName"`, `"OutputName"`: Cell arrays of strings.

---

## Properties

*   **`A, B, C, D`**: System matrices (`PhasorArray`).
*   **`T`**: System period.
*   **`p`**: LPV parameter function (if applicable).
*   **`isLPV`**: Boolean flag for Linear Parameter-Varying systems.

---

## Key Methods

### 1. Simulation
Time-domain simulation of the periodic system.

*   **`step(sys, [tFinal])`**: Step response.
*   **`impulse(sys, [tFinal])`**: Impulse response.
*   **`initial(sys, x0, [tFinal])`**: Free response from initial condition `x0`.
*   **`lsim(sys, u, t, [x0])`**: Simulation with arbitrary input signal `u` over time `t`.

### 2. Frequency Analysis (Harmonic Domain)
Analysis based on the Harmonic Transfer Function (HTF).

*   **`HmqBode(sys, w_range)`**: Computes the **Bode plot** of the harmonic transfer function.
    *   Visualizes the coupling between input harmonics and output harmonics.
*   **`hmqDcGain(sys)`**: Computes the DC gain of the harmonic transfer function.

### 3. Conversion
*   **`toeplitzSS(sys)`**: Converts the periodic system into an equivalent Time-Invariant **Toeplitz State-Space** model (large LTI system).
    *   $\dot{\mathcal{X}} = (\mathcal{A} - \mathcal{N})\mathcal{X} + \mathcal{B}\mathcal{U}$
    *   $\mathcal{Y} = \mathcal{C}\mathcal{X} + \mathcal{D}\mathcal{U}$

### 4. LPV / LTV Configuration
*   **`setLTV(T)`**: Configures as a fixed-period Linear Time-Varying system.
*   **`setLPV(p)`**: Configures as a Linear Parameter-Varying system where the phase depends on a parameter $p(t, x, u)$.
