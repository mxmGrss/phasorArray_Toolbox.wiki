# Simulation Guide

This guide details how to simulate Time-Periodic systems using the PhasorArray Toolbox.
It is critical to distinguish between **Matrix-level simulation** (`PhasorArray`) and **System-level simulation** (`PhasorSS`), as they solve different equations and use different solvers.

## Quick Summary

| Scenario | Class | Equation Solved | Backend Solver | Optimized By |
| :--- | :--- | :--- | :--- | :--- |
| **Free Response** ($\dot{x}=A(t)x$) | `PhasorArray` | $\dot{x}(t) = A(t)x(t)$ | `hmq_sim` (Custom) | `isReal=true` (Internal) |
| **Forced Response** ($`\dot{x}=A(t)x+U(t)`$) | `PhasorArray` | $\dot{x}(t) = A(t)x(t) + U(t)$ | `hmq_sim` (Custom) | `isReal=true` (Internal) |
| **System I/O** ($\dot{x}=A(t)x+B(t)u$) | `PhasorSS` (LTV) | $\dot{x}(t) = A(t)x(t) + B(t)u(t)$ | MATLAB Native (`lsim`) | `sys.isReal` (SinCos Form) |
| **Parameter Varying** ($\dot{x}=A(p)x+B(p)u$) | `PhasorSS` (LPV) | $\dot{x}(t) = A(p(t))x(t) + B(p(t))u(t)$ | MATLAB Native (`lsim`) | `sys.isReal` (SinCos Form) |

---

## 1. Matrix-Level Simulation (`PhasorArray`)

Use `PhasorArray` simulation methods when you are working with raw periodic matrices and need to solve differential equations directly. This is often used for stability analysis or open-loop dynamics.

### The Equation
The `PhasorArray` methods (`lsim`, `initial`, `sim`) solve the **Non-Homogeneous** equation with **Additive Forcing**:

$$ \dot{x}(t) = A(t)x(t) + U(t) $$

> [!WARNING]
> Here, $U(t)$ is a vector of dimensions $[N_x \times 1]$ that is **added directly** to the derivative. It is **NOT** multiplied by a $B$ matrix. Ideally, $U(t)$ should have the same period $T$ as $A(t)$.

### Methods

#### `initial(A, x0, T, tfinal)`
Calculates the free response (homogeneous part) where $U(t) = 0$.
*   **Use case**: Stability analysis, natural response.
*   **Example**:
    ```matlab
    A = PhasorArray.random(3,3,5); % 3 states, 5 harmonics
    x0 = [1; 0; 0];
    [y, t] = initial(A, x0, 2*pi, 10*pi);
    plot(t, y);
    ```

#### `lsim(A, tfinal, x0, T, U)`
Calculates the forced response with an additive term $U(t)$.
*   **Use case**: Disturbance rejection, specific forcing functions.
*   **Arguments**:
    *   `U`: Can be a `PhasorArray` (periodic forcing) or a function handle.
*   **Example**:
    ```matlab
    U = PhasorArray.random(3,1,5); % Additive forcing vector [Nx x 1]
    [y, t] = lsim(A, 10*pi, x0, 2*pi, U);
    ```

### Backend & Optimization (`hmq_sim`)
These methods rely on a custom solver engine, **`hmq_sim`**, tailored for periodic systems.

*   **Solver**: Defaults to `ode15s` (adaptive). It is particularly efficient for stiff systems because `PhasorArray` provides the **Analytical Jacobian** $J(t) = A(t)$ to the solver.
*   **Fixed Step Solvers**: You can specify fixed-step solvers like `'RK4'`, `'forward-euler'` via the `'solver'` option.
#### Real-Value Optimization

If your matrices are real-valued, ensure the **`isreal`** property is set to `true`. This triggers a high-performance **real-valued kernel** internally.
- **Mechanism**: The solver switches from complex exponential evaluation to a **Sine/Cosine evaluation** kernel (`SinCosForm`).
- **Performance**: Avoiding complex arithmetic can speed up the simulation by **5x to 10x** for large systems, since it halves the number of floating-point operations per step.
- **Example**:
    ```matlab
    A = PhasorArray(..., 'isreal', true); % Critical for performance!
    ```

---

## 2. System-Level Simulation (`PhasorSS`)

Use `PhasorSS` simulation methods when you are working with Input/Output systems defined by $(A, B, C, D)$. This is the standard approach for control design and analysis.

### The Equation
The `PhasorSS` methods solve the standard state-space equation:

$$ \begin{cases} \dot{x}(t) = A(t)x(t) + B(t)u(t) \\\\ y(t) = C(t)x(t) + D(t)u(t) \end{cases} $$

### System Types: LTP vs. LPP (LTV vs. LPV)

The toolbox handles two main categories of systems within `PhasorSS`. The distinction lies in what drives the periodicity.

1.  **LTP (Linear Time-Periodic) / LTV**: The system matrices depend explicitly on time $t$ with a fixed period $T$.
    *   **Equation**: $A(t) = \sum A_k e^{j k \frac{2\pi}{T} t}$.
    *   **Backend**: Converted to MATLAB's `ltvss` object.
    *   **Setup**: Defined by setting the `T` property during construction or via the `setLTV` method.
    *   **Simulation**: `lsim` uses the internal $T$ to evaluate matrices at simulation time $t$.

    ```matlab
    % Option 1: Set T in constructor
    sys = PhasorSS(A, B, C, D, T); 
    
    % Option 2: Use setLTV method
    % sys = sys.setLTV(T);

    lsim(sys, t, u); % Note: Time first
    ```

2.  **LPP (Linear Parameter-Periodic) / LPV**: The system matrices depend periodically on a scheduling parameter $p$.
    *   **Equation**: $A(p) = \sum A_k e^{j k p}$.
    *   **Concept**: Instead of time, the periodicity is driven by a parameter number $p$ (e.g., rotor position $\theta$).
    *   **Backend**: Converted to MATLAB's `lpvss` object.
    *   **Setup**: You must define the parameter function using the `setLPV` method (since `p` is a protected property):
        *   **Function Handle**: `sys = sys.setLPV(@(t,x,u) p_val)`. Defines an arbitrary parameter trajectory.
        *   **State Index**: `sys = sys.setLPV(k)` (integer). Shorthand for `p = @(t,x,u) x(k)`, meaning the parameter is the $k$-th state variable (e.g., phase angle).
    *   **Simulation**: Call `lsim(sys, t, u, x0)`. It automatically evaluates the parameter using the internal definition.

### Simulation Examples

#### LTP Simulation (Fixed Period)

![LTP System Simulation](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/simulation_ltp.svg?raw=true)

#### LPV Simulation (Varying Parameter)

![LPV System Simulation](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/simulation_lpv.svg?raw=true)

    ```matlab
    % A(theta) where theta is the parameter
    sys = PhasorSS(A, B, C, D); 
    
    % Example 1: Parameter is the 1st state (e.g. rotor angle)
    sys = sys.setLPV(1); 

    % Example 2: Parameter is an external function of time
    % sys = sys.setLPV(@(t,x,u) 100 * pi * t);

    % Run simulation (Note: Argument order is t, u)
    lsim(sys, t, u, x0); 
    ```

### Methods

These methods mirror the standard MATLAB Control System Toolbox syntax, **with one important exception for `lsim`**:
*   **`step(sys)`**: Step response.
*   **`impulse(sys)`**: Impulse response.
*   **`lsim(sys, t, u)`**: Response to arbitrary input signal $u(t)$.
*   **`initial(sys, x0)`**: Initial condition response.

> [!WARNING]
> **Argument Order**: The `PhasorSS.lsim` method expects arguments in the order `(t, u)` (Time first, then Input).
> This is **inverted** compared to the standard MATLAB `lsim(sys, u, t)`. 
>
> `lsim` here takes an input signal $u(t)$ of size $[N_u \times 1]$, which is then mapped to the state derivative via $B(t)$.

### Backend & Optimization
`PhasorSS` **does not** use `hmq_sim`. Instead, it converts the phasor model into a native MATLAB Time-Varying system (`ltvss` or `lpvss`) and uses MATLAB's built-in solvers.

#### The `SinCos` Optimization
When `sys.isReal` is true, `PhasorSS` uses a special conversion strategy:
1.  It pre-calculates the **Sine/Cosine coefficients** of your matrices (`A.SinCosForm()`).
2.  It generates a callback function for MATLAB that uses `sin(kw p)` and `cos(kw p)` (where $p$ is time or parameter).
3.  This cuts the computational overhead for the MATLAB solver significantly (no complex arithmetic).
