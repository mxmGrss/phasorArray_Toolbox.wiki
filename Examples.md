# Examples

For short control-design workflows with their models, commands and expected results, see [Worked Control Examples](Paper-Examples). References to Riedinger, Vernerey and Blin are provided for further reading.

The toolbox comes with several examples in the `Exemples/` folder to help you get started.

## 1. Basics & Arithmetic

**File:** `Exemples/BasicToolbox.m`

This script covers the fundamentals of the **PhasorArray** class:

- Creating periodic signals and matrices.
- Performing arithmetic operations ($+, -, *, inv$).
- Visualizing harmonics with `stem()` and `plot()`.
- Time-domain reconstruction.

## 2. Periodic State-Space Modeling

**File:** `Exemples/Periodic_State_space_example.m`

Demonstrates how to use the **PhasorSS** class:

- Defining a periodic system $\dot{x} = A(t)x + B(t)u$.
- Simulating step responses and arbitrary inputs (`lsim`).
- Converting to LPV/LTV forms.
- Analyzing stability via Floquet multipliers.

## 3. Robust Control with LMIs

**File:** `Exemples/Exemple_Toolbox_LMI.m`

A complete workflow for designing controllers using **Linear Matrix Inequalities (LMI)** with YALMIP:

- Modeling a periodic system.
- Formulating $H\infty$ or $H_2$ synthesis problems.
- Solving the LMI using the Toeplitz formalism.
- Verifying the closed-loop performance.

## 4. Parametric Oscillators (Mathieu Equation)

**File:** `Exemples/MathieuEquation_Tutorial.m` and `Exemples/MathieuEquation_Report.m`

A dedicated toolkit for investigating **Parametric Resonance**:

- Modeling the **Mathieu Equation** as a state-space LTP system.
- Constructing the **Strutt-Ince Diagram** using fast HSS eigenvalue scans.
- Comparing time-domain simulations of stable/unstable points.
- Spectral analysis of **Floquet Exponents**.

## 5. Harmonic Control Example

**Runnable adaptation:** `Exemples/ECCpaperAsOfV2_0.m`

`Exemples/ECC_ex.m` preserves the published listings verbatim. It requires Signal Processing Toolbox and retains the printed dimensional and numerical issues; use the adaptation for current execution. See `docs/ECC-reproduction.md`.

A two-state periodic benchmark for harmonic control:

- Modeling a periodic two-state system.
- Harmonic control design.
- Comparison with time-domain simulations.
