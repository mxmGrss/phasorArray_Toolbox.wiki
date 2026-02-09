# Examples

The toolbox comes with several examples in the `Exemples/` folder to help you get started.

## 1. Basics & Arithmetic
**File:** `Exemples/BasicToolbox.m`

This script covers the fundamentals of the **PhasorArray** class:
*   Creating periodic signals and matrices.
*   Performing arithmetic operations ($+, -, *, inv$).
*   Visualizing harmonics with `stem()` and `plot()`.
*   Time-domain reconstruction.

## 2. Periodic State-Space Modeling
**File:** `Exemples/Periodic_State_space_example.m`

Demonstrates how to use the **PhasorSS** class:
*   Defining a periodic system $\dot{x} = A(t)x + B(t)u$.
*   Simulating step responses and arbitrary inputs (`lsim`).
*   Converting to LPV/LTV forms.
*   Analyzing stability via Floquet multipliers.

## 3. Robust Control with LMIs
**File:** `Exemples/Exemple_Toolbox_LMI.m`

A complete workflow for designing controllers using **Linear Matrix Inequalities (LMI)** with YALMIP:
*   Modeling a periodic system.
*   Formulating $H_\infty$ or $H_2$ synthesis problems.
*   Solving the LMI using the Toeplitz formalism.
*   Verifying the closed-loop performance.

## 4. Advanced Application (ECCE)
**File:** `Exemples/ECC_ex.m`

A real-world application Example from the *European Control Conference (ECC)* or *Energy Conversion Congress (ECCE)*:
*   Modeling a power converter (or similar system).
*   Harmonic control design.
*   Comparison with time-domain simulations.
