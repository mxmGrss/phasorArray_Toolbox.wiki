# Welcome to the PhasorArray Toolbox Wiki!

The **PhasorArray Toolbox** is a MATLAB object-oriented library designed for the **Harmonic Modeling, Analysis, and Control of Periodic Systems**.

It simplifies the manipulation of time-periodic matrices by transforming them into **Toeplitz matrices** in the frequency domain (Harmonic State-Space). This allows you to apply powerful **Linear Time-Invariant (LTI)** techniques—like Eigenvalue analysis, $H_{\infty}$ control, and LMI optimization—to complex periodic systems such as:

*   **Power Converters** (DC/DC, AC/DC, Grid-Tied Inverters)
*   **Rotating Machinery** (PMSM, Induction Motors)

![Gibbs Effect Reconstruction](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/gibbs_effect_animation.gif?raw=true)


## Key Features

*   **`PhasorArray` Class**: An intuitive object that handles Fourier series arithmetic ($+, -, *, inv$) automatically.
*   **`PhasorSS` Class**: A State-Space encapsulation for periodic models $\dot{x} = A(t)x + B(t)u$.
*   **Stability Analysis**: Compute **Floquet exponents** with `HmqNEig`.
*   **Controller Synthesis**: Solve **Harmonic Riccati** and **Lyapunov** equations for optimal control.
*   **Robust Control**: Seamless integration with **YALMIP** for Toeplitz-Block LMI design.

## Where to Start?

1.  **[Installation](Installation)**: Get the toolbox set up in minutes.
2.  **[Getting Started](Getting-Started)**: A "Hello World" tutorial to create your first periodic model.
3.  **[Guides](Arithmetic-Operations)**: Detailed tutorials on [Arithmetic & Operations](Arithmetic-Operations), [Simulation](Simulation-Guide), and [Visualization](Diagnostics-Visualization).
4.  **[Theory](Theory)**: Understand the math behind harmonic transfers and truncation.
5.  **[API Reference](PhasorArray-Class)**: Dive into the classes and functions.

## Citing the Toolbox

If you use this software in your research, please cite it using the following metadata:

> **Grosso, M., Riedinger, P., & Daafouz, J. (2025).** *The PhasorArray Toolbox: A Matlab toolbox for harmonic modelling and control of Periodic systems.* Zenodo. [https://doi.org/10.5281/zenodo.17560958](https://doi.org/10.5281/zenodo.17560958)

---
*Maintained by the CRAN (Centre de Recherche en Automatique de Nancy).*
