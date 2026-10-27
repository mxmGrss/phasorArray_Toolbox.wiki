# Examples

Start with [Getting Started](Getting-Started) to build a periodic model and simulate its response. The examples below are in the toolbox's `Exemples/` folder.

## Signals and systems

| Task | MATLAB script |
|---|---|
| Construct Fourier signals, perform arithmetic and plot harmonics | [BasicToolbox.m](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/Exemples/BasicToolbox.m) |
| Define a periodic state-space model and simulate its response | [Periodic_State_space_example.m](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/Exemples/Periodic_State_space_example.m) |
| Explore stability regions of the Mathieu equation | [MathieuEquation_Tutorial.m](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/Exemples/MathieuEquation_Tutorial.m) |
| Compare Mathieu stability diagrams and trajectories | [MathieuEquation_Report.m](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/Exemples/MathieuEquation_Report.m) |

## Feedback design

[Periodic analysis and control examples](Paper-Examples) gives the models, code and expected results for:

- Periodic Lyapunov and Riccati equations.
- Floquet exponent assignment.
- LQR and H-infinity synthesis with Gram constraints.
- Rectifier operating-point computation and startup simulation.
- Variable-speed motor modeling.

For a first optimization problem, follow [YALMIP and Gram certificates](Interfacing-with-YALMIP). The [script guide](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/Exemples/Papers/README.md) lists the dependencies for each control example.

[Exemple_Toolbox_LMI.m](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/Exemples/Exemple_Toolbox_LMI.m) explores stability and state-feedback synthesis through finite Toeplitz sections, with phase-grid checks of the resulting inequalities.

## ECC harmonic-control example

[ECCpaperAsOfV2_0.m](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/Exemples/ECCpaperAsOfV2_0.m) combines Fourier modeling, harmonic operators, controller design and time-domain simulation on a two-state system. Run it from the toolbox root:

```matlab
run('Exemples/ECCpaperAsOfV2_0.m')
```

The [ECC example guide](https://github.com/mxmGrss/phasorArray_Toolbox/blob/dev/docs/ECC-reproduction.md) gives its parameters, numerical checks and correspondence with the published listings.
