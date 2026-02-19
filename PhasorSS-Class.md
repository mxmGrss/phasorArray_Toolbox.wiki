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

---

## 1. Constructor

### `PhasorSS`
Creates a Periodic State-Space model.

**Signature**: `sys = PhasorSS(A, B, C, D, T, [options])`

*   **`A, B, C, D`**: `PhasorArray` objects or compatible numeric matrices.
    *   If `A` is `ss` or `tf` object, converts it to `PhasorSS`.
*   **`T`**: Period of the system (in seconds).
*   **`options`**: Name-value pairs:
    *   `"isReal", true`: Specifies if the system is real-valued in time domain.
    *   `"StateName"`, `"InputName"`, `"OutputName"`: Cell arrays of strings.

### Static Creation Methods
*   **`PhasorSS.empty()`**: Creates an empty `PhasorSS` object.
*   **`PhasorSS.fromSS(sys, [T])`**: Converts a MATLAB `ss` or `tf` object to `PhasorSS`.

---

## 2. Properties

*   **`A, B, C, D`**: System matrices (`PhasorArray`).
*   **`T`**: System period (active if LTV).
*   **`p`**: LPV parameter function `p(t,x,u)` (**Protected**, active if LPV).
*   **`isLPV`**: Boolean flag (**Protected**, `true` if LPV, `false` if LTV).
*   **`isReal`**: Boolean flag (`true` if system matrices are real-valued).
*   **`nx, nu, ny`**: Number of states, inputs, and outputs.
*   **`isStatic`**: `true` if the system has no states (pure gain).

> [!NOTE]
> Because properties like `p` and `isLPV` are **protected**, you must use the `setLPV` or `setLTV` methods to configure the system's periodicity.

---

## 3. LPV / LTV Configuration

Methods to define how the phase $\theta$ evolves.

*   **`setLTV(sys, [T])`**: Configures the system as **Linear Time-Varying**.
    *   The phase is $\theta = \frac{2\pi}{T} t$.
*   **`setLPV(sys, p)`**: Configures the system as **Linear Parameter-Varying**.
    *   The phase is $\theta = p(t, x, u)$.
    *   `p` can be a function handle `@(t,x,u)` returning a scalar, or an integer index (if the parameter is a state).
    *   **Note**: `checkp(sys)` is called to verify `p` is valid.

---

## 4. Simulation (Time-Domain)

simulate the system response in the time domain.

*   **`initial(sys, x0, [t])`**: Computes the free response from initial condition `x0`.
*   **`step(sys, t, [opt])`**: Computes the step response.
    *   For LPV systems, assumes equilibrium at $p=0$.
*   **`impulse(sys, t)`**: Computes the impulse response.
*   **`lsim(sys, t, u, [x0])`**: Simulates linear response to arbitrary input history `u` and time `t`.

> [!WARNING]
> **Argument Order**: The `lsim` method uses the order **`(sys, t, u, x0)`**. 
> Note that **`t` (Time) comes before `u` (Input)**, which is inverted compared to the standard MATLAB Control System Toolbox.

*   **`lsimplot(...)`**: Plotting wrapper for `lsim`.
*   **`stepu(sys, t, u_periodic)`**: Step response where the "step" input is actually a **periodic** signal `u` (a `PhasorArray`).

---

## 5. Harmonic Analysis (Frequency Domain)

Tools for analyzing the system in the frequency/harmonic domain.

    *   Visualizes magnitude and phase relations between input and output harmonics.
    *   Uses Lifted System representation (Toeplitz matrices).

```matlab
% Visualization of the Harmonic DC Gain matrix
h_dc = 5;
hmqDcGain(sys, h_dc, 2*pi); 
```

![Harmonic DC Gain (Effective Transfer)](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/harmonic_transfer_dcgain.svg?raw=true)
*   **`hmqDcGain(sys, h, T)`**: Computes the **DC Gain** of the harmonic transfer function.
*   **`toeplitzSS(sys, h, [T])`**: Converts the periodic system into a large **Time-Invariant LTI** system using Toeplitz matrices.
    *   Useful for analyzing stability and frequency response using standard LTI tools.

---

## 6. System Interconnection & Modification

Methods to combine and modify systems.

### Interconnection
*   **`mtimes(sys1, sys2)`** (`*`): Series connection.
    *   Handles `PhasorSS * PhasorSS`, `PhasorSS * numeric`, etc.
*   **`feedback(sys1, sys2, [options])`**: Feedback connection.
    *   Supports output feedback or state feedback.
*   **`lft(sys1, sys2, nu, ny)`**: Linear Fractional Transformation (Redheffer star product).
    *   Connects lower inputs/outputs of `sys1` to `sys2`.

### Modification
*   **`addInput`**, **`addOutput`**: Adds input/output channels to the system.
*   **`setA`, `setB`, `setC`, `setD`**: Updates system matrices (and automatically updates properties like `isReal`).
*   **`expandBase(sys, m)`**: Expands the harmonic base of the underlying `PhasorArray`s.
*   **`trunc(sys, h)`**: Truncates harmonics to order `h`.
*   **`neglect(sys, tol)`**: Neglects small coefficients.

---

## 7. Realness & Conversion

*   **`isreal(sys)`**: checks if the system is real-valued.
*   **`checkIfReal(sys, tol)`**: Checks and updates the `isReal` property based on tolerance.
*   **`tolReal(sys)`**: Finds the minimum tolerance for the system to be considered real.
*   **`realify(sys)`**: Forces the system matrices to be real-valued (discards imaginary artifacts).
*   **`toSS(sys)`**: Converts `PhasorSS` to a MATLAB `ss` object (LTV or LPV approximation).
    *   **`toLTVss`**: Converts to an LTV `ss` object (time-dependent matrices).
    *   **`toLPVss`**: Converts to an LPV `ss` object (parameter-dependent matrices).

---

## 8. Visualization

*   **`plot(sys)`**: Plots the time evolution of the $A, B, C, D$ matrices over one period.
*   **`stem(sys)`**: Plots the harmonic coefficients (spectrum) of the system matrices.
*   **`evalAngle(sys, angle)`**: Evaluates the system matrices at a specific phase angle $\theta$.

---

## 9. Examples

### Basic Creation and Visualization
```matlab
T = 0.1; % Period
nx = 3; nu = 2; ny = 3;

% Create a periodic State Matrix A (3x3) with poles around -15, -10, -5
A = PhasorArray.randomPhasorArrayWithPole(3, [-15 -10 -5], T, 'h', 10).reduce(10);

% Create random input/output matrices
B = PhasorArray.random(nx, nu, 5);
C = PhasorArray.random(ny, nx, 5);

% Create PhasorSS object
sys = PhasorSS(A, B, C, [], T, "InputName", {'U', 'W'}, 'OutputName', {"z_1", "z_2", "z_3"});

% Visualize the matrices
figure;
sys.plot();
```

### Time-Domain Simulation
```matlab
% Initial Condition Response
x0 = ones(3,1);
figure;
initial(sys, x0, 20*T);

% Step Response
figure;
[y, t] = step(sys, 20*T);
plot(t, sum(y, 3)); % Sum over outputs for visualization

% Step Response with Periodic Input
UW = PhasorArray.random(2, 1, 5); % 2 inputs, 1 harmonic column
figure;
[y, t] = stepu(sys, 20*T, UW); % Response to a periodic step 'UW'
plot(t, sum(y, 3));

% General Simulation (lsim) with arbitrary time input
t = 0 : T/100 : 20*T - T/100;
u_sig = [t*25 - 70; atan((t - 4*T)/0.3)*30]; % Arbitrary input signal
figure;
lsim(sys, t, u_sig, x0);
```


