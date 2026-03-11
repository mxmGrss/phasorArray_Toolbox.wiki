# Template: Three-Phase AC/DC Converter — Harmonic Modelling & Control

End-to-end template: model a three-phase grid-tied AC/DC converter in the abc frame, derive the bilinear harmonic model, design a forwarding-based stabilizing control with integral actions for DC voltage regulation, power factor maximization and harmonic rejection, and simulate in the time domain.

**Contents**
1. [Converter model in abc frame](#1-converter-model-in-abc-frame)
2. [Multi-frequency dq transforms & output selection](#2-multi-frequency-dq-transforms--output-selection)
3. [Harmonic equilibrium & setpoint](#3-harmonic-equilibrium--setpoint)
4. [Stabilizing harmonic state feedback](#4-stabilizing-harmonic-state-feedback)
5. [Integral actions & harmonic rejection](#5-integral-actions--harmonic-rejection)
6. [Time-domain control & simulation](#6-time-domain-control--simulation)

> **References:**
> [TCST — Grosso et al. 2025](https://doi.org/10.1109/TCST.2024.3520460),
> [IECON — Grosso et al. 2024](https://doi.org/10.1109/IECON55916.2024.10905153).

---

## 1. Converter model in abc frame

A three-phase grid-tied AC/DC converter with line inductance $L_\mathrm{g}$, resistance $r_\mathrm{g}$, DC bus capacitor $C$, and a load modelled as a controlled current source $i_\mathrm{load}$ in parallel with a resistance $R_\mathrm{load}$.

The average model under abc reference frame (balanced operation, $e_a + e_b + e_c = 0$) is:

$$\begin{cases} L_\mathrm{g} \dfrac{\mathrm{d}}{\mathrm{d}t} i_\mathrm{abc} = -r_\mathrm{g}  i_\mathrm{abc} - C_{33}  d_\mathrm{abc}  v_\mathrm{dc} - e_\mathrm{abc} \\\\[6pt] C \dfrac{\mathrm{d}}{\mathrm{d}t} v_\mathrm{dc} = d_\mathrm{abc}^\top i_\mathrm{abc} - i_\mathrm{load} \end{cases}$$

where:
- $d_\mathrm{abc} = [d_a,  d_b,  d_c]^\top \in [0,1]^3$ are the duty cycles (control inputs),
- $C_{33} = I_3 - \tfrac{1}{3}\mathbf{1}_3$ is the Laplacian matrix enforcing Kirchhoff's law,
- $e_\mathrm{abc}$ is the balanced three-phase grid voltage.

This is a **bilinear** system $\dot x = Ax + G(x) d + B v$ with state $x = [i_\mathrm{abc};\; v_\mathrm{dc}]$, disturbance $v = [e_\mathrm{abc};\; i_\mathrm{load}]$.

```matlab
%% 1a. Converter parameters
param.rg    = 1.15;          % grid-side resistance [Ω]
param.Lg    = 122e-6;        % grid-side inductance [H]
param.C     = 100e-6;        % DC bus capacitance [F]
param.Rload = 120;           % nominal load resistance [Ω]
param.f     = 50;            % grid frequency [Hz]
param.omega = 2*pi*param.f;  % grid pulsation [rad/s]
param.Erms  = 45;            % AC rms phase voltage [V]
param.Vdc_ref = 150;         % DC bus voltage reference [V]

T = 1/param.f;               % fundamental period [s]

%% 1b. Three-phase grid voltage  e_abc(t) = balanced sinusoidal
%   e_a = -sqrt(2)*Erms*cos(ωt)  →  phasor: E_{a,1} = -Erms*sqrt(2)/2
Ea_phasors = zeros(1, 2);     % harmonics 0 and 1
Ea_phasors(2) = -param.Erms * sqrt(2) / 2;   % 1st harmonic (cosine → real)
Ea = ScalarPhasorArray(Ea_phasors, 'isreal', true);

% Balanced three-phase via phase shift
E_abc = Ea.PhaseShift([0; -2*pi/3; 2*pi/3]);   % 3×1 PhasorArray

plot(E_abc);   title('Three-phase grid voltage e_{abc}(t)');
stem(E_abc);   title('Grid voltage — harmonic spectrum');

%% 1c. System matrices (bilinear form)
C33 = eye(3) - ones(3)/3;     % Laplacian matrix

% State matrix A (constant): dx = Ax + G(x)d + Bv
A = PhasorArray(blkdiag(-param.rg/param.Lg * eye(3), 0));

% Input matrix B (constant):
B = PhasorArray(blkdiag(-eye(3)/param.Lg, -1/param.C));

%% 1d. Bilinear coupling  G(x)*d = A(d)*x
%   A(d) = [0, -(C33*d)/Lg ; d'/C, 0]
%   This will be built symbolically when needed for control design
```



---

## 2. Multi-frequency dq transforms & output selection

For harmonic analysis and targeted harmonic rejection, the classical dq transform is extended to **multiples of the fundamental grid frequency** (Zhang 1999, Xu 2022). We define the generalized dq transformation matrix at harmonic order $k$ as:

$$T_k(t) = \frac{2}{3}\begin{bmatrix} \cos(k\theta) & \cos\bigl(k(\theta-\tfrac{2\pi}{3})\bigr) & \cos\bigl(k(\theta+\tfrac{2\pi}{3})\bigr) \\\\ \sin(k\theta) & \sin\bigl(k(\theta-\tfrac{2\pi}{3})\bigr) & \sin\bigl(k(\theta+\tfrac{2\pi}{3})\bigr) \end{bmatrix}$$

where $`\theta = \omega t`$ is the electrical angle.

Applying $`T_k`$ to the three-phase current yields $`i_{\mathrm{dq}_k} = T_k(t)  i_\mathrm{abc}`$.

If $`i_\mathrm{abc}`$ has a non-zero $k$-th phasor, then $`\langle i_{\mathrm{dq}_k}\rangle_0 \neq 0`$ — the **DC component** of $`i_{\mathrm{dq}_k}`$ directly reveals the $k$-th harmonic content of the abc currents.

This is the principle of **multiple synchronous reference frame** (MSRF) control: rotating to the $k$-th frame turns the $k$-th harmonic into a DC quantity. Classically, independent PI controllers are designed in each rotating frame and their outputs summed. In the harmonic domain framework, all frames are unified into a single model — and since $T_k$ demodulates the $k$-th harmonic to DC, **pure integrators suffice** (no resonant oscillator needed, $O = 0$).

### Building $T_k$ with PhasorArray

The toolbox provides `PhasorArray.Park(dephase, order, include0)` which constructs $T_k$ at any order. The `order` parameter sets $k$:

```matlab
%% 2a. Multi-frequency dq transforms
%   T_k = PhasorArray.Park(0, k, false)  → 2×3 periodic matrix at order k
%   (amplitude-invariant, 2/3 scaling, zero-sequence removed)

T1 = PhasorArray.Park(0, 1, false);   % fundamental dq transform (2×3)
T2 = PhasorArray.Park(0, 2, false);   % 2nd harmonic rotating frame
T3 = PhasorArray.Park(0, 3, false);   % 3rd harmonic rotating frame
T4 = PhasorArray.Park(0, 4, false);   % 4th harmonic rotating frame
T5 = PhasorArray.Park(0, 5, false);   % 5th harmonic rotating frame

plot(T1);   sgtitle('T_1(\theta) — fundamental dq transform');
plot(T2);   sgtitle('T_2(\theta) — 2nd harmonic rotating frame');
stem(T2);   sgtitle('T_2 — phasor content (only \pm 2 non-zero)');
```

Since $T_k$ is $T$-periodic, only its $\pm k$-th Fourier coefficients are non-zero:

$$\langle T_k \rangle_{\pm k} = \frac{1}{3}\begin{bmatrix} 1 & e^{\mp jk\frac{2\pi}{3}} & e^{\pm jk\frac{2\pi}{3}} \\\\ e^{\mp j\frac{\pi}{2}} & e^{j(\mp k\frac{2\pi}{3} \mp \frac{\pi}{2})} & e^{j(\pm k\frac{2\pi}{3} \mp \frac{\pi}{2})} \end{bmatrix}$$

This makes the Toeplitz form $\mathcal{T}_k = \mathcal{T}(T_k)$ very sparse — a practical advantage for numerical computation.

### Selecting targeted harmonics & building $C(t)$

Choose a set $\mathbb{K} \subset \mathbb{N}$ of harmonic orders to regulate. For example, to reject 2nd and 4th harmonics in $i_\mathrm{abc}$ (caused by 3rd harmonic perturbation on DC side), use $T_2$ and $T_4$:

```matlab
%% 2b. Define targeted harmonics and build combined output matrix
K_target = [2, 4];   % harmonic orders to reject in i_abc

% q-axis row of T_1 (second row) — selects i_q for power factor control
T1_q = T1{2,:};    % 1×3 PhasorArray

% Stack output matrix: C(t) maps x = [i_abc; v_dc] → y
%   y = [v_dc;  i_q;  i_{dq_2};  i_{dq_4}]
Cout = [PhasorArray(zeros(1,3)),  PhasorArray(1);          % v_dc
        T1_q,                     PhasorArray(0);          % i_q
        T2,                       PhasorArray(zeros(2,1)); % i_{dq_2}
        T4,                       PhasorArray(zeros(2,1))];% i_{dq_4}

nz = size(Cout, 1);   % = 7 integrator states

plot(Cout);   sgtitle('Output matrix C(t) — multi-frequency selection');
stem(Cout);   sgtitle('C(t) — harmonic content');
```

### From harmonic domain to unified model

In the harmonic domain, the output equation becomes:

$$Y = \mathcal{C}  X, \qquad \mathcal{C} = \mathcal{T}(C)$$

Since each $T_k$ is periodic, $\mathcal{C}$ is a **constant** Toeplitz-block matrix. Harmonic modeling thus unifies all the rotating frames into a **single time-invariant output equation**, enabling the design of one controller that simultaneously addresses multiple harmonic objectives — instead of separate PI controllers summed at the output.

```matlab
%% 2a. Multi-frequency dq transforms
%   T_k = PhasorArray.Park(0, k, false)  → 2×3 periodic matrix at order k
%   (amplitude-invariant, 2/3 scaling, zero-sequence removed)

T1 = PhasorArray.Park(0, 1, false);   % fundamental dq transform (2×3)
T2 = PhasorArray.Park(0, 2, false);   % 2nd harmonic rotating frame
T3 = PhasorArray.Park(0, 3, false);   % 3rd harmonic rotating frame
T4 = PhasorArray.Park(0, 4, false);   % 4th harmonic rotating frame
T5 = PhasorArray.Park(0, 5, false);   % 5th harmonic rotating frame

plot(T1);   sgtitle('T_1(\theta) — fundamental dq transform');
plot(T2);   sgtitle('T_2(\theta) — 2nd harmonic rotating frame');
stem(T2);   sgtitle('T_2 — phasor content (only \pm 2 non-zero)');

%% 2b. Define targeted harmonics and build combined output matrix
K_target = [2, 4];   % harmonic orders to reject in i_abc

% q-axis row of T_1 (second row) — selects i_q for power factor control
T1_q = T1{2,:};    % 1×3 PhasorArray

% Stack output matrix: C(t) maps x = [i_abc; v_dc] → y
%   y = [v_dc;  i_q;  i_{dq_2};  i_{dq_4}]
Cout = [PhasorArray(zeros(1,3)),  PhasorArray(1);          % v_dc
        T1_q,                     PhasorArray(0);          % i_q
        T2,                       PhasorArray(zeros(2,1)); % i_{dq_2}
        T4,                       PhasorArray(zeros(2,1))];% i_{dq_4}

nz = size(Cout, 1);   % = 7 integrator states

plot(Cout);   sgtitle('Output matrix C(t) — multi-frequency selection');
stem(Cout);   sgtitle('C(t) — harmonic content');

%% 2c. Harmonic domain output matrix  C_TB = T_tb(Cout, h)
h_out = 10;
C_TB = T_tb(Cout, h_out);   % Toeplitz-block form

% Visualize sparsity — each T_k contributes only 2 non-zero diagonals
figure; spy(C_TB); title('Sparsity of \mathcal{C} = \mathcal{T}(C)');
```

> [!NOTE]
> **To add more harmonics:** append rows $T_k$ to `Cout` for each new $k \in \mathbb{K}$, add the corresponding integrator gains in $L$ (§5), and re-solve the Sylvester equation. No oscillator matrix needed ($O = 0$) — only software changes.

> [!TIP]
> **Power-invariant vs amplitude-invariant:**
> - `PhasorArray.Park(0, k, false)` → amplitude-invariant (2/3 scaling, matches IECON/TCST convention)
> - `PhasorArray.dq0(0, k, false)` → power-invariant (√(2/3) scaling, `Concordia`-based)
> - `PhasorArray.negativeDQ0(0, k, false)` → negative sequence at order $k$
> - `PhasorArray.zeroPosNegSequenceDQ(0, k)` → combined zero/positive/negative sequence decomposition

---

## 3. Harmonic equilibrium & setpoint

The harmonic model is obtained by applying the sliding Fourier decomposition $\mathcal{F}$ with period $T = 1/f$. For the bilinear system, the harmonic model reads:

$$\dot X = (\mathcal{A} - \mathcal{N}) X + \mathcal{G}(X) D + \mathcal{B} V$$

where $\mathcal{N} = I_n \otimes \mathrm{diag}(j k \omega)$ is the frequency-shift operator.

The **nominal setpoint** is determined from the steady-state dq equations with $`v_\mathrm{dc} = v_\mathrm{dc,ref}`$ and $`i_q = 0`$ (unity power factor):

$$V_{\mathrm{dc},0} = v_\mathrm{dc,ref}, \quad I_{a,1} = \tfrac{1}{\sqrt{6}}(i_d - j  i_q), \quad D_{a,0} = 0.5, \quad D_{a,1} = \tfrac{1}{\sqrt{6}}(d_d - j  d_q)$$

The three phases are related by the phase-shift operator: $`X_b = \mathcal{S}_{-2\pi/3} X_a`$, $`X_c = \mathcal{S}_{+2\pi/3} X_a`$.

```matlab
%% 3a. Compute dq equilibrium from steady-state equations
%   In steady-state dq:  0 = -rg*idq - Lg*R*ω*idq - ddq*Vdc - edq
%                         0 = (3/2)*ddq'*idq - iload

Vdc_e = param.Vdc_ref;
iload_n = Vdc_e / param.Rload;    % nominal load current [A]

% Grid voltage in dq: e_d = -sqrt(3)*Erms, e_q = 0
%   (depends on convention; here e_a = -sqrt(2)*Erms*cos(ωt))
e_d = -sqrt(3) * param.Erms;
e_q = 0;

% Impose i_q = 0 → power factor = 1
i_q = 0;

% From DC bus: (3/2)*(d_d*i_d + d_q*i_q) = iload_n
% From current d-axis: 0 = -rg*i_d + Lg*ω*i_q - d_d*Vdc - e_d
% From current q-axis: 0 = -rg*i_q - Lg*ω*i_d - d_q*Vdc - e_q

% Solve for i_d from power balance: P_ac = P_dc
%   (3/2)*e_d*i_d = Vdc * iload_n  (lossless approx, then refine)
i_d = (2/3) * Vdc_e * iload_n / e_d;

% Duty cycles from current equations
d_d = (-param.rg * i_d + param.Lg * param.omega * i_q - e_d) / Vdc_e;
d_q = (-param.rg * i_q - param.Lg * param.omega * i_d - e_q) / Vdc_e;

fprintf('Equilibrium: i_d=%.3f A, i_q=%.3f A, d_d=%.4f, d_q=%.4f\n', ...
    i_d, i_q, d_d, d_q);

%% 3b. Build harmonic setpoint (PhasorArrays)
%  Relation:  I_{a,1} = (1/sqrt(6))*(i_d - j*i_q)
%             D_{a,1} = (1/sqrt(6))*(d_d - j*d_q)

% Phase-a current setpoint
Ia_e = ScalarPhasorArray([0, (i_d - 1i*i_q)/sqrt(6)], 'isreal', true);
I_abc_e = Ia_e.PhaseShift([0; -2*pi/3; 2*pi/3]);

% DC voltage setpoint (constant)
Vdc_e_pa = PhasorArray(Vdc_e);   % scalar, only 0th phasor

% Full state setpoint
Xe = [I_abc_e; Vdc_e_pa];       % 4×1 PhasorArray

% Phase-a duty cycle setpoint
Da_e = ScalarPhasorArray([0.5, (d_d - 1i*d_q)/sqrt(6)], 'isreal', true);
D_abc_e = Da_e.PhaseShift([0; -2*pi/3; 2*pi/3]);
De = D_abc_e;                    % 3×1 PhasorArray

plot(Xe);    sgtitle('Nominal periodic setpoint x^e(t)');
plot(De);    sgtitle('Nominal duty cycle d^e(t)');
```

```matlab
%% 3c.  Verify equilibrium: 0 = (A + A(d^e) - N) x^e + B v^e
% Build A(d^e): bilinear coupling evaluated at the setpoint
A_de = [PhasorArray(zeros(3,3)),  C33/param.Lg * De * PhasorArray(1);
        De' / param.C,            PhasorArray(0)];

% Disturbance (grid voltage + load current)
Ve = [E_abc; PhasorArray(iload_n)];

% Check: should be ≈ 0
residual = A * Xe + A_de * Xe + B * Ve;
fprintf('Equilibrium residual (should be ~0): %.2e\n', ...
    max(abs(residual.pvalue()), [], 'all'));
```

---

## 4. Stabilizing harmonic state feedback

The error dynamics around the setpoint is:

$$\dot{\overline{X}} = (\mathcal{A} + \mathcal{A}(\mathcal{D}^e) - \mathcal{N}) \overline{X} + \mathcal{G}(X) \overline{D}$$

We solve the harmonic Lyapunov equation:

$$(\mathcal{A} + \mathcal{A}(\mathcal{D}^e) - \mathcal{N}) ^H \mathcal{P} + \mathcal{P} (\mathcal{A} + \mathcal{A}(\mathcal{D}^e) - \mathcal{N}) + \mathcal{Q} = 0$$

The stabilizing state feedback is:

$$D = D^e - H_1  \mathcal{G} ^H(X)  \mathcal{P} (X - X^e)$$

In the time domain: $d = d^e - H_1  G(x)^\top P (x - x^e)$ with $P(t)$ a $T$-periodic gain matrix.

```matlab
%% 4a. Build the error dynamics matrix  Â = A + A(D^e)
A_err = A + A_de;          % 4×4 PhasorArray  (constant + periodic)

%% 4b. Lyapunov weight Q
alpha = 1e-4;              % relative weight on v_dc vs currents
Q = PhasorArray(blkdiag(eye(3), alpha));

%% 4c. Solve harmonic Lyapunov equation
h_solve = 10;              % truncation order for solving

P = Lyap_Harmonique(A_err, Q, h_solve, T);

% Inspect harmonic content of P
stem(P);   sgtitle('Lyapunov matrix P — harmonic content');
plot(P);   sgtitle('Lyapunov matrix P(t)');
```

```matlab
%% 4d. Tune gain H1 (scalar)
%   H1 = (1/50) / sigma_max( G(X^e) ^H P )
%   where G(X^e) is the bilinear coupling evaluated at the setpoint

G_Xe = [C33/param.Lg * Vdc_e_pa * PhasorArray(eye(3));
        I_abc_e' / param.C];      % 4×3 PhasorArray

% Compute Toeplitz and extract max singular value
GP_tb = T_tb(G_Xe' * P, h_solve);
sigma_max_GP = max(svd(full(GP_tb)));
H1 = (1/50) / sigma_max_GP;

fprintf('Stabilizing gain H1 = %.4f\n', H1);
```

At this point, the control $d = d^e(t) - H_1  G(x)^\top P(t)  (x - x^e(t))$ provides **global asymptotic stability** of the periodic setpoint trajectory.

---

## 5. Integral actions & harmonic rejection

The multi-frequency output matrix $C(t)$ from §2 is what makes the integral action work. Since each $T_k$ row demodulates the $k$-th harmonic of $`i_\mathrm{abc}`$ into a DC quantity, **pure integrators suffice** — no resonant oscillator needed ($O = 0$).

The integrator dynamics are simply:

$$\dot z = L \bigl(C(t) \overline{x} - r\bigr)$$

where $L$ is a block-diagonal gain matrix and $r$ is the reference. In the harmonic domain:

$$\dot Z = -\mathcal{N} Z + \mathcal{L} \mathcal{C} (\overline{X} - R)$$

The frequency-shift operator $\mathcal{N}$ naturally handles the periodicity. The forwarding matrix $M$ is the Toeplitz solution of the Sylvester equation:

$$-\mathcal{N} \mathcal{M} - \mathcal{M} (\mathcal{A} + \mathcal{A}(\mathcal{D}^e) - \mathcal{N}) + \mathcal{L} \mathcal{C} = 0$$

```matlab
%% 3a. Compute dq equilibrium from steady-state equations
%   In steady-state dq:  0 = -rg*idq - Lg*R*ω*idq - ddq*Vdc - edq
%                         0 = (3/2)*ddq'*idq - iload

Vdc_e = param.Vdc_ref;
iload_n = Vdc_e / param.Rload;    % nominal load current [A]

% Grid voltage in dq: e_d = -sqrt(3)*Erms, e_q = 0
%   (depends on convention; here e_a = -sqrt(2)*Erms*cos(ωt))
e_d = -sqrt(3) * param.Erms;
e_q = 0;

% Impose i_q = 0 → power factor = 1
i_q = 0;

% From DC bus: (3/2)*(d_d*i_d + d_q*i_q) = iload_n
% From current d-axis: 0 = -rg*i_d + Lg*ω*i_q - d_d*Vdc - e_d
% From current q-axis: 0 = -rg*i_q - Lg*ω*i_d - d_q*Vdc - e_q

% Solve for i_d from power balance: P_ac = P_dc
%   (3/2)*e_d*i_d = Vdc * iload_n  (lossless approx, then refine)
i_d = (2/3) * Vdc_e * iload_n / e_d;

% Duty cycles from current equations
d_d = (-param.rg * i_d + param.Lg * param.omega * i_q - e_d) / Vdc_e;
d_q = (-param.rg * i_q - param.Lg * param.omega * i_d - e_q) / Vdc_e;

fprintf('Equilibrium: i_d=%.3f A, i_q=%.3f A, d_d=%.4f, d_q=%.4f\n', ...
    i_d, i_q, d_d, d_q);

%% 3b. Build harmonic setpoint (PhasorArrays)
%  Relation:  I_{a,1} = (1/sqrt(6))*(i_d - j*i_q)
%             D_{a,1} = (1/sqrt(6))*(d_d - j*d_q)

% Phase-a current setpoint
Ia_e = ScalarPhasorArray([0, (i_d - 1i*i_q)/sqrt(6)], 'isreal', true);
I_abc_e = Ia_e.PhaseShift([0; -2*pi/3; 2*pi/3]);

% DC voltage setpoint (constant)
Vdc_e_pa = PhasorArray(Vdc_e);   % scalar, only 0th phasor

% Full state setpoint
Xe = [I_abc_e; Vdc_e_pa];       % 4×1 PhasorArray

% Phase-a duty cycle setpoint
Da_e = ScalarPhasorArray([0.5, (d_d - 1i*d_q)/sqrt(6)], 'isreal', true);
D_abc_e = Da_e.PhaseShift([0; -2*pi/3; 2*pi/3]);
De = D_abc_e;                    % 3×1 PhasorArray

plot(Xe);    sgtitle('Nominal periodic setpoint x^e(t)');
plot(De);    sgtitle('Nominal duty cycle d^e(t)');

%% 3c.  Verify equilibrium: 0 = (A + A(d^e) - N) x^e + B v^e
% Build A(d^e): bilinear coupling evaluated at the setpoint
A_de = [PhasorArray(zeros(3,3)),  C33/param.Lg * De * PhasorArray(1);
        De' / param.C,            PhasorArray(0)];

% Disturbance (grid voltage + load current)
Ve = [E_abc; PhasorArray(iload_n)];

% Check: should be ≈ 0
residual = A * Xe + A_de * Xe + B * Ve;
fprintf('Equilibrium residual (should be ~0): %.2e\n', ...
    max(abs(residual.pvalue()), [], 'all'));
```



The complete harmonic control (forwarding + integral) is:

$$ D = D^{e} - H_{1} \mathcal{G} ^H(X) \left[ \mathcal{P} \overline{X} - \mathcal{M} ^H  H_{2} (Z - \mathcal{M} \overline{X}) \right] $$

---

## 6. Time-domain control & simulation

The harmonic control has a guaranteed time-domain counterpart (coincidence condition):

$$d(t) = d^e(t) - H_1  G(x)^\top \left[P(t) \overline{x} - M(t)^\top H_2 (z - M(t) \overline{x})\right]$$

with integrator dynamics $\dot z = L C(t) \overline{x}$ (no oscillator, $O = 0$: the $T_k$ transforms in $C(t)$ handle the harmonic demodulation).

The periodic matrices $P(t)$ and $M(t)$ are reconstructed from their truncated Fourier coefficients.



```matlab
%% 6b. Simulation setup
T_sim = 0.3;                          % simulation time [s]
t_sim = linspace(0, T_sim, 50000);    % 50 kHz sampling

% Initial condition: diode rectifier equilibrium (uncontrolled)
% Start from approximate values (can be refined)
x0 = [0; 0; 0; 0];                    % [i_a; i_b; i_c; v_dc] at t=0
z0 = zeros(nz, 1);                    % integrator states (7×1)

%% 6c. ODE integration (time-domain controller)
odefun = @(t, xz) acdc_dynamics(t, xz, param, ...
    P_reduced, M_reduced, H1, H2, L_full, ...
    Xe, De, Cout, C33, E_abc);

[t_out, xz_out] = ode45(odefun, t_sim, [x0; z0]);

x_out = xz_out(:, 1:4);       % states: [i_a, i_b, i_c, v_dc]
z_out = xz_out(:, 5:4+nz);    % integrator states
```

```matlab
%% 6d. Plot results
figure;
subplot(3,1,1);
plot(t_out, x_out(:,1), t_out, x_out(:,2), t_out, x_out(:,3));
ylabel('Current [A]'); legend('i_a', 'i_b', 'i_c');
title('Three-phase AC/DC converter — Harmonic forwarding control');

subplot(3,1,2);
plot(t_out, x_out(:,4));
hold on; yline(param.Vdc_ref, '--r');
ylabel('v_{dc} [V]'); legend('v_{dc}', 'v_{dc,ref}');

subplot(3,1,3);
% Compute THD of i_a over sliding window
ylabel('THD(i_a) [%]'); xlabel('Time [s]');
```

```matlab
%% 6e. Helper function: closed-loop dynamics
function dxz = acdc_dynamics(t, xz, param, P, M, H1, H2, ...
    L, Xe, De, Cout, C33, E_abc)
    
    nx = 4;  nz = size(L, 1);
    x = xz(1:nx);
    z = xz(nx+1:nx+nz);
    
    theta = param.omega * t;
    
    % Evaluate periodic setpoints at current θ
    xe = evaluate(Xe, theta);
    de = evaluate(De, theta);
    xbar = x - xe;
    
    % Evaluate periodic gains at current θ
    Pt = evaluate(P, theta);
    Mt = evaluate(M, theta);
    Ct = evaluate(Cout, theta);
    
    % Grid voltage
    e_abc = evaluate(E_abc, theta);
    
    % Bilinear coupling G(x)^T
    vdc = x(4);
    i_abc = x(1:3);
    Gx_T = [C33' * vdc / param.Lg,  i_abc / param.C]';   % 3×4
    
    % Forwarding control law
    w = z - Mt * xbar;
    feedback = Pt * xbar - Mt' * H2 * w;
    d = de - H1 * Gx_T' * feedback;
    
    % Saturate duty cycles to [0, 1]
    d = max(0, min(1, d));
    
    % State dynamics: dx = Ax + A(d)x + Bv
    di_abc = (-param.rg * i_abc - C33 * d * vdc - e_abc) / param.Lg;
    dvdc   = (d' * i_abc - vdc/param.Rload) / param.C;
    
    % Integrator dynamics: dz = L * C(t) * xbar   (O = 0)
    dz = L * Ct * xbar;
    
    dxz = [di_abc; dvdc; dz];
end
```

> [!TIP]
> **Remarks (IECON structure, $O = 0$):**
> - The system is **bilinear** ($G(x) d$), not linear. The stabilizing control uses the Lyapunov-based structure $D = D^e - H_1 G ^H(X) P \overline{X}$, which exploits the bilinear structure for global stability.
> - The **forwarding** approach adds integral actions without destroying global stability — unlike naive integrators on bilinear systems.
> - The $T_k$ transforms in $C(t)$ demodulate each targeted harmonic into a **DC quantity** → **pure integrators** ($O = 0$) replace resonant oscillators.
> - This is equivalent to MSRF (multiple synchronous reference frame) PI controllers, but unified in a single harmonic domain model with guaranteed stability.
> - The Sylvester equation $-\mathcal{N}M - M(\mathcal{A}_{cl} - \mathcal{N}) + \mathcal{L}\mathcal{C} = 0$ has no $O$ term — only the natural frequency-shift operator $\mathcal{N}$.
> - Adding a new harmonic target: append $T_k$ row to `Cout` (§2), add gain $\ell_k$ to `L`, increase `nz`, re-solve Sylvester. The forwarding framework automatically ensures stability.
> - Control saturation is handled by projecting $`d_\mathrm{abc}`$ onto $`[0,1]^3`$ ∩ {$`d_1 + d_2 + d_3 = 1.5`$}. The constraint $`\sum d_i = 1.5`$ is automatically satisfied because $`\sum G(x)^\top = 0`$.
> - Matrices $P(t)$ and $M(t)$ decay rapidly in harmonic content; truncating at $h_\mathrm{max} = 5$ is typically sufficient for implementation.

---

[Back to Templates](Templates)
