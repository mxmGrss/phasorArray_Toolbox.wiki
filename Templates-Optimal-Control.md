# Template: Optimal Control

Copy-pasteable templates for optimal periodic state-feedback design using the **PhasorArray** toolbox and YALMIP.

**Contents**
1. [Periodic LQR — Schur-Complement LMI](#1-periodic-lqr--schur-complement-lmi)
2. [Periodic LQR — Iterative Riccati](#2-periodic-lqr--iterative-riccati-richarmonicklein)
3. [H₂ Optimal Control — LMI](#3-h₂-optimal-control--lmi)
4. [Periodic Riccati LMI](#4-periodic-riccati-lmi-bounded-real-lemma-style)

> [!NOTE]
> Every template assumes YALMIP and an SDP solver (e.g. MOSEK) are installed. See [Interfacing with YALMIP](Interfacing-with-YALMIP) for setup details.

---

## 1. Periodic LQR — Schur-Complement LMI

Stabilising state-feedback $u = K(\theta)x$ minimising a periodic LQ cost
$$J = \int_0^\infty \bigl(x^\top Q(t) x + u^\top R(t) u\bigr)\mathrm{d}t$$
with the change of variable $Y = KQ$ avoiding the bilinear term.

### Mathematical formulation

$$\min_{\substack{\mathcal{S}=\mathcal{S}^H>0\\\\\mathcal{Y}}}\; -\mathrm{tr}(\mathcal{S}_0)$$
$$\text{s.t.}\quad\begin{bmatrix}
\mathcal{A}\mathcal{S} + \mathcal{BY} + (\mathcal{A}\mathcal{S}+\mathcal{BY})^H - \dot{\mathcal{S}} & \mathcal{S} & \mathcal{Y}^H \\\\
\mathcal{S} & -\mathcal{Q}^{-1} & 0 \\\\
\mathcal{Y} & 0 & -\mathcal{R}^{-1}
\end{bmatrix}\!\!\leq 0$$

where the lifted time-derivative satisfies $\mathcal{T}(\dot S) = \dot{\mathcal{S}} + \mathcal{N}\mathcal{S} - \mathcal{S}\mathcal{N}$ with $N = I_n \otimes \mathrm{diag}(j k\omega)$; for periodic $S$, $\dot{\mathcal{S}}=0$ so $\mathcal{T}(\dot S)=\mathcal{N}\mathcal{S}-\mathcal{S}\mathcal{N}$.

### Template

```matlab
 HERE. Edit the wiki or regenerate.

%% ── Periodic LQR via Schur-Complement LMI ──────────────────────────────
% dx/dt = A(t)x + B(t)u    with A(t), B(t) periodic of period T

%% 0. Problem data (replace with your system)
nx = 3;  nu = 2;  ha = 3;
T = 0.1;

rng(42);
A = PhasorArray(-2*eye(nx)) + PhasorArray.random(nx, nx, ha)*0.5; % strictly stable open-loop for illustration
B = (PhasorArray.random(nx, nu, ha));

% LQ weights (periodic or constant)
Ql = PhasorArray(diag(10*ones(nx,1)));   % state weight
Rl = PhasorArray(diag( 1*ones(nu,1)));   % control weight

%% 1. Decision variables
hP  = 10;           % harmonic order of the Lyapunov variable
h   = 10;           % LMI truncation order

Q_var = PhasorArray.ndsdpvar(nx, nx, hP, 'PhasorType', 'symmetric', 'real', true);
Y     = PhasorArray.ndsdpvar(nu, nx, hP, 'PhasorType', 'full', 'real', true);

QT = Q_var.T_tb(h);
N  = N_tb(A, h, T);

%% 2. Schur-complement LMI
LMI_top = (A*Q_var + B*Y) + (A*Q_var + B*Y).';
LMI_top_tb = LMI_top.T_tb(h) - (N*QT - QT*N);   % -dQ/dt lifting
LMI_top_tb = 0.5 * (LMI_top_tb + LMI_top_tb'); % Enforce exact numerical symmetry

F = [QT >= 1e-4 * eye(size(QT))];     % Q > 0
F = [F, [...
    LMI_top_tb,                       Q_var.T_tb(h),         Y.T_tb(h)';
    Q_var.T_tb(h),                    -T_tb(Ql^-1, h),        zeros((2*h+1)*nx, (2*h+1)*nu);
    Y.T_tb(h),                         zeros((2*h+1)*nu, (2*h+1)*nx), -T_tb(Rl^-1, h)] <= 0];

%% 3. Solve
obj = -trace(Q_var).phas(0);
sol = optimize(F, obj, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 4. Extract controller K(t) = Y(t) / Q(t)
if sol.problem == 0
    K = sdpval(Y) / sdpval(Q_var);
    K = K.reduce('reduceMethod', 'relative', 'reduceThreshold', 1e-4);

    % Verify closed-loop stability
    figure; stem(K); sgtitle('Controller gain K(\theta)');
    figure; plot(HmqNEig(A + B*K, h, T), 'o'); title('Closed-loop eigenvalues');
    figure; lsim(A + B*K, 2, [], T);           title('Closed-loop response');
else
    warning('LMI infeasible: %s', sol.info);
end
```

---

## 2. Periodic LQR — Iterative Riccati (`RicHarmonicKlein`)

Solves the **Periodic Riccati Differential Equation**:
$$\dot S + A^\top S + SA - SBR^{-1}B^\top S + Q = 0$$
by fixed-point iteration on the periodic Lyapunov equation, converging to the stabilising solution.

### Template

```matlab
 HERE. Edit the wiki or regenerate.

%% ── Periodic LQR via Iterative Riccati ──────────────────────────────────
% dx/dt = A(t)x + B(t)u    with period T

%% 0. Problem data (replace with your system)
nx = 3;  nu = 2;  ha = 3;
T = 0.1;

rng(42);
A = PhasorArray(-5*eye(nx)) + PhasorArray.random(nx, nx, ha)*0.5; % strictly stable open-loop for illustration
B = PhasorArray.random(nx, nu, ha);

Q = PhasorArray(10*eye(nx));     % state weight
R = PhasorArray(eye(nu));        % control weight
K0 = PhasorArray(zeros(nu,nx));  % initial stabilising gain (zero if A is open-loop stable)

%% 1. Solve — automatic harmonic truncation growth
[K, S, htrunc, H] = RicHarmonicKlein(A, B, Q, R, K0, T, ...
    'max_iter', 100, 'residualThreshold', 1e-5, 'autoUpdateh', true);

%% 2. Inspect result
fprintf('Final truncation order: h = %d\n', htrunc);
fprintf('Gain K has %d harmonics\n', (size(K,3)-1)/2);

figure; stem(K); sgtitle('Controller gain K(\theta)');
figure; plot(HmqNEig(A - B*K, htrunc, T), 'o'); title('Closed-loop eigenvalues');
figure; lsim(A - B*K, 2, [], T); title('Closed-loop response');
```

> [!TIP]
> `RicHarmonicKlein` calls `lyap` at each iteration. Set `'autoUpdateh', true` to let the algorithm increase the Lyapunov truncation order automatically until the residual meets the threshold.

---

## 3. H₂ Optimal Control — LMI

Minimises the $H_2$ norm of the periodic closed-loop from disturbance $w$ to performance output $z = Cx + Du$.

### Mathematical formulation

$$\min_{\mathcal{Q}>0,\;\mathcal{Y},\;\mathcal{Z}}\;\mathrm{tr}(\mathcal{Z}_0)$$
$$\text{s.t.}\quad
\mathcal{A}\mathcal{Q} + \mathcal{Q}\mathcal{A}^H + \mathcal{B}_u\mathcal{Y} + \mathcal{Y}^H\mathcal{B}_u^H - \dot{\mathcal{Q}} + \mathcal{B}_w\mathcal{B}_w^H \leq 0$$
$$\begin{bmatrix}
\mathcal{Z} & \mathcal{C}_z\mathcal{Q} + \mathcal{D}_z\mathcal{Y} \\\\
(\mathcal{C}_z\mathcal{Q} + \mathcal{D}_z\mathcal{Y})^H & \mathcal{Q}
\end{bmatrix} \geq 0$$

where $\mathcal{Q} = \mathcal{P}^{-1}$ and $\mathcal{Y} = \mathcal{K}\mathcal{Q}$. For periodic $Q$, the lifted time-derivative is $\mathcal{T}(\dot Q) = \mathcal{N}\mathcal{Q} - \mathcal{Q}\mathcal{N}$.

### Template

```matlab
 HERE. Edit the wiki or regenerate.

%% ── H2 Synthesis (state-feedback form) ──────────────────────────────────
% dx/dt = A(t)x + B_w(t)w + B_u(t)u
% z     = C_z(t)x + D_z(t)u            (performance output)

%% 0. Problem data
nx = 3;  nw = 2; nu = 2;  nz = 3;  ha = 3;
T = 0.1;

rng(42);
A  = PhasorArray(-5*eye(nx)) + PhasorArray.random(nx, nx, ha)*0.1; % strictly stable open-loop for illustration
Bw = PhasorArray.random(nx, nw, ha);
Bu = PhasorArray.random(nx, nu, ha);
Cz = PhasorArray.random(nz, nx, ha);
Dz = PhasorArray.random(nz, nu, ha);

hP = 6;  h = 6;

%% 1. Decision variables
Q = PhasorArray.ndsdpvar(nx, nx, hP, 'PhasorType', 'symmetric', 'real', true);
Y = PhasorArray.ndsdpvar(nu, nx, hP, 'PhasorType', 'full', 'real', true);
Z = PhasorArray.ndsdpvar(nz, nz, hP, 'PhasorType', 'symmetric', 'real', true);

QT = Q.T_tb(h);
YT = Y.T_tb(h);
ZT = Z.T_tb(h);
N  = N_tb(nx, h, T);

%% 2. Build H₂ LMI
% LMI 1: A Q + Q A' + Bu Y + Y' Bu' - dQ/dt + Bw Bw' < 0
LMI1 = A*Q + Q*A' + Bu*Y + Y'*Bu' + Bw*Bw';
LMI1_tb = LMI1.T_tb(h) - (N*QT - QT*N);
LMI1_tb = 0.5 * (LMI1_tb + LMI1_tb'); % Enforce exact numerical symmetry

% LMI 2: [Z, Cz Q + Dz Y; *, Q] > 0
LMI2_12 = Cz*Q + Dz*Y;
LMI2_12_tb = LMI2_12.T_tb(h);

F = [ QT >= 0 ];
F = [ F, LMI1_tb <= -1e-6 * eye(size(LMI1_tb)) ]; 
F = [ F, [ ZT, LMI2_12_tb ; LMI2_12_tb', QT ] >= 0 ];

%% 4. Solve
% Minimize Trace(Z_0)
obj = trace(Z{:,:,0});
sol = optimize(F, obj, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 5. Extract state-feedback K = Y Q⁻¹
if sol.problem == 0
    Q_val = PhasorArray(value(Q.value));
    Y_val = PhasorArray(value(Y.value));
    K = Y_val / Q_val;
    K = K.reduce('reduceMethod', 'relative', 'reduceThreshold', 1e-4);

    fprintf('Optimal H2 norm squared: %.6f\n', value(obj));
    figure; stem(K); sgtitle('Controller gain K(\theta)');
    figure; plot(HmqNEig(A + Bu*K, h, T), '*'); title('Closed-loop eig');
    figure; lsim(A + Bu*K, 2, [], T);           title('Closed-loop response');
else
    warning('LMI infeasible: %s', sol.info);
end
```

---

## 4. Periodic Riccati LMI (Bounded-Real-Lemma style)

Solves the **periodic algebraic Riccati inequality** in LMI form:
$$\mathcal{A}^H \mathcal{P} + \mathcal{P}\mathcal{A} + \dot{\mathcal{P}} + \mathcal{Q} - (\mathcal{P}\mathcal{B} + \mathcal{N}_c^H)\mathcal{R}^{-1}(\mathcal{B}^H \mathcal{P} + \mathcal{N}_c) \geq 0$$

via its equivalent Schur complement. Here $\mathcal{N}_c$ is a cross-coupling term (often zero).

### Template

```matlab
 HERE. Edit the wiki or regenerate.

%% ── Riccati LMI (Schur Complement) ─────────────────────────────────────
nx = 2;  nu = 2;  ha = 3;
hP = 10;  h = 10;
T = 3;

rng(42);
A = PhasorArray(-2*eye(nx)) + PhasorArray.random(nx, nx, ha)*0.5; % strictly stable open-loop for illustration
B = PhasorArray.random(nx, nu, ha);

% Riccati weights
Q_ric = PhasorArray(eye(nx));
R_ric = PhasorArray(eye(nu));
N_ric = PhasorArray(zeros(nu, nx));     % cross-term (often zero)

%% 1. Decision variable
P  = PhasorArray.ndsdpvar(nx, nx, hP, 'PhasorType', 'symmetric', 'real', true);
PT = P.T_tb(h);
N  = N_tb(nx, h, T);

%% 2. Schur form of the Riccati inequality (products before lifting)
AP    = T_tb((A' * P + P * A),h);    % T_tb(A^H P + P A)
Pdot  = N * PT - PT * N;              % lifted d/dt P(t)
PB_Nc = T_tb((P * B),h) + N_ric.T_tb(h)';   % T_tb(PB) + N_c^H

F11 = AP + Pdot + Q_ric.T_tb(h);
F12 = PB_Nc;
F22 = R_ric.T_tb(h);

F = [PT >= 0, ...
     [F11, F12; F12', F22] >= 0];

%% 4. Solve
sol = optimize(F, -trace(PT), sdpsettings('solver', 'mosek', 'verbose', 1));

%% 5. Extract gain
if sol.problem == 0
    PP = PhasorArray(value(P.value));
    K  = R_ric \ (B.' * PP + N_ric);

    figure; stem(K); sgtitle('Controller gain K(\theta)');
    figure; plot(HmqNEig(A - B*K, h, T), '*'); title('Closed-loop eig');
    figure; lsim(A - B*K, 2, [], T);           title('Closed-loop response');
end
```

---

## Quick comparison

| Template | Problem | Decision vars | Method |
|:---|:---|:---|:---|
| §1 Schur LQR | Periodic LQR | $\mathcal{S}, \mathcal{Y}$ (YALMIP) | Schur-complement LMI |
| §2 Iterative Riccati | Periodic LQR | $S, K$ (numeric) | Lyapunov fixed-point |
| §3 H₂ | H₂ state-feedback synthesis | $\mathcal{Q}, \mathcal{Y}, \mathcal{Z}$ (YALMIP) | $H_2$ Synthesis LMI |
| §4 Riccati LMI | General Riccati | $\mathcal{P}$ (YALMIP) | Schur Riccati LMI |

> [!TIP]
> Start with the **iterative Riccati** (§2) for a quick baseline; switch to the **Schur LQR LMI** (§1) or **H₂** (§3) when you need to add structural or polytopic constraints.

---

[Back to Templates](Templates)
