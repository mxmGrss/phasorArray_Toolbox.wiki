# Template: Optimal Control

Copy-pasteable templates for optimal periodic state-feedback design using the **PhasorArray** toolbox and YALMIP.

> [!NOTE]
> Every template assumes YALMIP and an SDP solver (e.g. MOSEK) are installed. See [Interfacing with YALMIP](Interfacing-with-YALMIP) for setup details.

---

## 1. Periodic LQR — Schur-Complement LMI

Stabilising state-feedback $u = K(\theta)x$ minimising a periodic LQ cost
$$J = \int_0^\infty \bigl(x^\top Q(t)\,x + u^\top R(t)\,u\bigr)\mathrm{d}t$$
with the change of variable $Y = KQ$ avoiding the bilinear term.

### Mathematical formulation

$$\min_{\substack{\mathcal{S}=\mathcal{S}^H>0\\\\\mathcal{Y}}}\; -\mathrm{tr}(\mathcal{S}_0)$$
$$\text{s.t.}\quad\begin{bmatrix}
\mathcal{A}\mathcal{S} + \mathcal{BY} + (\mathcal{A}\mathcal{S}+\mathcal{BY})^\top - \dot{\mathcal{S}} & \mathcal{S} & \mathcal{Y}^H \\\\
\mathcal{S} & -\mathcal{Q}^{-1} & 0 \\\\
\mathcal{Y} & 0 & -\mathcal{R}^{-1}
\end{bmatrix}\!\!\leq 0$$

where $\dot{ \mathcal{S}} = \mathcal{NS - SN}$ with $N = I_n \otimes \mathrm{diag}(j k\omega)$.

### Template

```matlab
%% ── Periodic LQR via Schur-Complement LMI ──────────────────────────────
% dx/dt = A(t)x + B(t)u    with A(t), B(t) periodic of period T

%% 0. Problem data (replace with your system)
nx = 3;  nu = 2;  ha = 3;
T = 0.1;

rng(42);
A = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
B = mreal(rand_phasor(nx, nu, ha, 'output', 'PhasorArray'));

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

F = [QT >= eye(size(QT))];          % Q > 0
F = [F, [...
    LMI_top.T_tb(h) - N*QT - QT*N',  Q_var.T_tb(h),         Y.T_tb(h)';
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
%% ── Periodic LQR via Iterative Riccati ──────────────────────────────────
% dx/dt = A(t)x + B(t)u    with period T

%% 0. Problem data (replace with your system)
nx = 3;  nu = 2;  ha = 3;
T = 0.1;

rng(42);
A = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
B = mreal(rand_phasor(nx, nu, ha, 'output', 'PhasorArray'));

Q = PhasorArray(10*eye(nx));     % state weight
R = PhasorArray(eye(nu));        % control weight
K0 = PhasorArray(zeros(nu,nx));  % initial stabilising gain (zero if A is open-loop stable)

%% 1. Solve — automatic harmonic truncation growth
[K, S, htrunc, H] = RicHarmonicKlein(A, B, Q, R, K0, T, ...
    'max_iter', 100, 'residualThreshold', 1e-8, 'autoUpdateh', true);

%% 2. Inspect result
fprintf('Final truncation order: h = %d\n', htrunc);
fprintf('Gain K has %d harmonics\n', (size(K,3)-1)/2);

figure; stem(K); sgtitle('Controller gain K(\theta)');
figure; plot(HmqNEig(A - B*K, htrunc, T), 'o'); title('Closed-loop eigenvalues');
```

> [!TIP]
> `RicHarmonicKlein` calls `lyap` at each iteration. Set `'autoUpdateh', true` to let the algorithm increase the Lyapunov truncation order automatically until the residual meets the threshold.

---

## 3. H₂ Optimal Control — LMI

Minimises the $H_2$ norm of the periodic closed-loop from disturbance $w$ to performance output $z = Cx + Du$.

### Mathematical formulation

$$\min_{\substack{\mathcal{P}>0,\;\gamma}}\;\gamma$$
$$\text{s.t.}\quad \mathcal{P} > 0,\quad
\begin{bmatrix}
-(\mathcal{A}^H \mathcal{P} + \mathcal{P}\mathcal{A} + \dot{\mathcal{P}} + \mathcal{C}^H \mathcal{C}) & \mathcal{P}\mathcal{B} \\\\
\mathcal{B}^H \mathcal{P} & \gamma I
\end{bmatrix}\!\geq 0$$

where $\dot{\mathcal{P}} = \mathcal{N}\mathcal{P} - \mathcal{P}\mathcal{N}$ with the Hankel correction terms.

### Template

```matlab
%% ── H2 Synthesis (state-feedback form) ──────────────────────────────────
% dx/dt = A(t)x + B(t)u + B_w(t)w
% z     = C(t)x + D(t)u            (performance output)

%% 0. Problem data
nx = 2;  nu = 2;  ny = 2;  ha = 3;
T = 3;

rng(42);
A = PhasorArray.random(nx, nx, ha);
B = PhasorArray.random(nx, nu, ha);
C = PhasorArray.random(ny, nx, ha);

hP = 10;  h = 10;

%% 1. Decision variables
P   = PhasorArray.ndsdpvar(nx, nx, hP);
gam = PhasorArray.ndsdpvar(1, 1, 0) * eye(nu);   % scalar γ·I

PT  = P.T_tb(h);
ATB = A.T_tb(h);
BTB = B.T_tb(h);
QT  = (C.' * C).T_tb(h);

%% 2. Hankel correction terms
[~, A0JHm, A0Hp, ~]   = A.TBHankel(h);
[~, AtJHm, AtHp, ~]    = TBHankel(A.', h);
[PHpJ, PJHm, PHp, PHm] = P.TBHankel(h);
[~, BJHm, BHp, ~]       = B.TBHankel(h);

%% 3. Build H2 LMI
F11 = -(ATB'*PT + PT*ATB + ...
        AtHp*PHm + PHp*A0JHm' + ...                     % Hankel correction P←A
        AtJHm*PHpJ + PJHm*(A0Hp+zeros(size(A0Hp)))' + ...  
        N_tb(A, h, T)*PT - PT*N_tb(A, h, T) + QT);      % derivative + C'C

F12 = PT*BTB + PHp*BJHm' + PJHm*BHp';                    % Hankel correction P←B

F = [PT >= 0, ...
     [F11,  F12; F12', -gam.T_tb(h)] <= 0];

%% 4. Solve
obj = trace(gam{:,:,0});
sol = optimize(F, obj, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 5. Extract state-feedback K = γ⁻¹ B'P
if sol.problem == 0
    PP = PhasorArray(value(P.value));
    K  = value(value(gam)) \ (B.' * PP);

    fprintf('Optimal H2 norm: %.6f\n', value(value(gam(1))));
    figure; plot(HmqNEig(A - B*K, h, T), '*'); title('Closed-loop eig');
    figure; lsim(A - B*K, 10, [], T);
else
    warning('LMI infeasible: %s', sol.info);
end
```

---

## 4. Periodic Riccati LMI (Bounded-Real-Lemma style)

Solves the **periodic algebraic Riccati inequality** in LMI form:
$$\mathcal{A}^H \mathcal{P} + \mathcal{P}\mathcal{A} + \dot{\mathcal{P}} + \mathcal{Q} - (\mathcal{P}\mathcal{B} + \mathcal{N}_c^H)\mathcal{R}^{-1}(\mathcal{B}^H \mathcal{P} + \mathcal{N}_c) \geq 0$$

via its equivalent Schur complement, with Hankel correction terms for accuracy. Here $\mathcal{N}_c$ is a cross-coupling term (often zero).

### Template

```matlab
%% ── Riccati LMI (Schur Complement) ─────────────────────────────────────
nx = 2;  nu = 2;  ha = 3;
hP = 10;  h = 10;
T = 3;

rng(42);
A = PhasorArray.random(nx, nx, ha, 'time_structure', 'real');
B = rand_phasor(nx, nu, ha, 'output', 'PhasorArray');

% Riccati weights
Q_ric = PhasorArray(eye(nx));
R_ric = PhasorArray(eye(nu));
N_ric = PhasorArray(zeros(nu, nx));     % cross-term (often zero)

%% 1. Decision variable
P  = PhasorArray.ndsdpvar(nx, nx, hP, 'PhasorType', 'symmetric', 'real', true);
PT = P.T_tb(h);

%% 2. Hankel decompositions
ATB = A.T_tb(h);   BTB = B.T_tb(h);
[~, AJHm, AHp, ~]       = A.TBHankel(h);
[~, AtJHm, AtHp, ~]      = TBHankel(A.', h);
[PHpJ, PJHm, PHp, PHm]  = P.TBHankel(h);
[~, BJHm, BHp, ~]        = B.TBHankel(h);

%% 3. Schur form of the Riccati inequality
F11 = ATB'*PT + PT*ATB + ...
      AtHp*PHm + PHp*AHp' + ...
      AtJHm*PHpJ + PJHm*AJHm' + ...
      N_tb(A,h,T)*PT - PT*N_tb(A,h,T) + Q_ric.T_tb(h);

F12 = PT*BTB + PHp*BJHm' + PJHm*BHp' + N_ric.T_tb(h)';
F22 = R_ric.T_tb(h);

F = [PT >= 0, ...
     [F11, F12; F12', F22] >= 0];

%% 4. Solve
sol = optimize(F, -trace(PT), sdpsettings('solver', 'mosek', 'verbose', 1));

%% 5. Extract gain
if sol.problem == 0
    PP = PhasorArray(value(P.value));
    K  = R_ric \ (B.' * PP + N_ric);

    figure; plot(K, T, 'title', 'K(t)');
    figure; plot(HmqNEig(A - B*K, h, T), '*'); title('Closed-loop eig');
end
```

---

## Quick comparison

| Template | Problem | Decision vars | Method |
|:---|:---|:---|:---|
| §1 Schur LQR | Periodic LQR | $\mathcal{S}, \mathcal{Y}$ (YALMIP) | Schur-complement LMI |
| §2 Iterative Riccati | Periodic LQR | $S, K$ (numeric) | Lyapunov fixed-point |
| §3 H₂ | H₂ norm minimisation | $\mathcal{P}, \gamma$ (YALMIP) | Bounded-Real LMI |
| §4 Riccati LMI | General Riccati | $\mathcal{P}$ (YALMIP) | Schur Riccati LMI |

> [!TIP]
> Start with the **iterative Riccati** (§2) for a quick baseline; switch to the **Schur LQR LMI** (§1) or **H₂** (§3) when you need to add structural or polytopic constraints.

---

[Back to Templates](Templates)
