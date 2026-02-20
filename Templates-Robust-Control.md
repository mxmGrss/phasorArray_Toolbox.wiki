# Template: Robust Control

Templates for robust stability analysis and gain-scheduled synthesis of periodic systems under parameter uncertainty, using the **PhasorArray** toolbox and YALMIP.

> [!NOTE]
> These templates target **frequency-affine** (Linear Time-Periodic with varying period) systems of the form:
> $$\dot X = \bigl(A_0(\theta) + \omega\, A_1(\theta) - \omega\, N\bigr) X + B(\theta)\, U$$
> where $\omega \in [\omega_{\min},\,\omega_{\max}]$ is an uncertain or time-varying angular frequency. The polytope vertices are $\omega_{\min}$ and $\omega_{\max}$.

---

## 1. Polytopic Stability (`isPolyStable`)

Tests whether a **common Lyapunov function** $P(\theta) > 0$ exists such that the periodic system is stable for every $\omega$ in the polytope.

### Mathematical formulation

$$\mathcal{P} = \mathcal{P}^H > 0$$
$$\bigl(\mathcal{A}_0 + \omega_i \mathcal{A}_1\bigr)^\top \mathcal{P} + \mathcal{P} \bigl(\mathcal{A}_0 + \omega_i \mathcal{A}_1\bigr) + \omega_i\bigl(\mathcal{N} \mathcal{P} - \mathcal{P} \mathcal{N}\bigr) < 0 \qquad \forall\; i \in \{1,2\}$$

### Template

```matlab
%% ── Polytopic Stability Test ────────────────────────────────────────────
% Is there a common periodic Lyapunov function P(θ) > 0 for all ω ∈ [ω₁, ω₂]?

%% 0. Problem data (replace with your system)
nx = 3;  ha = 3;
A0 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
A1 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
omega_bornes = [10, 100] * 2*pi;       % [rad/s]

hP   = 10;     % Lyapunov harmonic order
hlmi = 10;     % LMI truncation order

%% 1. Decision variable
P   = PhasorArray.ndsdpvar(nx, nx, hP);
PTB = P.T_tb(hlmi);

%% 2. Build LMI at each vertex
constraints = [PTB >= 1e-7 * eye(size(PTB))];

for i = 1:numel(omega_bornes)
    omega_i = omega_bornes(i);
    T_i     = 2*pi / omega_i;
    Ai      = A0 + omega_i * A1;

    % Lyapunov inequality:  Ai'P + PAi - ω(NP - PN) < 0
    AiP     = Ai.' * P;
    AiP_TB  = AiP.T_tb(hlmi) - N_tb(nx, hlmi, T_i)' * PTB;

    constraints = [constraints; ...
        AiP_TB + AiP_TB' <= -1e-4 * eye(size(PTB))];
end

%% 3. Solve (feasibility)
sol = optimize(constraints, [], sdpsettings('solver', 'mosek', 'verbose', 0));

if sol.problem == 0
    fprintf('System is ROBUSTLY STABLE over [%.1f, %.1f] rad/s\n', omega_bornes);
    P_opt = sdpval(P);
    figure; plot(P_opt, 2*pi/omega_bornes(1)); title('Common Lyapunov P(t)');
else
    fprintf('Stability LMI INFEASIBLE: %s\n', sol.info);
end
```

> [!TIP]
> The toolbox ships `isPolyStable(A0, 'A1', A1, 'omega_bornes', omega_bornes, 'hP', hP, 'hlmi', hlmi)` which wraps exactly this pattern. Use the template above when you need to customise the constraints.

---

## 2. Polytopic LQR Synthesis

Synthesises a periodic gain $K(\theta)$ stabilising the system over the entire frequency polytope while minimising a quadratic cost.

### Mathematical formulation

$$\min_{\substack{\mathcal{P}>0,\;\mathcal{Y}}}\; \gamma + \mathrm{tr}(\mathcal{Q}\mathcal{P}) + \mathrm{tr}(\mathcal{X})$$

$$\text{s.t.}\quad \mathcal{P} > 0, \quad
\begin{bmatrix}\mathcal{X} & \mathcal{R}^{1/2}\mathcal{Y} \\\\ \mathcal{Y}^H \mathcal{R}^{1/2} & \mathcal{P}\end{bmatrix} \geq 0$$

For each vertex $\omega_i$, with $\mathcal{A}_i = \mathcal{A}_0 + \omega_i \mathcal{A}_1 - \omega_i \mathcal{N}$ and $\mathcal{B}_i = \mathcal{B}_0 + \omega_i \mathcal{B}_1$:
$$\mathcal{A}_i \mathcal{P} + \mathcal{P} \mathcal{A}_i^H - \mathcal{B}_i \mathcal{Y} - \mathcal{Y}^H \mathcal{B}_i^H + \mathcal{D}_w \mathcal{D}_w^H < 0$$

### Template

```matlab
%% ── Polytopic LQR Synthesis (frequency-affine) ─────────────────────────
%  ẋ = (A₀ + ω A₁ − ωN)X + (B₀ + ω B₁)U     ω ∈ [ωmin, ωmax]

%% 0. Problem data
nx = 3;  nu = 2;  ha = 3;
omega_bornes = [100, 1500] * 2*pi / 60;    % RPM → rad/s

A0 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
A1 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
B0 = mreal(rand_phasor(nx, nu, ha, 'output', 'PhasorArray'));
B1 = mreal(rand_phasor(nx, nu, ha, 'output', 'PhasorArray'));

Q = PhasorArray(diag([1 1 10]));    % state weight
R = PhasorArray(eye(nu));           % control weight
Dw = PhasorArray(eye(nx));          % disturbance input

hP = 10;  hlmi = 10;

%% 1. Decision variables
Y = PhasorArray.ndsdpvar(nu, nx, hP, 'PhasorType', 'full');
P = PhasorArray.ndsdpvar(nx, nx, hP);
X = PhasorArray.ndsdpvar(nu, nu, hP);

sdpvar gam;

YT  = Y.T_tb(hlmi);
PTB = P.T_tb(hlmi);

%% 2. Hankel decompositions
[~, A0JHm, A0Hp, ~] = A0.TBHankel(hlmi);
[~, A1JHm, A1Hp, ~] = A1.TBHankel(hlmi);
[YHpJ, ~, ~, YHm]   = Y.TBHankel(hlmi);
[PHpJ, ~, ~, PHm]   = P.TBHankel(hlmi);
[~, B0JHm, B0Hp, ~] = B0.TBHankel(hlmi);
[~, B1JHm, B1Hp, ~] = B1.TBHankel(hlmi);

A0TB = A0.T_tb(hlmi);  A1TB = A1.T_tb(hlmi);
B0TB = B0.T_tb(hlmi);  B1TB = B1.T_tb(hlmi);
DwTB = (Dw * Dw').T_tb(hlmi);

%% 3. Stability LMI at each vertex
F = [PTB >= 1e-6 * eye(size(PTB))];

for ii = 1:numel(omega_bornes)
    omega_i = omega_bornes(ii);
    T_i = 2*pi / omega_i;

    Almi   = A0TB + omega_i * A1TB - N_tb(A0, hlmi, T_i);
    AHplmi = A0Hp + omega_i * A1Hp;
    AJHlmi = A0JHm + omega_i * A1JHm;

    Blmi   = B0TB + omega_i * B1TB;
    BHplmi = B0Hp + omega_i * B1Hp;
    BJHlmi = B0JHm + omega_i * B1JHm;

    G11 = Almi*PTB + AHplmi*PHm + AJHlmi*PHpJ;
    G12 = Blmi*YT  + BHplmi*YHm + BJHlmi*YHpJ;

    G1 = -G11 - G11' + G12 + G12' - DwTB;

    F = [F; G1 >= 1e-6 * eye(size(G1))];
end

%% 4. Performance LMI: [X R^{1/2}Y; Y'R^{1/2} P] >= 0
Rsqrt = reduce(R^(1/2));
G2 = [X, Rsqrt*Y; (Y.')*Rsqrt, P];
F  = [F; G2.T_tb(hlmi) >= 1e-6 * eye(size(G2.T_tb(hlmi)))];

% Trace constraint
F = [F; phas(-trace(Q*P) - trace(X) + gam, 0) >= 0];

%% 5. Solve
obj = gam;
sol = optimize(F, obj, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 6. Extract controller
if sol.problem == 0
    K = sdpval(Y) / sdpval(P);
    fprintf('Optimal γ = %.4e\n', value(gam));

    figure; stem(K); sgtitle('K(\theta)');
end
```

> [!TIP]
> The PMSM companion project provides ready-made wrappers:
> - `synthesisFrequencyAffineLMI` — polytopic LQR with energy penalties  
> - `synthesisFrequencyAffineLMI_Pierre` — compact Schur form (fewer LMI blocks)  
> - `synthesisFrequencyAffineLMI_H2` — H₂ with frequency-modulated performance outputs

---

## 3. Polytopic H₂ Synthesis

Extends the LQR template to minimise the $H_2$ norm of $w \to z$ over the frequency polytope, with frequency-modulated performance outputs $z = [C]_i x + [D]_i u$.

### Mathematical formulation

$$\min_{\substack{\mathcal{P}>0,\;\mathcal{Y},\;\mathcal{W}}}\; \mathrm{tr}(\mathcal{W}_0)$$

For each vertex $\omega_i$, with $\mathcal{A}_i = \mathcal{A}_0 + \omega_i \mathcal{A}_1 - \omega_i \mathcal{N}$, $\mathcal{B}_i$, $\mathcal{C}_i$, $\mathcal{D}_i$ defined analogously:
$$\mathcal{A}_i \mathcal{P} + \mathcal{P} \mathcal{A}_i^H - \mathcal{B}_i \mathcal{Y} - \mathcal{Y}^H \mathcal{B}_i^H + \mathcal{B}_w \mathcal{B}_w^H < 0$$
$$\begin{bmatrix}\mathcal{W} & \mathcal{C}_i \mathcal{P} - \mathcal{D}_i \mathcal{Y} \\\\ (\mathcal{C}_i \mathcal{P} - \mathcal{D}_i \mathcal{Y})^H & \mathcal{P}\end{bmatrix} \geq 0$$

### Template

```matlab
%% ── Polytopic H2 Synthesis ──────────────────────────────────────────────
%  ẋ = [A]X + [B]U + Bw·w,    z = [C]X + [D]U
%  [·]_i = ·₀ + ωᵢ·₁        ω ∈ [ωmin, ωmax]

%% 0. Problem data
nx = 3;  nu = 2;  ny = 4;  ha = 3;
omega_bornes = [100, 1500] * 2*pi / 60;

A0 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
A1 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
B0 = mreal(rand_phasor(nx, nu, ha, 'output', 'PhasorArray'));
B1 = mreal(rand_phasor(nx, nu, ha, 'output', 'PhasorArray'));
C0 = mreal(rand_phasor(ny, nx, ha, 'output', 'PhasorArray'));
C1 = mreal(rand_phasor(ny, nx, ha, 'output', 'PhasorArray'));
D0 = mreal(rand_phasor(ny, nu, ha, 'output', 'PhasorArray'));
D1 = mreal(rand_phasor(ny, nu, ha, 'output', 'PhasorArray'));
Bw = PhasorArray(eye(nx));

hP = 10;  hlmi = 10;

%% 1. Decision variables
Y = PhasorArray.ndsdpvar(nu, nx, hP, 'PhasorType', 'full');
P = PhasorArray.ndsdpvar(nx, nx, hP);
W = PhasorArray.ndsdpvar(ny, ny, hP);

YT  = Y.T_tb(hlmi);  PTB = P.T_tb(hlmi);  WTB = W.T_tb(hlmi);
BwTB = (Bw * Bw').T_tb(hlmi);

%% 2. Hankel decompositions
[~, A0JHm, A0Hp, ~] = A0.TBHankel(hlmi);
[~, A1JHm, A1Hp, ~] = A1.TBHankel(hlmi);
[YHpJ, ~, ~, YHm]   = Y.TBHankel(hlmi);
[PHpJ, ~, ~, PHm]   = P.TBHankel(hlmi);
[~, B0JHm, B0Hp, ~] = B0.TBHankel(hlmi);
[~, B1JHm, B1Hp, ~] = B1.TBHankel(hlmi);

A0TB = A0.T_tb(hlmi);  A1TB = A1.T_tb(hlmi);
B0TB = B0.T_tb(hlmi);  B1TB = B1.T_tb(hlmi);

%% 3. LMIs at each vertex
F = [PTB >= 1e-6 * eye(size(PTB))];

for ii = 1:numel(omega_bornes)
    omega_i = omega_bornes(ii);
    T_i = 2*pi / omega_i;

    % Frequency-affine operators at vertex
    Almi = A0TB + omega_i*A1TB - N_tb(A0, hlmi, T_i);
    Blmi = B0TB + omega_i*B1TB;
    Clmi = (C0 + omega_i*C1).T_tb(hlmi);   % or use spTB for sparse
    Dlmi = (D0 + omega_i*D1).T_tb(hlmi);

    AHp = A0Hp + omega_i*A1Hp;    AJH = A0JHm + omega_i*A1JHm;
    BHp = B0Hp + omega_i*B1Hp;    BJH = B0JHm + omega_i*B1JHm;

    % Stability: [A]P + P[A]' - [B]Y - Y'[B]' + BwBw' < 0
    G11 = Almi*PTB + AHp*PHm + AJH*PHpJ;
    G12 = Blmi*YT  + BHp*YHm + BJH*YHpJ;
    F = [F; -G11 - G11' + G12 + G12' - BwTB >= 1e-6*eye(size(PTB))];

    % H2 performance: [W, CP-DY; (CP-DY)', P] >= 0
    %   (using simplified TB form — for higher accuracy use spTBHankel)
    G21 = Clmi*PTB - Dlmi*YT;
    F = [F; [WTB, G21; G21', PTB] >= 1e-6*eye(size(WTB)+size(PTB))];
end

%% 4. Solve
gamma = phas(trace(W), 0);
sol   = optimize(F, gamma, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 5. Extract
if sol.problem == 0
    K = sdpval(Y) / sdpval(P);
    fprintf('Optimal H2 norm: %.4e\n', value(gamma));

    figure; stem(K); sgtitle('Gain-scheduled K(\theta)');
end
```

---

## 4. μ-Analysis (Structured Singular Value)

Given the frequency-affine periodic system
$$\dot X = \bigl(A_0(\theta) + \omega\,A_1(\theta)\bigr)X, \qquad \omega \in [\omega_{\min},\,\omega_{\max}]$$
where $A_0$ captures the periodic dynamics and $A_1$ the frequency-sensitive part, **how much can $A_1$ be amplified before the system loses stability?**

Formally, find the largest scalar $\beta^*$ such that $\dot X = (A_0 + \beta\,\omega\,A_1 - \omega\,N)X$ remains stable for every $\omega$ in the polytope.

- $\beta^* > 1$: the system tolerates more frequency-dependent uncertainty than the nominal $A_1$ — **robust**.
- $\beta^* < 1$: the nominal $A_1$ is already too large — **marginally stable**.
- The value $\gamma = \sqrt{\beta^*}$ gives a harmonic-domain analogue of the structured singular value.

### Mathematical formulation

For a given $\beta$, the feasibility LMI with **D-scaling** reads: find $\mathcal{P} = \mathcal{P}^H > 0$, $\mathcal{D} = \mathcal{D}^H > 0$ such that for each vertex $\omega_i$:

$$\begin{bmatrix}
\mathcal{A}_i \mathcal{P} + \mathcal{P}\mathcal{A}_i^H + \beta\,\mathcal{D} & \mathcal{P}\mathcal{A}_0^H \\
\mathcal{A}_0 \mathcal{P} & -\mathcal{D}
\end{bmatrix} \leq 0$$

where $\mathcal{A}_i = \mathcal{T}_{tb}(A_0 + \omega_i A_1) - \omega_i\mathcal{N}$ is the lifted dynamics at vertex $i$, and $\mathcal{A}_0 = \mathcal{T}_{tb}(A_0)$ is the nominal part.

By Schur complement, this is equivalent to:
$$\mathcal{A}_i \mathcal{P} + \mathcal{P}\mathcal{A}_i^H + \beta\,\mathcal{D} + \mathcal{P}\mathcal{A}_0^H\,\mathcal{D}^{-1}\,\mathcal{A}_0\mathcal{P} \leq 0$$

The periodic D-scaling $\mathcal{D}(\theta)$ parametrises the trade-off between Lyapunov decay and the nominal coupling penalty. $\beta^*$ is found by **bisection**: expand $\beta$ until infeasible, then binary-search.

### Template

```matlab
%% ── μ-Analysis via Bisection ────────────────────────────────────────────
%  A(t, ω) = A₀(θ) + ω A₁(θ) − ω N      ω ∈ [ωmin, ωmax]

%% 0. Problem data (replace with your system)
nx = 3;  ha = 3;
A0 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
A1 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
omega_bornes = [10, 100] * 2*pi;

hP = 10;  hlmi = 10;

%% 1. Decision variables
P = PhasorArray.ndsdpvar(nx, nx, hP);
D = PhasorArray.ndsdpvar(nx, nx, hP);

PTB = P.T_tb(hlmi);
DTB = D.T_tb(hlmi);

%% 2. Build parametric LMI blocks (function of β)
LMI_blocks = cell(2,1);   % one per vertex
D_blocks   = cell(2,1);

for i = 1:2
    omega_i = omega_bornes(i);
    T_i     = 2*pi / omega_i;
    Ai      = A0 + omega_i * A1;
    Ni      = A0;     % "nominal" part for uncertainty structure

    AiP_TB = (Ai * P).T_tb(hlmi) - N_tb(nx, hlmi, T_i) * PTB;
    NiP_TB = (Ni * P).T_tb(hlmi);

    LMI_blocks{i} = [AiP_TB + AiP_TB', NiP_TB'; NiP_TB, -DTB];
    D_blocks{i}   = [DTB, zeros(size(AiP_TB)); zeros(size(AiP_TB)), zeros(size(DTB))];
end

%% 3. Bisection
tol = 0.01;
beta_lo = 0;  beta_hi = 1;
ops = sdpsettings('solver', 'mosek', 'verbose', 0);

% Expand upper bound until infeasible
beta_cur = beta_hi;
while true
    F = [PTB >= 1e-12*eye(size(PTB)); DTB >= 1e-12*eye(size(DTB)); ...
         LMI_blocks{1} <= -beta_cur * D_blocks{1}; ...
         LMI_blocks{2} <= -beta_cur * D_blocks{2}];
    s = optimize(F, [], ops);
    if s.problem ~= 0 || beta_hi > 1e6, break; end
    beta_hi = beta_hi * 2;  beta_cur = beta_hi;
end

% Bisect
beta_star = 0;
while (beta_hi - beta_lo) > tol
    beta_mid = (beta_hi + beta_lo) / 2;
    F = [PTB >= 1e-12*eye(size(PTB)); DTB >= 1e-12*eye(size(DTB)); ...
         LMI_blocks{1} <= -beta_mid * D_blocks{1}; ...
         LMI_blocks{2} <= -beta_mid * D_blocks{2}];
    s = optimize(F, [], ops);
    if s.problem == 0
        beta_lo   = beta_mid;
        beta_star = beta_mid;
    else
        beta_hi = beta_mid;
    end
end

fprintf('Max admissible scaling: β* = %.4f  (γ = √β = %.4f)\n', beta_star, sqrt(beta_star));
```

> [!TIP]
> The PMSM companion project ships `muAnalisys(A0, 'A1', A1, 'omega_bornes', omega_bornes, 'hP', hP, 'hlmi', hlmi)` which encapsulates this bisection loop with warm-starting.

---

## Quick comparison

| Template | Goal | Variables | Key inequality |
|:---|:---|:---|:---|
| §1 Polytopic stability | Feasibility test | $\mathcal{P}$ | $\mathcal{A}_i^H \mathcal{P} + \mathcal{P}\mathcal{A}_i < 0$ |
| §2 Polytopic LQR | Gain synthesis | $\mathcal{P}, \mathcal{Y}, \mathcal{X}$ | Stability + Schur performance |
| §3 Polytopic H₂ | Norm minimisation | $\mathcal{P}, \mathcal{Y}, \mathcal{W}$ | Stability + $[\mathcal{W},\, \mathcal{CP}\!-\!\mathcal{DY}]$ |
| §4 μ-analysis | Robustness margin | $\mathcal{P}, \mathcal{D}$ | D-scaled bisection on $\beta$ |

---

[Back to Templates](Templates)
