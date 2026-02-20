# Template: Robust Control

Templates for robust stability analysis and gain-scheduled synthesis of periodic systems under parameter uncertainty, using the **PhasorArray** toolbox and YALMIP.

**Contents**
1. [Polytopic Stability](#1-polytopic-stability-ispolystable)
2. [Polytopic LQR Synthesis](#2-polytopic-lqr-synthesis)
3. [Polytopic H₂ Synthesis](#3-polytopic-h₂-synthesis)
4. [μ-Analysis (Structured Singular Value)](#4-μ-analysis-structured-singular-value)

> [!NOTE]
> These templates target **frequency-affine** (Linear Time-Periodic with varying period) systems of the form:
> $$\dot X = \bigl(A_0(\theta) + \omega  A_1(\theta) - \omega  N\bigr) X + B(\theta)  U$$
> where $\omega \in [\omega_{\min}, \omega_{\max}]$ is an uncertain or time-varying angular frequency. The polytope vertices are $\omega_{\min}$ and $\omega_{\max}$.

---

## 1. Polytopic Stability (`isPolyStable`)

Tests whether a **common Lyapunov function** $P(\theta) > 0$ exists such that the periodic system is stable for every $\omega$ in the polytope.

### Mathematical formulation

$$\mathcal{P} = \mathcal{P}^H > 0$$
$$\bigl(\mathcal{A}_0 + \omega_i \mathcal{A}_1\bigr)^H \mathcal{P} + \mathcal{P} \bigl(\mathcal{A}_0 + \omega_i \mathcal{A}_1\bigr) + \omega_i\bigl(\mathcal{N} \mathcal{P} - \mathcal{P} \mathcal{N}\bigr) < 0 \qquad \forall\; i \in \{1,2\}$$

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

For each vertex $`\omega_i`$, with $`\mathcal{A}_i = \mathcal{A}_0 + \omega_i \mathcal{A}_1 - \omega_i \mathcal{N}`$ and $`\mathcal{B}_i = \mathcal{B}_0 + \omega_i \mathcal{B}_1`$:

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

PTB  = P.T_tb(hlmi);
DwTB = (Dw * Dw').T_tb(hlmi);

%% 2. Stability LMI at each vertex (products computed before lifting)
F = [PTB >= 1e-6 * eye(size(PTB))];

for ii = 1:numel(omega_bornes)
    omega_i = omega_bornes(ii);
    T_i = 2*pi / omega_i;
    Ni  = N_tb(nx, hlmi, T_i);

    Ai = A0 + omega_i * A1;
    Bi = B0 + omega_i * B1;

    AiP  = (Ai * P).T_tb(hlmi);     % T_tb(Ai·P)
    BiY  = (Bi * Y).T_tb(hlmi);     % T_tb(Bi·Y)
    Pdot = Ni * PTB - PTB * Ni;      % lifted d/dt P(t)

    G1 = -(AiP + AiP') + Pdot + (BiY + BiY') - DwTB;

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



---

## 3. Polytopic H₂ Synthesis

Extends the LQR template to minimise the $H_2$ norm of $w \to z$ over the frequency polytope, with frequency-modulated performance outputs $z = [C]_i x + [D]_i u$.

### Mathematical formulation

$$\min_{\substack{\mathcal{P}>0,\;\mathcal{Y},\;\mathcal{W}}}\; \mathrm{tr}(\mathcal{W}_0)$$

For each vertex $`\omega_i`$, with $`\mathcal{A}_i = \mathcal{A}_0 + \omega_i \mathcal{A}_1 - \omega_i \mathcal{N}`$, $`\mathcal{B}_i`$, $`\mathcal{C}_i`$, $`\mathcal{D}_i`$ defined analogously:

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

PTB  = P.T_tb(hlmi);
WTB  = W.T_tb(hlmi);
BwTB = (Bw * Bw').T_tb(hlmi);

%% 2. LMIs at each vertex (products computed before lifting)
F = [PTB >= 1e-6 * eye(size(PTB))];

for ii = 1:numel(omega_bornes)
    omega_i = omega_bornes(ii);
    T_i = 2*pi / omega_i;
    Ni  = N_tb(nx, hlmi, T_i);

    Ai = A0 + omega_i * A1;
    Bi = B0 + omega_i * B1;
    Ci = C0 + omega_i * C1;
    Di = D0 + omega_i * D1;

    AiP  = (Ai * P).T_tb(hlmi);
    BiY  = (Bi * Y).T_tb(hlmi);
    Pdot = Ni * PTB - PTB * Ni;      % lifted d/dt P(t)

    % Stability: A P + P A^H - dot(P) - B Y - Y^H B^H + BwBw^H < 0
    F = [F; -(AiP + AiP') + Pdot + (BiY + BiY') - BwTB >= 1e-6*eye(size(PTB))];

    % H₂ performance: [W, CP-DY; (CP-DY)^H, P] >= 0
    G21 = (Ci * P - Di * Y).T_tb(hlmi);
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

Quantifies the **multiplicative robustness margin** of the frequency-affine periodic system
$$\dot x = \bigl(A_0(\theta) + \omega  A_1(\theta)\bigr)x, \qquad \omega \in [\omega_{\min},  \omega_{\max}]$$
against an unknown scalar perturbation $\delta$:
$$\dot x = (1+\delta)\bigl(A_0(\theta) + \omega  A_1(\theta)\bigr)x$$

Here $\omega$ is a **known scheduling parameter** (vertices of the polytope), while $\delta$ is the **uncertainty**. The two must not be confused.

### Background: general S-procedure with D-scaling

Consider the uncertain interconnection:

$$\begin{cases}\dot x = Ax + Bw, \\\\ z = Cx, \\\\ w = \Delta  z, \\\\ \|\Delta\|^2 \leq \beta\end{cases}$$

Using the S-procedure on the Lyapunov function $V = x^H P x$ with the supply rate $\beta  z^H D z - w^H D w \geq 0$, stability is guaranteed if $\exists\;P > 0,\;D > 0$:

$$\begin{bmatrix} A^H P + PA + \beta  C^H DC & PB \\\\ B^H P & -D \end{bmatrix} < 0$$

The largest feasible $`\beta^*`$ gives the robustness margin $`\|\Delta\|_{\max} = \sqrt{\beta^*}`$.

**D-scaling must commute with $\Delta$**: $D\Delta = \Delta D$.
- $\Delta = \delta I$ (scalar): $D$ is **free** (any Hermitian positive definite).
- $\Delta = \mathrm{diag}(\delta_1 I_{n_1},\dots,\delta_k I_{n_k})$ (block-diagonal): $D = \mathrm{diag}(D_1,\dots,D_k)$, block-conformal.
- $\Delta \in \mathbb{C}^{n\times n}$ (full): $D = d  I$ (scalar), reducing to $H_\infty$ analysis.

### Multiplicative uncertainty (template below)

The template implements the special case $`B = A`$, $`C = I`$ (multiplicative perturbation on the plant):

$$\begin{cases} \dot x = Ax + Aw, \\\\ z = x, \\\\ w = \delta\, z\end{cases}$$

i.e. $`\dot x = (1+\delta)Ax`$. Since $`\delta`$ is scalar, $D$ is free.

### Harmonic-domain extension

At each polytope vertex $\omega_i$, the lifted nominal dynamics is $`\mathcal{A}_i = \mathcal{T}_{tb}(A_i) - \omega_i\mathcal{N}`$ with $`A_i = A_0 + \omega_i A_1`$. The multiplicative uncertainty acts on the **plant** $`A_i(\theta)`$ (not on the derivative operator $\mathcal{N}$), so the uncertainty channel output is $`\hat{\mathcal{A}}_i = \mathcal{T}_{tb}(A_i)`$ (without $`\mathcal{N}`$).

Find the largest $\beta$ such that $\exists\;\mathcal{P} = \mathcal{P}^H > 0,\;\mathcal{D} = \mathcal{D}^H > 0$, for every vertex $\omega_i$:

$$\begin{bmatrix}
\mathcal{A}_i \mathcal{P} + \mathcal{P}\mathcal{A}_i^H + \beta  \mathcal{D} & \mathcal{P}\hat{\mathcal{A}}_i^H \\\\
\hat{\mathcal{A}}_i \mathcal{P} & -\mathcal{D}
\end{bmatrix} \leq 0$$

By Schur complement this is equivalent to:
$$\mathcal{A}_i \mathcal{P} + \mathcal{P}\mathcal{A}_i^H + \beta  \mathcal{D} + \mathcal{P}\hat{\mathcal{A}}_i^H  \mathcal{D}^{-1}  \hat{\mathcal{A}}_i\mathcal{P} \leq 0$$

- $\sqrt{\beta^*} > 1$: the system tolerates multiplicative perturbations exceeding 100 % of the dynamics — **robust**.
- $\sqrt{\beta^*} < 1$: the robustness margin is less than unity — **fragile**.

$\beta^*$ is found by **bisection**: double $\beta$ until infeasible, then binary-search.

### Template

```matlab
%% ── μ-Analysis via Bisection ────────────────────────────────────────────
%  Multiplicative uncertainty: (1+δ)(A₀(θ) + ω A₁(θ)),  ω ∈ [ωmin, ωmax]

%% 0. Problem data (replace with your system)
nx = 3;  ha = 3;
A0 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
A1 = mreal(rand_phasor(nx, nx, ha, 'output', 'PhasorArray'));
omega_bornes = [10, 100] * 2*pi;

hP = 10;  hlmi = 10;

%% 1. Decision variables
P = PhasorArray.ndsdpvar(nx, nx, hP);
D = PhasorArray.ndsdpvar(nx, nx, hP);   % D free (δ scalar ⇒ DΔ=ΔD for any D)

PTB = P.T_tb(hlmi);
DTB = D.T_tb(hlmi);

%% 2. Build parametric LMI blocks (function of β)
LMI_nom  = cell(2,1);   % nominal Lyapunov + uncertainty coupling
D_beta   = cell(2,1);   % β·D contribution

for i = 1:2
    omega_i = omega_bornes(i);
    T_i     = 2*pi / omega_i;
    Ai      = A0 + omega_i * A1;       % full plant at vertex
    Ni      = N_tb(nx, hlmi, T_i);

    % Nominal closed-loop: A_i P and derivative NP-PN
    AiP  = (Ai * P).T_tb(hlmi) - Ni * PTB;   % = (A_i,T − ωN)·P
    % Uncertainty channel: plant Toeplitz (without N)
    AiP_plant = (Ai * P).T_tb(hlmi);          % = T_tb(Ai·P)

    LMI_nom{i}  = [AiP + AiP',  AiP_plant'; AiP_plant, -DTB];
    D_beta{i}   = blkdiag(DTB, zeros(size(DTB)));
end

%% 3. Bisection on β  (max |δ|² ≤ β)
tol = 0.01;
beta_lo = 0;  beta_hi = 1;
ops = sdpsettings('solver', 'mosek', 'verbose', 0);

% Expand upper bound until infeasible
beta_cur = beta_hi;
while true
    F = [PTB >= 1e-12*eye(size(PTB)); DTB >= 1e-12*eye(size(DTB)); ...
         LMI_nom{1} + beta_cur * D_beta{1} <= 0; ...
         LMI_nom{2} + beta_cur * D_beta{2} <= 0];
    s = optimize(F, [], ops);
    if s.problem ~= 0 || beta_hi > 1e6, break; end
    beta_hi = beta_hi * 2;  beta_cur = beta_hi;
end

% Bisect
beta_star = 0;
while (beta_hi - beta_lo) > tol
    beta_mid = (beta_hi + beta_lo) / 2;
    F = [PTB >= 1e-12*eye(size(PTB)); DTB >= 1e-12*eye(size(DTB)); ...
         LMI_nom{1} + beta_mid * D_beta{1} <= 0; ...
         LMI_nom{2} + beta_mid * D_beta{2} <= 0];
    s = optimize(F, [], ops);
    if s.problem == 0
        beta_lo   = beta_mid;
        beta_star = beta_mid;
    else
        beta_hi = beta_mid;
    end
end

fprintf('Robustness margin: |δ|_max = √β* = %.4f  (β* = %.4f)\n', sqrt(beta_star), beta_star);
```



---

## Quick comparison

| Template | Goal | Variables | Key inequality |
|:---|:---|:---|:---|
| §1 Polytopic stability | Feasibility test | $\mathcal{P}$ | $\mathcal{A}_i^H \mathcal{P} + \mathcal{P}\mathcal{A}_i < 0$ |
| §2 Polytopic LQR | Gain synthesis | $\mathcal{P}, \mathcal{Y}, \mathcal{X}$ | Stability + Schur performance |
| §3 Polytopic H₂ | Norm minimisation | $\mathcal{P}, \mathcal{Y}, \mathcal{W}$ | Stability + $[\mathcal{W},  \mathcal{CP}\!-\!\mathcal{DY}]$ |
| §4 μ-analysis | Robustness margin | $\mathcal{P}, \mathcal{D}$ | D-scaled bisection on $\beta$ |

---

[Back to Templates](Templates)
