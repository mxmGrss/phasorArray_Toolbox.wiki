# Template: Periodic Observer

Templates for state estimation in periodic systems — the **dual** of the control templates in [Optimal Control](Templates-Optimal-Control). All methods exploit the observation that the observer design swaps the roles of $A \leftrightarrow A^\top$, $B \leftrightarrow C^\top$, and $Q \leftrightarrow V$ (process ↔ measurement noise).

**Contents**
1. [Periodic Kalman Filter (LMI)](#1-periodic-kalman-filter-lmi)
2. [Periodic Observer via Iterative Riccati](#2-periodic-observer-via-iterative-riccati-dual-richarmonicklein)
3. [H₂ Observer (Dual of H₂ Control)](#3-h₂-observer-dual-of-h₂-control)

> [!NOTE]
> Every template assumes YALMIP and an SDP solver (e.g. MOSEK) are installed. See [Interfacing with YALMIP](Interfacing-with-YALMIP) for setup details.

---

## 1. Periodic Kalman Filter (LMI)

Designs a periodic observer gain $L(\theta)$ for the system

$$\begin{cases} \dot x &= A(t)x + B(t)u + w, \\\\ y &= C(t)x + v \end{cases}$$

by solving the **dual Lyapunov / Riccati inequality** so that the estimation error $e = x - \hat x$ with $\dot{\hat x} = A\hat x + Bu + L(y - C\hat x)$ converges to zero.

### Mathematical formulation (dual of Schur LQR)

$$\min_{\substack{\mathcal{Q}>0,\;\mathcal{Z}}}\; -\mathrm{tr}(\mathcal{Q}_0)$$
$$\text{s.t.}\quad\begin{bmatrix}
\mathcal{A}^H \mathcal{Q} + \mathcal{Q}\mathcal{A} - \mathcal{C}^H \mathcal{Z}^H - \mathcal{Z}\mathcal{C} + \dot{\mathcal{Q}} & \mathcal{Q} & \mathcal{Z}^H \\
\mathcal{Q} & -\mathcal{V}^{-1} & 0 \\
\mathcal{Z} & 0 & -\mathcal{W}^{-1}
\end{bmatrix}\!\!\leq 0$$

where $\mathcal{W}$ is the lifted process noise covariance, $\mathcal{V}$ the measurement noise covariance, and the lifted time-derivative satisfies $\mathcal{T}(\dot Q) = \dot{\mathcal{Q}} + \mathcal{N}\mathcal{Q} - \mathcal{Q}\mathcal{N}$; for periodic $Q$, $\dot{\mathcal{Q}}=0$ so $\mathcal{T}(\dot Q)=\mathcal{N}\mathcal{Q}-\mathcal{Q}\mathcal{N}$.

The observer gain is recovered as $L = \mathcal{Q}^{-1} \mathcal{Z}^H$.

### Template

```matlab
 HERE. Edit the wiki or regenerate.

%% ── Periodic Kalman Filter (Schur LMI — dual of LQR) ───────────────────
%  ẋ = A(t)x + B(t)u + w       (process noise w, covariance W)
%  y = C(t)x + v               (measurement noise v, covariance V)

%% 0. Problem data (replace with your system)
nx = 3;  ny = 2;  ha = 3;
T = 0.1;

rng(42);
A = PhasorArray(-2*eye(nx)) + PhasorArray.random(nx, nx, ha)*0.5; % strictly stable open-loop for illustration
C = (PhasorArray.random(ny, nx, ha));

% Noise covariances (periodic or constant)
W = PhasorArray(0.1 * eye(nx));    % process noise
V = PhasorArray(eye(ny));          % measurement noise

%% 1. Decision variables
hP  = 10;
h   = 10;

% Q is the state covariance matrix (symmetric, nx x nx)
Q_var = PhasorArray.ndsdpvar(nx, nx, hP, 'PhasorType', 'symmetric', 'real', true);
% Z = Q L — note: Z is nx × ny because L is nx × ny
Z     = PhasorArray.ndsdpvar(nx, ny, hP, 'PhasorType', 'full', 'real', true);

QT = Q_var.T_tb(h);
N  = N_tb(A, h, T);

%% 2. Dual Schur-complement LMI
%  Dual of the control problem: A Q + Q A' - Z C - C' Z' - dQ/dt + W
LMI_top = (A * Q_var + Q_var * A' - Z * C - C' * Z');
LMI_top_tb = LMI_top.T_tb(h) - (N*QT - QT*N);   % -dQ/dt lifting rules
LMI_top_tb = 0.5 * (LMI_top_tb + LMI_top_tb'); % Enforce numerical symmetry

ZT = Z.T_tb(h);

F = [QT >= 0];
F = [F, [...
    LMI_top_tb,  Q_var.T_tb(h),  ZT;
    Q_var.T_tb(h), -T_tb(W^-1, h), zeros((2*h+1)*nx, (2*h+1)*ny);
    ZT',            zeros((2*h+1)*ny, (2*h+1)*nx), -T_tb(V^-1, h)] <= -1e-6*eye(size(LMI_top_tb,1) + size(QT,1) + size(ZT,2))];

%% 3. Solve
obj = -trace(Q_var{:,:,0});
sol = optimize(F, obj, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 4. Extract observer gain L(t) = Q⁻¹ Z
if sol.problem == 0
    Q_opt = PhasorArray(value(Q_var.value));
    Z_opt = PhasorArray(value(Z.value));
    
    L = Q_opt \ Z_opt;
    L = L.reduce('reduceMethod', 'relative', 'reduceThreshold', 1e-4);

    % Check observer poles
    figure; plot(HmqNEig(A - L*C, h, T), 'o'); title('Observer eigenvalues');
    figure; stem(L); sgtitle('Observer gain L(\theta)');
    figure; lsim(A - L*C, 2, [], T); title('Observer error dynamics');
else
    warning('Observer LMI infeasible: %s', sol.info);
end
```

---

## 2. Periodic Observer via Iterative Riccati (Dual `RicHarmonicKlein`)

Uses `RicHarmonicKlein` on the **dual system** to solve the periodic **filtering Riccati equation**:
$$-\dot \Sigma + A\Sigma + \Sigma A^\top - \Sigma C^\top V^{-1} C \Sigma + W = 0$$

The duality mapping is:

| Control Riccati | Observer Riccati |
|:---|:---|
| $A$ | $A^\top$ |
| $B$ | $C^\top$ |
| $Q$ (state weight) | $W$ (process noise) |
| $R$ (control weight) | $V$ (measurement noise) |
| $K = R^{-1}B^\top S$ (gain) | $L = \Sigma C^\top V^{-1}$ (observer gain) |

### Template

```matlab
 HERE. Edit the wiki or regenerate.

%% ── Periodic Observer via Iterative Riccati ─────────────────────────────
%  ẋ = A(t)x + w,    y = C(t)x + v

%% 0. Problem data
nx = 3;  ny = 2;  ha = 3;
T = 0.1;

rng(42);
A = PhasorArray(-2*eye(nx)) + PhasorArray.random(nx, nx, ha)*0.5; % strictly stable open-loop for illustration
C = (PhasorArray.random(ny, nx, ha));

W = PhasorArray(0.1 * eye(nx));    % process noise covariance
V = PhasorArray(eye(ny));          % measurement noise covariance

%% 1. Dual Riccati: solve on (A', C', W, V)
%  A_dual = A'   (transpose of A)
%  B_dual = C'   (transpose of C)
%  Q_dual = W    (process noise = "state weight" in dual)
%  R_dual = V    (measurement noise = "control weight" in dual)
L0 = PhasorArray(zeros(ny, nx));   % initial dual gain (ny × nx)

[L_dual, Sigma, htrunc] = RicHarmonicKlein(A.', C.', W, V, L0, T, ...
    'max_iter', 100, 'residualThreshold', 1e-3, 'autoUpdateh', true);

%% 2. Observer gain: L = Σ C' V⁻¹
%  Note: RicHarmonicKlein returns K = R⁻¹B'S in the control sense
%        which corresponds to L' = V⁻¹ C Σ in the observer sense.
%  So L = L_dual' if viewing through duality.
L = L_dual.';

%% 3. Verify observer poles
fprintf('Observer truncation order: h = %d\n', htrunc);
figure; plot(HmqNEig(A - L*C, htrunc, T), 'o'); title('Observer eigenvalues');
figure; stem(L); sgtitle('Observer gain L(\theta)');

%% 4. Simulate estimation error dynamics
figure; lsim(A - L*C, 2, [], T); title('Observer error dynamics');
```

> [!TIP]
> The iterative Riccati is typically faster than the LMI for fixed-period (LTP) observer design. Use the LMI version (§1) when you need to add polytopic or structural constraints.

---

## 3. H₂ Observer (Dual of H₂ Control)

Minimises the $H_2$ norm from disturbance $w$ to estimation error $e$ by solving the dual of the H₂ control LMI.

### Mathematical formulation

$$\min_{\substack{\mathcal{P}>0,\;\gamma}}\;\gamma$$
$$\text{s.t.}\quad \mathcal{P} > 0,\quad
\begin{bmatrix}
-(\mathcal{A}\mathcal{P} + \mathcal{P}\mathcal{A}^H + \dot{\mathcal{P}} + \mathcal{W}) & \mathcal{P}\mathcal{C}^H \\
\mathcal{C}\mathcal{P} & \gamma \mathcal{V}
\end{bmatrix}\!\geq 0$$

### Template

```matlab
 HERE. Edit the wiki or regenerate.

%% ── H₂ Observer (Periodic Kalman Filter) ────────────────────────────────
%  dx/dt = A(t)x + w,    y = C(t)x + v,    e = x - x̂
%  w ~ N(0, W(t)),       v ~ N(0, V(t))

%% 0. Problem data
nx = 3;  ny = 2;  ha = 3;
T = 0.5;

rng(42);
A = PhasorArray(-5*eye(nx)) + PhasorArray.random(nx, nx, ha)*0.1; % strictly stable open-loop for illustration
C = PhasorArray.random(ny, nx, ha);

% Process and measurement noise covariances
W = PhasorArray(0.1 * eye(nx));    
V = PhasorArray(eye(ny));          

hP = 6;  h = 6;

%% 1. Decision variables 
% Find P(t) minimizing trace(P) subject to Riccati inequality
P  = PhasorArray.ndsdpvar(nx, nx, hP, 'PhasorType', 'symmetric', 'real', true);

PT = P.T_tb(h);
N  = N_tb(nx, h, T);

%% 2. Periodic Riccati LMI for observer
% A P + P A' - P C' V^-1 C P - dP/dt + W < 0
% Schur complement:
% [ A P + P A' - dP/dt + W,  P C' ]
% [          C P          ,   V   ] >= 0

AP   = T_tb((A * P + P * A'),h);     
Pdot = N * PT - PT * N;              % lifted d/dt P(t) properly with N*P - P*N
PC   = T_tb((P * C'),h);             
WT   = W.T_tb(h);
VT   = V.T_tb(h);

F11 = AP - Pdot + WT;
F12 = PC;

LMI_tb = [F11,  F12; 
          F12', VT];
LMI_tb = 0.5 * (LMI_tb + LMI_tb'); % Enforce exact symmetry numerically

F = [ PT >= 0 ];
F = [ F, LMI_tb >= 1e-6*eye(size(LMI_tb)) ];

%% 4. Solve
% Minimize the mean variance Trace(P_0)
obj = trace(P{:,:,0});
sol = optimize(F, obj, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 5. Extract observer gain: L = P C' V⁻¹
if sol.problem == 0
    PP = PhasorArray(value(P.value));
    
    % Gain calculation (V should be invertible)
    L  = (PP * C.') / V;
    L = L.reduce('reduceMethod', 'relative', 'reduceThreshold', 1e-4);

    fprintf('Observer variance (Trace P): %.6f\n', value(obj));
    figure; stem(L); sgtitle('Observer gain L(\theta)');
    figure; plot(HmqNEig(A - L*C, h, T), 'o'); title('H₂-optimal observer eig');
    figure; lsim(A - L*C, 4, [], T);           title('Observer error dynamics');
else
    warning('H₂ observer LMI infeasible: %s', sol.info);
end
```

---

## Quick comparison

| Template | Method | Variables | Best for |
|:---|:---|:---|:---|
| §1 Kalman (LMI) | Schur-complement | $\mathcal{Q}, \mathcal{Z}$ (YALMIP) | Polytopic / constrained design |
| §2 Iterative Riccati | Lyapunov fixed-point | $\Sigma, L$ (numeric) | Fast LTP baseline |
| §3 H₂ observer | Dual H₂ LMI | $\mathcal{P}, \gamma$ (YALMIP) | Optimal noise rejection |

> [!TIP]
> **Duality rule of thumb:** take any control template from the [Optimal Control](Templates-Optimal-Control) page and apply the substitutions $A \to A^H$, $B \to C^H$, $Q_\text{state} \to W_\text{process}$, $R_\text{control} \to V_\text{measurement}$ to get the corresponding observer.

---

[Back to Templates](Templates)
