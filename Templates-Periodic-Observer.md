# Template: Periodic Observer

Templates for state estimation in periodic systems — the **dual** of the control templates in [Optimal Control](Templates-Optimal-Control). All methods exploit the observation that the observer design swaps the roles of $A \leftrightarrow A^\top$, $B \leftrightarrow C^\top$, $Q \leftrightarrow W$ and $R \leftrightarrow V$ (state/control weights ↔ process/measurement noise covariances); for LTP data the swap also flips the time direction (see §2).

**Contents**
1. [Periodic Kalman Filter (LMI)](#1-periodic-kalman-filter-lmi)
2. [Periodic Observer via Iterative Riccati](#2-periodic-observer-via-iterative-riccati-dual-richarmonicklein)
   - [2bis. Dedicated function `KalHarmonicKleinGen`](#2bis-dedicated-function-kalharmonickleingen)
3. [H₂ Observer (Dual of H₂ Control)](#3-h₂-observer-dual-of-h₂-control)

> [!NOTE]
> Every template assumes YALMIP and an SDP solver (e.g. MOSEK) are installed. See [Interfacing with YALMIP](Interfacing-with-YALMIP) for setup details.

---

## 1. Periodic Kalman Filter (LMI)

Designs a periodic observer gain $L(\theta)$ for the system

$$\begin{cases} \dot x &= A(t)x + B(t)u + w, \\\\ y &= C(t)x + v \end{cases}$$

by solving the **dual Lyapunov / Riccati inequality** so that the estimation error $e = x - \hat x$ with $\dot{\hat x} = A\hat x + Bu + L(y - C\hat x)$ converges to zero.

### Mathematical formulation (dual of Schur LQR)

$$\min_{\mathcal{Q}>0,\;\mathcal{Z}}\; -\mathrm{tr}(\mathcal{Q}_0)$$
$$\text{s.t.}\quad\begin{bmatrix}
\mathcal{A}^H \mathcal{Q} + \mathcal{Q}\mathcal{A} - \mathcal{Z}\mathcal{C} - \mathcal{C}^H \mathcal{Z}^H + \dot{\mathcal{Q}} & \mathcal{Q} & \mathcal{Z} \\\\
\mathcal{Q} & -\mathcal{W}^{-1} & 0 \\\\
\mathcal{Z}^H & 0 & -\mathcal{V}^{-1}
\end{bmatrix}\!\!\leq 0$$

where $\mathcal{W}$ is the lifted process noise covariance, $\mathcal{V}$ the measurement noise covariance, and the lifted time-derivative satisfies $\mathcal{T}(\dot Q) = \dot{\mathcal{Q}} + \mathcal{N}\mathcal{Q} - \mathcal{Q}\mathcal{N}$. For periodic $Q$, $\dot{\mathcal{Q}}=0$ so $\mathcal{T}(\dot Q)=\mathcal{N}\mathcal{Q}-\mathcal{Q}\mathcal{N}$.

The observer gain is recovered as $L = \mathcal{Q}^{-1} \mathcal{Z}$.

Here $\mathcal{Q}$ plays the role of the lifted **information matrix**
(inverse covariance): the Schur complement of the LMI is the information-form
Riccati inequality, and $Q^{-1}$ upper-bounds the error covariance achieved
by the extracted gain. Maximising $\mathrm{tr}(\mathcal{Q}_0)$ tightens the
bound; the continuous-symbol optimum gives a covariance bound, close to but not
identical to the Kalman gain of §2 (the trace objective is a proxy).

### Template

```matlab
% Note: a finite section T_tb(M,h) >= 0 is a necessary condition only; it does
% not imply M(t) >= 0 for all t (TBLMI paper, corrected, Sec. V-A). For an exact
% certificate impose M.gramConstraint(margin) on the symbols instead, as in
% templates/Optimal-Control/periodic_riccati_lmi.m.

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

% Q is the information matrix (inverse error covariance, symmetric, nx x nx)
Q_var = PhasorArray.ndsdpvar(nx, nx, hP);
% Z = Q L — note: Z is nx × ny because L is nx × ny
Z     = PhasorArray.ndsdpvar(nx, ny, hP, "symmetry","real");

QT = Q_var.T_tb(h);
N  = N_tb(A, h, T);

%% 2. Dual Schur-complement LMI (information form)
%  Backward observer certificate, linear in (Q, Z = Q*L):
%  A'Q + Q A - Z C - C' Z' + dQ/dt   (the derivative enters with +)
LMI_top = (A' * Q_var + Q_var * A - Z * C - C' * Z');
LMI_top_tb = LMI_top.T_tb(h) + (N*QT - QT*N);   % +dQ/dt lifting rule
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
    figure('Name','kalman_lmi — Observer eigenvalues'); plot(HmqNEig(A - L*C, h, T), 'o'); title('Observer eigenvalues');
    figure('Name','kalman_lmi — Observer gain'); stem(L); sgtitle('Observer gain L(\theta)');
    figure('Name','kalman_lmi — Error dynamics'); lsim(A - L*C, 2, [], T); title('Observer error dynamics');
else
    warning('Observer LMI infeasible: %s', sol.info);
end
```

---

## 2. Periodic Observer via Iterative Riccati (Dual `RicHarmonicKlein`)

Uses `RicHarmonicKlein` on the **dual system** to solve the periodic **filtering Riccati equation** (a *forward* equation):
$$\dot \Sigma = A\Sigma + \Sigma A^\top - \Sigma C^\top V^{-1} C \Sigma + W$$

The duality mapping is:

| Control Riccati | Observer Riccati |
|:---|:---|
| $A$ | $A^\top$ |
| $B$ | $C^\top$ |
| $Q$ (state weight) | $W$ (process noise) |
| $R$ (control weight) | $V$ (measurement noise) |
| `direction='backward'` (default) | `direction='forward'` |
| $K = R^{-1}B^\top S$ (gain) | $L = \Sigma C^\top V^{-1}$ (observer gain) |

> [!WARNING]
> **For LTP systems, transposition alone is NOT the duality.** The control
> solver integrates a *backward* (cost-to-go) equation while the filter
> Riccati is *forward* (covariance). Calling
> `RicHarmonicKlein(A.', C.', W, V)` without `direction='forward'` solves the
> covariance of the **anticausal** filter: a symmetric, positive, plausible,
> and wrong answer (residual ratio $\sim 10^{11}$ on the true filtering
> equation). The two coincide only in the LTI case.

### The harmonic view: LTI duality on the lifted system

In the harmonic domain the LTP plant is the LTI system with state matrix
$\mathcal{A} - \mathcal{N}$ (where $\mathcal{A} = \mathcal{T}(A)$) and output
matrix $\mathcal{C} = \mathcal{T}(C)$; see [Theory](Theory). Textbook LTI
duality applies verbatim: the dual system is

$$\dot Z = (\mathcal{A} - \mathcal{N})^{H} Z + \mathcal{C}^{H} U.$$

Let $\Sigma$ denote the T-periodic error covariance; the stabilising
solution of the lifted filter Riccati equation inherits the Toeplitz
structure, so its unknown is $\mathcal{T}(\Sigma)$ and the equation is the
plain algebraic Riccati equation

$$(\mathcal{A} - \mathcal{N})\,\mathcal{T}(\Sigma) + \mathcal{T}(\Sigma)\,(\mathcal{A} - \mathcal{N})^{H} - \mathcal{T}(\Sigma)\,\mathcal{C}^{H} \mathcal{V}^{-1} \mathcal{C}\,\mathcal{T}(\Sigma) + \mathcal{W} = 0,$$

with gain $\mathcal{L} = \mathcal{T}(\Sigma)\,\mathcal{C}^{H}\mathcal{V}^{-1} = \mathcal{T}(\Sigma C^\top V^{-1})$.

Going back to the time domain: since $\mathcal{N}^{H} = -\mathcal{N}$,

$$(\mathcal{A} - \mathcal{N})\,\mathcal{T}(\Sigma) + \mathcal{T}(\Sigma)\,(\mathcal{A} - \mathcal{N})^{H} = \mathcal{A}\,\mathcal{T}(\Sigma) + \mathcal{T}(\Sigma)\,\mathcal{A}^{H} - \big(\mathcal{N}\,\mathcal{T}(\Sigma) - \mathcal{T}(\Sigma)\,\mathcal{N}\big),$$

where $\mathcal{N}\mathcal{T}(\Sigma) - \mathcal{T}(\Sigma)\mathcal{N} = \mathcal{T}(\dot\Sigma)$
is the lifted derivative. The lifted ARE is therefore the Toeplitz transform
of

$$-\dot\Sigma + A\Sigma + \Sigma A^\top - \Sigma C^\top V^{-1} C \Sigma + W = 0,$$

the **forward** filter Riccati above, with $L = \Sigma C^\top V^{-1}$. The
sign of the derivative comes from the Hermitian transpose of the full lifted
state matrix, $(\mathcal{A} - \mathcal{N})^H = \mathcal{A}^H + \mathcal{N}$.
Transposing $\mathcal{A}$ alone, with $-\mathcal{N}$ left untouched, yields
the anticausal problem of the warning above. In solver terms,
`direction='forward'` supplies the $+\mathcal{N}$ required by the duality.

### Template

```matlab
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
%  Transposition must be combined with direction="forward" for filtering.
%  A_dual = A'   (transpose of A)
%  B_dual = C'   (transpose of C)
%  Q_dual = W    (process noise = "state weight" in dual)
%  R_dual = V    (measurement noise = "control weight" in dual)
L0 = PhasorArray(zeros(ny, nx));   % initial dual gain (ny × nx)

[L_dual, Sigma, info_ric] = hare(A.', C.', W, V, "K0", L0, "T", T, ...
    "direction", "forward", "maxIter", 100, "thresholdResidual", 1e-3, "autoUpdateh", true);

%% 2. Observer gain: L = Σ C' V⁻¹
%  Note: hare returns K = R⁻¹B'S in the control sense
%        which corresponds to L' = V⁻¹ C Σ in the observer sense.
%  So L = L_dual' if viewing through duality.
L = L_dual.';

%% 3. Verify observer poles
fprintf('Observer truncation order: h = %d\n', info_ric.h);
figure('Name','observer_riccati — Observer eigenvalues'); plot(HmqNEig(A - L*C, info_ric.h, T), 'o'); title('Observer eigenvalues');
figure('Name','observer_riccati — Observer gain'); stem(L); sgtitle('Observer gain L(\theta)');

%% 4. Simulate estimation error dynamics
figure('Name','observer_riccati — Error dynamics'); lsim(A - L*C, 2, [], T); title('Observer error dynamics');
```

> [!TIP]
> The iterative Riccati is typically faster than the LMI for fixed-period (LTP) observer design. Use the LMI version (§1) when you need to add polytopic or structural constraints.

---

## 2bis. Dedicated function `KalHarmonicKleinGen`

`KalHarmonicKleinGen` packages the dual mapping of §2, including the
mass-matrix (descriptor) case. For the plant

$$E(t)\,\dot x = A(t)\,x + w, \qquad y = C(t)\,x + v$$

it computes the periodic Kalman gain **without ever inverting $E(t)$ and
without forming $\dot E(t)$**, and the observer is realised in descriptor
form (mass *outside* the derivative, mirroring the plant):

$$E(t)\,\dot{\hat x} = A(t)\,\hat x + L(t)\,\big(y - C(t)\,\hat x\big), \qquad L = E\,Y\,C^\top V^{-1}$$

```matlab
% Standard periodic Kalman filter (E = [] → identity):
[L, Y, info] = KalHarmonicKleinGen(A, C, W, V, [], [], T);

% Descriptor example: replace E with your nonsingular mass matrix.
E = PhasorArray(eye(nx));
[L, Y, info] = KalHarmonicKleinGen(A, C, W, V, E, [], T, ...
    'autoUpdateh', true, 'thresholdResidual', 1e-9);

% info.resFiltnorm : residual of the filtering GARE, recomputed on the
%                    filter side with the original data (independent check)
```

Internally it is the §2 recipe generalised: it calls
`RicHarmonicKleinGen(A.', C.', W, V, E.', direction='forward',
derivativeForm='sandwich')` and transposes the gain. The `'sandwich'` flag
reflects a structural fact of descriptor filtering: the covariance GARE
carries the *sandwiched* derivative $E\,\dot Y\,E^\top$, **not** the product
derivative $\tfrac{d}{dt}(E\,Y\,E^\top)$, because the $\dot E$ terms cancel
in the covariance substitution $P_z = E\,Y\,E^\top$. See the
`KalHarmonicKleinGen` header for the full derivation.

---

## 3. H₂ Observer (covariance LMI, subsolution form)

Finds the observer gain $L = P C^\top V^{-1}$ by maximising the Kalman covariance $\Sigma$ via a semidefinite programme.

### Mathematical formulation

Let $F(P) = A P + P A^\top + W - P C^\top V^{-1} C P$ be the Riccati right-hand side.
The Kalman covariance $\Sigma$ satisfies $\dot\Sigma = F(\Sigma)$.
Any $P$ with $\dot P \leq F(P)$ (**subsolution**) stays below $\Sigma$ by comparison: $P(t) \leq \Sigma(t)$.
The maximum subsolution is $\Sigma$ itself, so

$$\max_{\mathcal{P} \geq 0}\;\mathrm{tr}(\mathcal{P}_0)$$
$$\text{s.t.}\quad
\begin{bmatrix}
\mathcal{A}\mathcal{P} + \mathcal{P}\mathcal{A}^H - \dot{\mathcal{P}} + \mathcal{W} & \mathcal{P}\mathcal{C}^H \\\\
\mathcal{C}\mathcal{P} & \mathcal{V}
\end{bmatrix}\!\geq 0$$

The Schur complement of this LMI is $\dot P \leq F(P)$, the subsolution condition.
Its maximum is $P = \Sigma$.
The observer gain follows as $L = P C^\top V^{-1}$.

> **Sign note.** Negating the (1,1) block gives a *supersolution* condition $\dot P \geq F(P) + 2PC^\top V^{-1}CP$, which has no feasible $P$ (the Kalman covariance does not satisfy it). Using the positive sign with *minimise* instead of *maximise* also fails: $P = 0$ ($L = 0$) achieves cost zero and is always feasible.

### Template

```matlab
% Note: a finite section T_tb(M,h) >= 0 is a necessary condition only; it does
% not imply M(t) >= 0 for all t (TBLMI paper, corrected, Sec. V-A). For an exact
% certificate impose M.gramConstraint(margin) on the symbols instead, as in
% templates/Optimal-Control/periodic_riccati_lmi.m.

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
P  = PhasorArray.ndsdpvar(nx, nx, hP);

PT = P.T_tb(h);
N  = N_tb(nx, h, T);

%% 2. Periodic Riccati LMI for observer (subsolution from below)
% The Kalman covariance Sigma satisfies dSigma/dt = F(Sigma) where
%   F(P) = A P + P A' + W - P C' V^-1 C P.
%
% Any P satisfying the SUBSOLUTION condition dP/dt <= F(P) is a lower bound
% on the covariance (P(t) <= Sigma(t) by comparison).  The MAXIMUM P in the
% feasible set equals Sigma itself.
%
% Schur form of dP/dt <= F(P):
%   [A P + P A' + W - dP/dt,  P C']  >= 0
%   [         C P           ,   V  ]
%
% Objective: MAXIMIZE trace(P_0), i.e., minimize -trace(P_0).

AP   = T_tb((A * P + P * A'), h);
Pdot = N * PT - PT * N;              % T(dP/dt) = N*T(P) - T(P)*N
PC   = T_tb((P * C'), h);
WT   = W.T_tb(h);
VT   = V.T_tb(h);

LMI_tb = [AP - Pdot + WT,  PC;
          PC',              VT];
LMI_tb = 0.5 * (LMI_tb + LMI_tb'); % Enforce exact symmetry numerically

F = [ PT >= 0 ];
F = [ F, LMI_tb >= 0 ];

%% 4. Solve
% Maximize Trace(P_0) — the maximum subsolution is P = Sigma (Kalman covariance).
obj = -trace(P{:,:,0});
sol = optimize(F, obj, sdpsettings('solver', 'mosek', 'verbose', 1));

%% 5. Extract observer gain: L = P C' V⁻¹
if sol.problem == 0
    PP = PhasorArray(value(P.value));
    
    % Gain calculation (V should be invertible)
    L  = (PP * C.') / V;
    L = L.reduce('reduceMethod', 'relative', 'reduceThreshold', 1e-4);

    % obj is -trace(P_0) because the solver minimises; report the trace itself.
    fprintf('Observer covariance (trace P_0): %.6f\n', -value(obj));
    figure('Name','h2_observer_lmi — Observer gain'); stem(L); sgtitle('Observer gain L(\theta)');
    figure('Name','h2_observer_lmi — Observer eigenvalues'); plot(HmqNEig(A - L*C, h, T), 'o'); title('H₂-optimal observer eig');
    figure('Name','h2_observer_lmi — Error dynamics'); lsim(A - L*C, 4, [], T); title('Observer error dynamics');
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
| §2bis `KalHarmonicKleinGen` | Dual Newton-Kleinman | $Y, L$ (numeric) | One-call Kalman, incl. descriptor $E(t)$ |
| §3 H₂ observer | Dual H₂ LMI | $\mathcal{P}$ (YALMIP) | Optimal noise rejection |

> [!TIP]
> **Duality rule of thumb (LTP):** take any control template from the [Optimal Control](Templates-Optimal-Control) page and apply the substitutions $A \to A^\top$, $B \to C^\top$, $Q_\text{state} \to W_\text{process}$, $R_\text{control} \to V_\text{measurement}$ **and** `direction='forward'` to get the corresponding observer; the sign flip of $\mathcal{N}$ carries the time reversal of the LTP duality (see §2). For Riccati-based designs, `KalHarmonicKleinGen` packages the whole mapping, mass matrix included.

---

[Back to Templates](Templates)
