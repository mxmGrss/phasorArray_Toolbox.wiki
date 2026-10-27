# Worked examples: periodic analysis and control

These examples explain the problem, the toolbox calls and the expected results on this page. The articles are cited for the underlying methods and the origin of the benchmarks. Start with [Getting Started](Getting-Started) for the basic PhasorArray representation.

Follow the [installation instructions](Installation), then run a linked script from the toolbox root, for example `run('Exemples/Papers/vernerey_lqr.m')`. The listings below show the script contents. Save copied listings in `Exemples/Papers/` so MATLAB can resolve their shared private helpers.

Validated with MATLAB R2025b on 27 October 2026 using toolbox commit [`e0b19e6`](https://github.com/mxmGrss/phasorArray_Toolbox/commit/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0). The MATLAB source links below identify that exact version.

The [example guide](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e9918a7bd49277c0822d8ac6ec4479b8b5f2ae14/Exemples/Papers/README.md) also lists dependencies, numerical checks and reproduction limits. The shared [plant coefficients](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/private/riedingerVernereyPlant.m) and [rectifier equilibrium objective](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/private/blinRectifierResidual.m) must be available with the scripts.

Gram certificates concern the explicitly band-limited model and are checked after optimization. The Automatica example covers model construction only. The reproduction notes specify the scope and limitations of each example.

The [ECC API adaptation](Examples) remains separate; the three-phase [AC/DC template](Templates-ACDC-Converter-Example) is not the single-phase Blin example.

## Solve a periodic Lyapunov equation

For the scalar system `dx/dt = a(t)x`, take `a(t) = -1-cos(t)+2*sin(t)+cos(2*t)` and `T=2*pi`. Find periodic P satisfying

$$\dot P(t)+2a(t)P(t)+1=0.$$

`lyap` computes a least-squares approximation at each harmonic order. The script reports the residual of the full equation, including coefficients outside the solve window. The last residual should be about `1.18e-11` at order 24. This example needs only MATLAB and the toolbox. Scientific background: [1](#references-and-correspondence-with-the-articles).

[MATLAB source](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/riedinger_lyapunov.m)

```matlab
% Riedinger-Daafouz, Lyapunov/Riccati, corrected formulation, Sec.5.3.
% No workspace inputs. Outputs: P, full residuals matching Table 1.
%[text] # Riedinger: scalar least-squares Lyapunov
clear;
T = 2*pi; orders = [2 4 6 8 10 12 14 16 18 20 24];
A = -1-PhasorArray.cos()+2*PhasorArray.sin()+PhasorArray.cos(0,2);
residualNorm = zeros(size(orders));
for j = 1:numel(orders)
    P = lyap(A,1,T=T,h=orders(j),autoUpdateh=false);
    residualNorm(j) = sqrt(energy(P.d(T)+A'*P+P*A+1));
end
disp(table(orders.',residualNorm.','VariableNames',{'h','FullResidual'}))
assert(residualNorm(end)<1e-9,'Paper:Lyapunov','Full residual exceeds tolerance.');
%[appendix]{"version":"1.0"}
```

## Shared two-state model

The Riccati, pole-placement and Gram examples use `dx/dt = A(t)x + B(t)u`, with two states, one input and period `T = 1`. The helper `riedingerVernereyPlant(p,3,tau)` constructs the following finite Fourier model; all its data are included in the toolbox:

$$
A(t)=A_0+\sum_{k=1}^{p}\left(A_k e^{jk\omega t}+\overline{A_k}e^{-jk\omega t}\right),
\qquad A_0=\begin{bmatrix}1&2\\-1&1\end{bmatrix},\qquad \omega=2\pi/T.
$$

For positive `k`, with `o_k = 1` for odd `k` and zero otherwise, the entries of `A_k` are:

| Entry | Fourier coefficient |
|---|---|
| (1,1) | `-2i*o_k/(pi*k)` |
| (1,2) | `8*tau*o_k/(pi*k)^2` |
| (2,1) | `(-1)^k/(1i*pi*k)` |
| (2,2) | `1i` at k=1, `1+1i` at k=3, `1` at k=5, zero otherwise |

The input matrix is `B(t) = [1 + 2*cos(2*omega*t) + 4*sin(3*omega*t); 0]`. Riccati and Gram use `p=15, tau=1`; placement uses `p=20, tau=0.5`. No phase offset is added to entry (2,1).

`p` fixes the plant degree; `h` or `q` fixes the degree of the unknown solution. Increasing the solution degree leaves the plant unchanged. `T` is the time period; phase evaluation uses `theta = 2*pi*t/T`. The certificates below concern this finite polynomial plant.

## Compute and certify a periodic LQR gain

Use the shared plant with `Q=diag(1,10000)` and `R=1` in the cost integral of `x'*Q*x + u'*R*u`. The Riccati equation is

$$\dot P+A^\top P+PA-PBR^{-1}B^\top P+Q=0,\qquad u=-Kx,\quad K=R^{-1}B^\top P.$$

`hare` computes the candidate at degree 120. `certifyHare` independently checks the closed-loop stability and an error bound in scaled coordinates `z=diag(1,64)*x`; the returned P and K are in the original coordinates. Expect mean trace `1595.6055`, `certificate.accepted=true` and a bound near `8.50e-6`. Control System Toolbox may be used for gain initialization. Scientific background: [1](#references-and-correspondence-with-the-articles).

[MATLAB source](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/riedinger_riccati.m)

```matlab
% Riedinger-Daafouz, Lyapunov/Riccati, corrected formulation, Sec.7, Eq.35 and Table 2.
% No workspace inputs. Outputs: K (u=-K*x), P, info, certificate.
%[text] # Riedinger: least-squares Riccati and independent certificate
clear;
p = 15; hG = 120; D = diag([1 64]);
[A,B,T] = riedingerVernereyPlant(p,3);
Q = PhasorArray(diag([1 1e4])); R = 1;
[K,P,info] = hare(A,B,Q,R,T=T,h=hG,autoUpdateh=false,thresholdResidual=1e-12);
certificate = certifyHare(D*A/D,D*B,D'\Q/D,R,D'\P/D,T=T,h=2*hG+30);
assert(certificate.accepted,'Paper:Riccati','Certificate rejected: %s',certificate.status);
disp(struct('h',info.h,'meanTrace',real(trace(phas(P,0))),'certificate',certificate))
% Bounds concern p=15 in coordinates z=D*x, not the original infinite series.
%[appendix]{"version":"1.0"}
```

## Assign closed-loop Floquet exponents

Use the shared plant with `p=20, tau=0.5`. The Floquet decomposition expresses `x=V(t)z` with constant dynamics `dz/dt=J*z`. The script chooses the target matrix `Lambda=-J'-I` and `G=B'/V'`, then solves

$$\dot P-AP+P\Lambda+BG=0,\qquad K=GP^{-1},\qquad u=-Kx.$$

`place` refines the solve order and checks invertibility of the coordinate change. Compare the exponents of `A-B*K` with `eig(Lambda)`: they should be approximately `-1.99993 ± 1.64821i`, with target error below `1e-3`. Symbolic Math Toolbox is required by `FloquetDec`. Scientific background: [2](#references-and-correspondence-with-the-articles).

[MATLAB source](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/riedinger_pole_placement.m)

```matlab
% Riedinger-Daafouz, Harmonic Pole Placement, corrected formulation, Sec.IV-A, Eq.21.
% Requires Symbolic Math Toolbox (FloquetDec). Outputs: K, P, info, poles.
%[text] # Riedinger: harmonic pole placement
clear;
[A,B,T] = riedingerVernereyPlant(20,3,0.5);
[V,J] = FloquetDec(A,T,FixedStepTransPow=12,FixedStepInitProbPow=12);
V = trunc(PhasorArray(V),40); % explicit Floquet approximation order
G = B'/V'; Lambda = -J'-eye(2);
[K,P,res,info] = place(A,B,Lambda,G=G,T=T,hLyap=20,maxh=200,thresholdResidual=1e-8);
poles = HmqNEig(A-B*K,80,T,'fundamental');
[~,ip] = sort(imag(poles)); target = eig(Lambda); [~,it] = sort(imag(target));
poleError = max(abs(poles(ip)-target(it)));
assert(info.resrelnorm<1e-8 && poleError<1e-3,'Paper:Placement','Placement check failed.');
disp(struct('poles',poles,'poleError',poleError))
%[appendix]{"version":"1.0"}
```

## Formulate a Riccati inequality with real Gram constraints

Use the shared plant and the same LQR weights as above. Choose a real symmetric polynomial P of degree 40, maximize its average trace, and impose positivity of P and of

$$M(t)=\begin{bmatrix}\dot P+A^\top P+PA+Q&PB\\B^\top P&R\end{bmatrix}.$$

`gramConstraint` turns these continuous-symbol inequalities into a finite SDP. After optimization, `checkGramCertificate` validates the numerical result for each inequality. Expect two accepted certificates and mean trace about `1590.9614`. The checks certify the displayed inequalities; they do not assert that the finite-degree candidate equals the optimal Riccati solution. The state scaling `diag(1,100)` improves conditioning, and K is returned for `u=-Kx` in the original coordinates. Requires YALMIP and MOSEK. Scientific background: [3](#references-and-correspondence-with-the-articles).

[MATLAB source](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/vernerey_lqr.m)

```matlab
% Vernerey-Riedinger-Daafouz, TBLMI, corrected formulation, Sec.VI-A, LMI1 Eq.44.
% Requires YALMIP/MOSEK. Outputs: P, K (u=-K*x), certificates, meanTrace.
%[text] # Vernerey: direct-P LQR with real Gram constraints
clear;
p = 15; q = 40; margin = 1e-4; D = diag([1 100]);
[A,B,T] = riedingerVernereyPlant(p,3); A = D*A/D; B = D*B;
Q = PhasorArray(D'\diag([1 1e4])/D); R = 1;
P = PhasorArray.ndsdpvar(2,2,q);
M = [P.d(T)+A'*P+P*A+Q, P*B; B'*P, R];
[F1,G1,c1] = M.gramConstraint(margin,"real");
[F2,G2,c2] = P.gramConstraint(margin,"real");
sol = optimize([F1,F2],-trace(D'*phas(P,0)*D)/1e4,sdpsettings('solver','mosek','verbose',0,'dualize',1));
assert(sol.problem==0,'Paper:LQR','SDP failed: %s',sol.info);
certificates = [sdpval(M).checkGramCertificate(margin,value(G1),c1), sdpval(P).checkGramCertificate(margin,value(G2),c2)];
assert(all([certificates.accepted]),'Paper:LQR','Gram validation failed; increase margin.');
P = D'*sdpval(P)*D; [~,B] = riedingerVernereyPlant(p,3); K = B'*P;
meanTrace = real(trace(phas(P,0))); disp(struct('q',q,'meanTrace',meanTrace,'lowerBounds',[certificates.lower]))
% q=40 is a short design case, not the q=200 row of Table I.
%[appendix]{"version":"1.0"}
```

## Bound disturbance amplification with H-infinity control

Extend the shared plant to `dx/dt=A(t)x+B(t)u+w`, with two disturbance inputs and performance output `z=[x(1);100*x(2);u]`. Seek feedback `u=K(t)x` whose induced L2 gain from w to z is bounded by `gamma=24.922`.

The SDP uses a positive polynomial P and the variable Y=KP, both of degree 20, with state scaling `diag(1,10)`. The block inequality is written explicitly in the listing. Both numerical Gram checks must be accepted; their lower bounds should be near `9.96e-4` and `1.00e-3`. The returned `K(theta)` evaluates the rational gain at a scalar phase `theta=2*pi*t/T` in the original state coordinates. Requires YALMIP and MOSEK. Scientific background: [3](#references-and-correspondence-with-the-articles).

[MATLAB source](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/vernerey_hinf.m)

```matlab
% Corrected TBLMI paper, Sec.VI-B, Eq.30: suboptimal gamma=24.922.
% Requires YALMIP/MOSEK. Outputs: P, Y, K (u=K*x), certificates.
%[text] # Vernerey: H-infinity synthesis with real Gram constraints
clear;
p = 15; q = 20; gamma = 24.922; margin = 1e-3; D = diag([1 10]);
[A,B,T] = riedingerVernereyPlant(p,3); A = D*A/D; B = D*B;
Bw = PhasorArray(D); Cz = PhasorArray([1 0;0 100;0 0]/D); Dzu = PhasorArray([0;0;1]);
P = PhasorArray.ndsdpvar(2,2,q); Y = PhasorArray.ndsdpvar(1,2,q,'symmetry','real');
L = A*P+P*A'-P.d(T)+B*Y+Y'*B'; H = Cz*P+Dzu*Y;
M = -[L,Bw,H'; Bw',-gamma*eye(2),zeros(2,3); H,zeros(3,2),-gamma*eye(3)];
[F1,G1,c1] = M.gramConstraint(margin,"real"); [F2,G2,c2] = P.gramConstraint(margin,"real");
sol = optimize([F1,F2],-trace(D\phas(P,0)/D'),sdpsettings('solver','mosek','verbose',0,'dualize',1));
assert(sol.problem==0,'Paper:Hinf','SDP failed: %s',sol.info);
certificates = [sdpval(M).checkGramCertificate(margin,value(G1),c1), sdpval(P).checkGramCertificate(margin,value(G2),c2)];
assert(all([certificates.accepted]),'Paper:Hinf','Gram validation failed; increase margin.');
P = sdpval(P); Y = sdpval(Y);
K = @(theta) evalp(Y,theta)/evalp(P,theta)*D; % exact rational gain, u=K(theta)*x
disp(struct('gamma',gamma,'lowerBounds',[certificates.lower],'gainAtZero',K(0)))
% Short case q=20; the article uses q=60. No claim for infinite-series A.
%[appendix]{"version":"1.0"}
```

## Find a rectifier operating point and simulate startup

The states are the AC inductor current i (A) and DC voltage v (V). The modulation s is limited to [-1,1]. With `R=1e-3 ohm`, `L=1e-3 H`, `C=4e-3 F`, `RL=10 ohm` and a 100 V, 50 Hz source,

$$L\dot i=-Ri-sv+100\sin(2\pi50t),\qquad C\dot v=si-v/R_L.$$

The supplied helper fits a degree-5 periodic operating point with mean voltage 200 V, then the script solves a Lyapunov equation and simulates saturated feedback from zero current and voltage. Expect mean operating voltage `199.9998 V`, full operating-point residual about `0.0479`, and startup voltage about `198.026 V` at 0.2 s. The full residual exposes the operating-point truncation error. Requires Optimization Toolbox. Scientific background: [4](#references-and-correspondence-with-the-articles).

[MATLAB source](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/blin_rectifier.m)

```matlab
% Blin et al., corrected formulation, Sec.6.1-6.2, Eqs.49 and 35.
% Requires Optimization Toolbox. Outputs: xe, se, P and feedback law s(t,x).
%[text] # Blin: single-phase rectifier equilibrium and Lyapunov feedback
clear;
T = 1/50; gamma = 1e-4; h = 5;
c0 = [0;zeros(h,1);-0.25;zeros(h-1,1)];
[c,~,~,exitflag] = lsqnonlin(@blinRectifierResidual,c0,[],[],optimoptions('lsqnonlin','Display','off','MaxFunctionEvaluations',4000));
assert(exitflag>0,'Paper:Rectifier','Equilibrium optimization did not converge.');
[objectiveResidual,xe,se,Ae] = blinRectifierResidual(c);
[P,info] = lyap(Ae,diag([1 0.01]),T=T,h=20,autoUpdateh=true,maxh=100);
g = [0 -1e3;250 0];
feedback = @(t,x) min(1,max(-1,real(evalp(se,2*pi*t/T)-gamma*(g*x)'*evalp(P,2*pi*t/T)*(x-evalp(xe,2*pi*t/T)))));
[t,x] = ode15s(@(t,x) (diag([-1 -25])+feedback(t,x)*g)*x+[1e5*sin(2*pi*t/T);0],[0 0.2],[0;0],odeset('RelTol',1e-7,'AbsTol',1e-8));
equilibriumResidual = sqrt(energy(xe.d(T)-Ae*xe-[1e5*PhasorArray.sin();0]));
assert(info.resrelnorm<1e-6,'Paper:Rectifier','Lyapunov residual too large.');
disp(struct('meanVoltage',real(phas(xe{2,1},0)),'objective',norm(objectiveResidual)^2,'equilibriumResidual',equilibriumResidual,'lyapunovResidual',info.resrelnorm,'startupFinalVoltage',x(end,2)))
% h=5 square equilibrium reproduces the paper truncation; report its full residual.
%[appendix]{"version":"1.0"}
```

## Build a variable-speed PMSM model

The plant states are three phase currents and mechanical angular speed. The script specifies resistance, inductance, flux, inertia, friction and four pole pairs, then builds A(theta), Bu and the output maps. Mechanical phase satisfies `dtheta/dt=omega`, with `omega` between 10 and 200 rad/s.

Ten output integrators augment the four plant states to 14 states. `Cnegative` and `Cpositive` expose the two q-axis sign conventions; `Qfull` weights all augmented states and `Qintegrators` only the integrators. At each speed vertex, the harmonic state operator is the Toeplitz matrix of the augmented symbol minus `omega*N`, where N uses a `2*pi` phase period. Inspect the matrices and the energy-balance assertion. Only MATLAB and the toolbox are required. This example stops at model construction; controller design is a separate step.

[MATLAB source](https://github.com/mxmGrss/phasorArray_Toolbox/blob/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0/Exemples/Papers/automatica_pmsm_model.m)

```matlab
% Variable-frequency PMSM: plant, output conventions and augmented vertices.
% No workspace inputs. Outputs: A, Bu, Cpositive, Cnegative, vertexPositive, vertexNegative.
%[text] # Variable-frequency PMSM model
clear;
r = 0.5; L = 1.5e-3; psi = 0.14; J = 0.03; Bf = 0.02; p = 4;
omega = [10 200]; % mechanical rad/s; phase theta is mechanical
phi = [PhasorArray.sin(0,p);PhasorArray.sin(-2*pi/3,p);PhasorArray.sin(2*pi/3,p)];
A = [-r/L*eye(3),psi*p/L*phi;-p*psi/J*phi',-Bf/J];
Bu = PhasorArray([eye(3)/L;zeros(1,3)]);
E = diag([L L L J]);
assert(sqrt(energy(E*A+A'*E+2*diag([r r r Bf])))<1e-12,'Paper:PMSM','Energy balance failed.');
Tp = PhasorArray.Park(0,p,false);
Cnegative = [zeros(1,3),1;Tp{1,:},0]; Cpositive = Cnegative;
for k = [0 2 6 8]
    if k==0, Tk = PhasorArray([2/3 -1/3 -1/3;0 1/sqrt(3) -1/sqrt(3)]); else, Tk = PhasorArray.Park(0,k,false); end
    Cnegative = [Cnegative;Tk,zeros(2,1)]; Cpositive = [Cpositive;diag([1 -1])*Tk,zeros(2,1)]; %#ok<AGROW> Four fixed harmonic blocks.
end
vertexNegative = cell(1,2); vertexPositive = cell(1,2);
for j = 1:2
    vertexNegative{j} = [A,zeros(4,10);omega(j)*Cnegative,zeros(10)];
    vertexPositive{j} = [A,zeros(4,10);omega(j)*Cpositive,zeros(10)];
end
Baug = [Bu;zeros(10,3)]; Qfull = eye(14); Qintegrators = diag([zeros(1,4),ones(1,10)]); R = 100*eye(3);
assert(isequal(size(A,[1 2]),[4 4]) && isequal(size(Cnegative,[1 2]),[10 4]),'Paper:PMSM','Unexpected dimensions.');
disp(struct('plantOrder',h(A),'outputOrder',h(Cnegative),'states',size(vertexNegative{1},1),'omegaMechanical',omega))
% At vertex omega(j): operator = T(vertex{j})-omega(j)*N, N uses period 2*pi.
% Model construction only; controller synthesis and closed-loop simulation are not included.
%[appendix]{"version":"1.0"}
```

## References and correspondence with the articles

The models, equations and expected outputs are specified above. These references give the derivations and broader numerical studies. Section and equation numbers below identify the corrected formulations used for these examples; numbering can differ between versions.

1. P. Riedinger and J. Daafouz, [Solving Infinite-Dimensional Harmonic Lyapunov and Riccati equations](https://arxiv.org/abs/2203.09774). Scalar Lyapunov: §5.3, Table 1; Riccati: §7, Eq.35, Table 2.
2. P. Riedinger and J. Daafouz, [Harmonic Pole Placement](https://arxiv.org/abs/2203.09140), §IV-A, Eq.21.
3. F. Vernerey, P. Riedinger and J. Daafouz, [A TBLMI Framework for Harmonic Robust Control](https://arxiv.org/abs/2311.05934). LQR: §VI-A, Eq.44; H-infinity: §VI-B, Eq.30.
4. Blin et al., *Necessary and Sufficient Conditions for Harmonic Control in Continuous Time*, IEEE TAC 67(8), 4013–4028, 2022; rectifier: §6.1–6.2.
