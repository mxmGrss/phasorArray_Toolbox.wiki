# Getting Started

Build a periodic signal, define a two-state system, then check its stability and simulate its response. Run the MATLAB blocks in order after following [Installation](Installation). This example needs only MATLAB and the toolbox.

## 1. Creating a Periodic Signal

Represent $s(t)=1+0.5\cos(2\pi t/T)$ with period $T=1$ second:

```matlab
T = 1;                              % period in seconds
s = 1 + 0.5 * PhasorArray.cos();     % constant + first harmonic
```

A PhasorArray stores Fourier coefficients as a function of phase. The period is supplied to time-dependent operations such as simulation and differentiation. Changing T changes how fast the signal repeats; it does not change its coefficients.

The equivalent coefficient construction is:

```matlab
sFromCoefficients = ScalarPhasorArray([0.25, 1, 0.25]);
% Coefficients at harmonics -1, 0, +1; cos(theta) contributes 1/2 at ±1.
```

## 2. Basic Arithmetic

Multiplication combines harmonics by convolution. Inversion computes a Fourier approximation of the reciprocal periodic signal.

```matlab
sSquared = s^2;
sInverse = inv(s);                   % safe here: s(t) stays between 0.5 and 1.5
meanValue = phas(s, 0);              % zero-frequency coefficient: 1
fprintf('Mean of s(t): %.1f\n', meanValue);
```

## 3. Defining a Periodic System

Consider $\dot x(t)=A(t)x(t)$, with

$$
A(t)=\begin{bmatrix}-1&1\\-1&-2\end{bmatrix}
+0.2\cos(2\pi t/T)\begin{bmatrix}0&1\\1&0\end{bmatrix}.
$$

The constant matrix defines the baseline dynamics. The modulation amplitude is 0.2; T sets its period independently.

```matlab
A0 = [-1 1; -1 -2];
A1 = 0.2 * [0 1; 1 0];
A = PhasorArray(A0) + A1 * PhasorArray.cos();
```

Here `A1` is the cosine amplitude. In the Fourier representation, each of the coefficients at harmonics -1 and +1 is `A1/2`.

## 4. Stability Analysis (Floquet)

The real parts of the Floquet exponents describe exponential growth or decay. Compute their numerical approximations with harmonic order 10 and the same period T:

```matlab
exponents = HmqNEig(A, 10, T, 'fundamental');
disp('Floquet exponents:');
disp(exponents);
assert(all(real(exponents) < -1e-6), 'Expected negative real parts.');
```

The computed exponents are approximately `-1.5 ± 0.867i`, with negative real parts. This example also has a simple independent stability bound: the largest eigenvalue of `(A(t)+A(t)' )/2` is at most -0.8 for every t. Consequently, `norm(x(t)) <= exp(-0.8*t)*norm(x(0))`.

## 5. Simulating the State Trajectory

Start from `x(0)=[1;0]` and integrate the actual differential equation over five seconds:

```matlab
x0 = [1; 0];
[state, t] = initial(A, x0, T, 5, 'plot', false);

fig = figure;
plot(t, state.');
grid on;
xlabel('Time (s)'); ylabel('State');
legend('x_1', 'x_2', 'Location', 'best');
title('Free response of the periodic system');
fprintf('Final state norm: %.3e\n', norm(state(:,end)));
```

`state` has one row per state and one column per time instant. Both components tend to zero. The final state norm is approximately `7.84e-4`, compared with the initial norm of 1. The matrix A(t) remains periodic while the state trajectory decays.

![Decaying state trajectory](https://raw.githubusercontent.com/wiki/mxmGrss/phasorArray_Toolbox/images/getting-started-response.png)

## Next Steps

- [Simulation Guide](Simulation-Guide): forced responses and periodic state-space models.
- [Worked Control Examples](Paper-Examples): Lyapunov, Riccati, pole placement and Gram constraints.
- [Theory](Theory): harmonic operators and conventions.
- [PhasorArray API](PhasorArray-Class): class methods and indexing.
