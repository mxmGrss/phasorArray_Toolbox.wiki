# Diagnostics & Visualization

Tools for inspecting, analyzing, and visualizing `PhasorArray` objects — energy decomposition, property checks, time-domain plots, and harmonic stem plots.

---

## 1. Energy Analysis

Energy metrics quantify the "size" of a periodic matrix in terms of its Fourier coefficients. All energy functions return scalar values (or matrices for `pageEnergy`).

### Parseval energy (Frobenius)

The total energy is defined via Parseval's theorem:
$$E = \sum_{k=-h}^{h} \|A_k\|_F^2$$

| Method | Returns |
|:---|:---|
| `energy(A)` | Total energy $\sum_k \|A_k\|_F^2$ |
| `DCenergy(A)` | DC energy $\|A_0\|_F^2$ |
| `ACenergy(A)` | AC energy $\sum_{k \neq 0} \|A_k\|_F^2$ |
| `realEnergy(A)` | Energy of $\mathrm{Re}(A(t))$ — see [mreal/mimag distinction](#mreal-mimag-and-mconj) below |
| `imagEnergy(A)` | Energy of $\mathrm{Im}(A(t))$ — see [mreal/mimag distinction](#mreal-mimag-and-mconj) below |
| `pageEnergy(A)` | Per-harmonic energy: a vector $[\|A_{-h}\|_F^2, \ldots, \|A_h\|_F^2]$ |

> [!WARNING]
> `realEnergy` and `imagEnergy` compute the energy of the **time-domain** real/imaginary parts $\mathrm{Re}(A(t))$ and $\mathrm{Im}(A(t))$, **not** the real/imaginary parts of individual phasor coefficients $A_k$. This distinction matters when $A(t)$ is complex-valued.

```matlab
% Spectral decay of a real-valued signal
h_spec = 15;
A_pos = (rand(1, 1, h_spec+1) + 1i*rand(1, 1, h_spec+1)) .* exp(-0.3*(0:h_spec));
pA_spec = PhasorArray(A_pos(1,1,1), A_pos(1,1,2:end), 'isreal', true);

E_total = energy(pA_spec);
E_dc    = DCenergy(pA_spec);
E_ac    = ACenergy(pA_spec);
E_page  = pageEnergy(pA_spec);   % 1×(2h+1) vector

% Verify Parseval: E_total ≈ E_dc + E_ac
fprintf('Total: %.4f, DC: %.4f, AC: %.4f\n', E_total, E_dc, E_ac);
```

### Use cases & Quantitative Diagnostics

- **Harmonic truncation validation**: compare `ACenergy` before and after `reduce`/`trunc` to quantify the information loss. A typical threshold for negligible loss is less than 0.1% of the total energy.
- **Spectral decay**: inspect `pageEnergy` to see how fast harmonics decay. This directly informs the choice of truncation order $h$ — keep enough harmonics to capture the dynamics, but no more.

![Normalised Energy per Harmonic](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/spectral_decay.svg?raw=true)

- **Real-valuedness check**: if `imagEnergy(A) / energy(A) < 1e-12`, the signal is effectively real-valued in time, allowing the use of **`isreal`** optimizations.

### `mreal`, `mimag`, and `mconj`

These methods decompose the **time-domain** matrix $A(t) = R(t) + jI(t)$ where $R(t)$ and $I(t)$ are both real-valued matrices:

| Method | Returns | Meaning |
|:---|:---|:---|
| `mreal(A)` | PhasorArray of $R(t)$ | $R(t) = \mathrm{Re}(A(t))$ |
| `mimag(A)` | PhasorArray of $I(t)$ | $I(t) = \mathrm{Im}(A(t))$ |
| `mconj(A)` | PhasorArray of $\overline{A(t)}$ | $R(t) - jI(t)$ |

> [!IMPORTANT]
> **`mreal` ≠ `real` on phasors.** Calling `real()` on a phasor coefficient gives the real part of the complex number $A_k$. Calling `mreal(A)` extracts the phasors of the real-valued function $\mathrm{Re}(A(t))$ — these are generally still complex-valued coefficients.
>
> Example: if $A(t) = e^{j\omega t}$ (a single phasor with $A_1 = 1$), then `real(A_1) = 1`, but `mreal(A)` returns the phasors of $\cos(\omega t)$, i.e. $A_{-1} = \tfrac{1}{2}, A_1 = \tfrac{1}{2}$.

```matlab
A = PhasorArray.random(3, 3, 5);
R = mreal(A);     % PhasorArray representing Re(A(t))
I = mimag(A);     % PhasorArray representing Im(A(t))
C = mconj(A);     % PhasorArray representing conj(A(t)) = R - j*I

% Verify: A = mreal(A) + 1i * mimag(A)
% Verify: mconj(A) = mreal(A) - 1i * mimag(A)
```

---

## 2. Property Inspection

### Detailed info structure

```matlab
info = A.info;
% Returns a struct with fields:
%   .h              - harmonic order
%   .size           - [rows, cols, 2h+1]
%   .isreal         - true if A(-k) = conj(A(k))
%   .iscomplex      - true if significant imaginary content
%   .isSymmetric     - true if A(t)^T = A(t)
%   .isHermitian     - true if A(t)^H = A(t)
%   .isSquare        - true if rows == cols
%   .energy          - total energy
%   .pageEnergy      - per-harmonic energy
```

### Boolean checks

| Method | Checks |
|:---|:---|
| `isreal(A)` | Conjugate symmetry $A_{-k} = \overline{A_k}$ |
| `isimag(A)` | Purely imaginary |
| `iscomplex(A)` | Has significant imaginary components |
| `iszero(A)` | Numerically zero |
| `issymmetric(A)` | $A(t)^T = A(t)$ |
| `ishermitian(A)` | $A(t)^H = A(t)$ |
| `issquare(A)` | Square matrix |

### Tolerance checking

```matlab
tR = tolReal(A);    % smallest tol for which isreal(A, tol) is true
tZ = tolZero(A);    % smallest tol for which iszero(A, tol) is true
```

Useful to decide whether numerical noise breaks a property:

```matlab
if tolReal(A) < 1e-10
    A = mreal(A);   % safely force real
end
```

---

## 3. Time-Domain Visualization

### `plot(A, T)` — 2D time evolution

Evaluates $A(t)$ over one or more periods and plots each element $A_{ij}(t)$.

```matlab
Ar = PhasorArray.random(3, 3, 5, "time_structure", "cmplx");
plot(Ar, 2*pi);   % plots all 9 elements over one period T=2π
```

![Time-Domain Evaluation](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/time_domain_evaluation_Ar.svg?raw=true)

### `plot3D(A)` — 3D plot

Plots the evolution in a Real–Imaginary–Time space. Useful for visualizing complex-valued signals.

![3D Time-Domain Evaluation](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/time_domain3D_evaluation_Ar.svg?raw=true)

```matlab
Ar = PhasorArray.random(3, 3, 5, "time_structure", "cmplx");
plot3D(Ar, 2*pi);
```

### `plotConvergence(residual)` — solver diagnostics

Displays the convergence history of the adaptive harmonic solver. It provides three panels:
1. **Residual Evolution**: $\log_{10}$ of the relative residual vs harmonic order $h$.
2. **Algebraic Slope**: Local slope $s_{alg}$ (should be constant if logic is algebraic).
3. **Exponential Slope**: Local decay rate $s_{exp}$ (linear on log scale).

```matlab
[X, r] = A \ B;
plotConvergence(r); % or call it via mldivide option: A.mlHmcDivide(B, 'plotConvergence', true)
```

### `mplot(A1, A2, ...)` — multi-array overlay

`mplot` is the multi-array companion to `plot`. It overlays several `PhasorArray` objects on the same axes and supports an **inline linestyle syntax** for compact per-object formatting.

**Normal syntax** (all `PhasorArray`, cycles through default styles):
```matlab
mplot(A1, A2, A3)                         % all solid '-', colour auto-cycles
mplot(A1, A2, 'T', 2*pi, 'linestyle', {'--',':'})
```

**Inline syntax** (even count — alternating PhasorArray / linestyle string):
```matlab
mplot(A1, '--', A2, ':')                  % explicit per-object linestyles
mplot(A1, '-.b')                          % single object, compact override
```

> [!NOTE]
> Specifying both inline styles **and** the `'linestyle'` name-value argument raises a warning; inline takes precedence.

All name-value arguments of `plot` are forwarded:

| Argument | Default | Description |
|:---|:---|:---|
| `T` | `1` | Period |
| `t` | `[]` | Time grid (auto if empty) |
| `linestyle` | `{'-'}` | Cell array of linestyles, cycled |
| `explosed` | `true` | One subplot per element |
| `hold` | `false` | Hold current axes |
| `DispReal` / `DispImag` | auto | Selectively show real/imag parts |
| `title`, `grid`, `GlobalYLim`, `linkaxes`, … | — | Forwarded to `plot` |

```matlab
A1 = PhasorArray.random(2, 2, 5);
A2 = 0.5 * A1;

% Overlay with inline styles
mplot(A1, '-', A2, '--', 'T', 2*pi);

% Single object, compact
mplot(A1, '-.b', 'T', 2*pi);
```

---

## 4. Harmonic-Domain Visualization

### `stem(A)` — 2D harmonic stem plot

Displays the magnitude of each harmonic coefficient $|A_k|$ as a stem plot. Accepts multiple `PhasorArray` objects and an **inline marker syntax** identical to `mplot`.

**Normal syntax**:
```matlab
A = PhasorArray.random(2, 2, 5);
stem(A);              % default markers cycle automatically
stem(A1, A2, A3);     % three spectra, three distinct markers
```

**Inline marker syntax** (even count — alternating PhasorArray / marker string):
```matlab
stem(A1, 'o', A2, '*', A3, 'square');   % explicit per-object markers
stem(A1, 'diamond');                    % single object, compact
```

> [!NOTE]
> Specifying both inline markers **and** the `'marker'` name-value argument raises a warning; inline takes precedence.

| Argument | Default | Description |
|:---|:---|:---|
| `scale` | `'log'` | `'log'` or `'linear'` |
| `display` | `'abs'` | `'abs'`, `'real'`, `'imag'`, `'both'` |
| `marker` | auto | Cell array of marker strings |
| `side` | `'oneSided'` | `'oneSided'` or `'both'` |
| `explosed` | `true` | One subplot per element |

![Harmonic Stem Plot](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/harmonic_spectrum_stem_Ar.svg?raw=true)

### `stem3(A)` — 3D harmonic stem

Adds a dimension (e.g. element index) to the stem plot.

```matlab
stem3(A);
```

![3D Harmonic Stem Plot](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/harmonic_spectrum_stem3_Ar.svg?raw=true)

### `barsurf(A)` — 3D bar surface plot

A surface plot of $|A_{ij,k}|$ where the axes are (row index or column index) × (harmonic order), and the height is the magnitude. This is the clearest way to see the "shape" of a periodic matrix and how energy is distributed across harmonics.

```matlab
% Bar surface plot of a random 3x3 PhasorArray
Ar = PhasorArray.random(3, 3, 5, "time_structure", "cmplx");
barsurf(Ar);
```

![Bar Surface Magnitude Map](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/phasorArray_barsurf.svg?raw=true)

---

## 5. Pointwise Evaluation

### `evalTime(A, T, t)` — evaluate at time points

Returns a 3D array $A(t_1), A(t_2), \ldots$ stacked along the third dimension.

```matlab
A = PhasorArray.random(3, 3, 5);
t = linspace(0, 2*pi, 100);
At = evalTime(A, 2*pi, t);   % 3×3×100 array
```

### `evalp(A, angle)` — evaluate at phase angle

Evaluates $A(\theta)$ where $\theta$ is the phase (equivalent to `evalTime` with $T = 2\pi$).

```matlab
A0 = evalp(A, 0);         % A at phase 0
Api = evalp(A, pi);        % A at phase π
```

---

## Quick Reference

| Goal | Method | Returns |
|:---|:---|:---|
| Total energy | `energy(A)` | scalar |
| DC energy | `DCenergy(A)` | scalar |
| AC energy | `ACenergy(A)` | scalar |
| Per-harmonic energy | `pageEnergy(A)` | vector |
| Is real-valued? | `isreal(A)` | logical |
| Tolerance for real | `tolReal(A)` | scalar |
| Property summary | `A.info` | struct |
| Time-domain plot | `plot(A, T)` | figure |
| 3D plot | `plot3D(A)` | figure |
| Harmonic stem | `stem(A)` | figure |
| 3D stem | `stem3(A)` | figure |
| Bar surface | `barsurf(A)` | figure |
| Evaluate at time | `evalTime(A, T, t)` | 3D array |
| Evaluate at phase | `evalp(A, θ)` | matrix |
