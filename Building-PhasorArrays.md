# Building & Assembling PhasorArrays

This page covers all the ways to **construct**, **concatenate**, **index**, and **assemble** `PhasorArray` objects — from raw 3D arrays to three-phase signal generation.

---

## Table of Contents
1. [Core Concepts: Storage Layout](#1-core-concepts-storage-layout)
2. [The Main Constructor](#2-the-main-constructor)
3. [Static Creation Methods](#3-static-creation-methods)
4. [Scalar Signals: `ScalarPhasorArray` & `PhasorArray.scalar`](#4-scalar-signals)
5. [Trigonometric Generators: `cos`, `sin` & `PhaseShift`](#5-trigonometric-generators)
6. [Building Three-Phase Systems](#6-building-three-phase-systems)
7. [Construction from Data: Time Samples & Functions](#7-construction-from-data)
8. [Construction from Toeplitz / Fourier Matrices](#8-construction-from-toeplitz--fourier-matrices)
9. [Indexing: `()` vs `{}`](#9-indexing--vs-)
10. [Concatenation: `[A,B]`, `[A;B]`, `blkdiag(A,B)`](#10-concatenation)
11. [Quick Reference Table](#11-quick-reference-table)

---

## 1. Core Concepts: Storage Layout

A *periodic matrix* $A(t) = \sum_{k=-h}^{h} A_k  e^{jk\omega t}$ is stored internally as a 3D array `Phasor3D` of size `(n, m, 2h+1)`:

| Slice index (MATLAB) | Harmonic order |
|:---:|:---:|
| `1` | $-h$ |
| `h+1` | $0$ (DC) |
| `2h+1` | $+h$ |

> [!IMPORTANT]
> The third dimension **must always be odd**. The central slice is the DC component.

Example: Time-domain reconstruction of a square wave as $h$ increases.

```matlab
% build Ak as positive harmonics (index 1 = harmonic 1)
h = 40;
Ak = zeros(1, 1, h + 1);
for k = 1:2:h
    Ak(1, 1, k) = -2j / (pi*k);
end
pA = PhasorArray(0, Ak, 'isreal', true);
plot(pA, 2*pi); % Reconstructs and plots
```

![Phasor vs Time Reconstruction](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/reconstruction_h_comparison.svg?raw=true)

---

## 2. The Main Constructor

**Signature:** `pA = PhasorArray(A, [Name-Value options])`

### 2.1 From a full 3D array

The most direct way. Provide all $2h+1$ slices explicitly.

```matlab
% A 2x2 periodic matrix with h=2 harmonics → 2x2x5
A = randn(2, 2, 5);
pA = PhasorArray(A);
```

### 2.2 From positive phasors only (`isreal`)

When the time-domain matrix $A(t)$ is **real-valued**, phasors satisfy the conjugate symmetry $A_{-k} = \overline{A_k}$. You only need to supply the DC and positive-frequency coefficients.

**Single array (size `n×m×(h+1)`):**  
Slice 1 = DC, slices 2…h+1 = positive phasors.

```matlab
% h=3 → provide 4 slices: A0, A1, A2, A3
Apos = randn(2, 2, 4);   % slices: DC, +1, +2, +3
pA = PhasorArray(Apos, "isreal", true);
% Result: 2x2x7 (negative phasors filled by conjugation)
```

**Two separate arrays (A0 + Apos):**

```matlab
A0 = eye(3);                    % DC component
Ap = randn(3, 3, 2) + 1i*randn(3, 3, 2);  % +1 and +2
pA = PhasorArray(A0, Ap, "isreal", true);
% Result: 3x3x5
```

### 2.3 Zero-initialized PhasorArray

```matlab
pZ = PhasorArray(3, 4);   % 3x4x1 zero PhasorArray (h=0)
```

### 2.4 Copy constructor

```matlab
pB = PhasorArray(pA);      % deep copy of pA
```

### 2.5 From `sparsePhasorArray`

```matlab
pA = PhasorArray(spPA);    % converts via .toPhasorArray()
```

### 2.6 Auto-reduction of trailing zero harmonics

```matlab
A = zeros(2, 2, 9);  A(:,:,5) = eye(2);
pA = PhasorArray(A, "reduce", true);
% Strips outer zero-valued harmonic slices → 2x2x1
```

---

## 3. Static Creation Methods

### 3.1 Basic matrices

```matlab
Z = PhasorArray.zeros(3, 4);   % 3x4 zero PhasorArray (h=0)
O = PhasorArray.ones(2, 2);    % 2x2 all-ones (DC=1, h=0)
I = PhasorArray.eye(3);        % 3x3 identity (h=0)
I2 = PhasorArray.eye(3, 3, 2); % 3x3 identity replicated at every harmonic 0…2 → size 3x3x5
E = PhasorArray.empty;          % empty PhasorArray
```

### 3.2 Random PhasorArrays

```matlab
R = PhasorArray.random(3, 3, 5);
% 3x3 real-valued random periodic matrix, h=5 → size 3x3x11

R2 = PhasorArray.random(3, 3, 5, "symmetry", ["real" "symmetric"]);
% Real symmetric A(t)=A(t)^T

R3 = PhasorArray.random(3, 3, 5, "symmetry", "hermitian");
% Hermitian A(t)=A(t)^H
```

`"symmetry"` accepts any combination of the 14 names listed by `help phasorSymmetry` (default `"real"`; `[]` gives a full complex array). It constrains the structure, never the spectrum: for $A(t)$ positive definite use `PhasorArray.randomSPD`, for prescribed Floquet exponents `randomWithNPole` (§3.3).

### 3.3 Random with prescribed poles

Generates a random `PhasorArray` $A$ whose **poles** are the eigenvalues of the infinite-dimensional operator

$$\mathcal{T}_{\mathrm{tb}}(A) - \omega \mathcal{N}$$

where $` \mathcal{T}_{\mathrm{tb}}(A) `$ is the Toeplitz Block matrix associated with $A$ and $`\mathcal{N} = \mathrm{diag}(jk)_{k\in\mathbb{Z}}`$ is the shift matrix (harmonic derivative operator).

```matlab
A = PhasorArray.randomPhasorArrayWithPole(3, [-1 -2 -3], 2*pi);
% 3x3 PhasorArray with poles at -1, -2, -3 and ω = 2π
E = eig(A.T_tb(20) - N_tb(3, 20, "omega", 2*pi));
% E contains the approximate poles (truncation order 20)
```

### 3.4 Symbolic PhasorArrays

```matlab
As = PhasorArray.sym(2, 2, 3, "M");
% Creates symbolic variables: M__1__1_0, M__1__1_plus_1, M__1__1_minus_1, etc.

As = PhasorArray.sym(2, 2, 3, "M", "isreal", true);
% Real constraint: negative phasors = conj(positive phasors)
```

### 3.5 YALMIP sdpvar PhasorArrays

```matlab
P = PhasorArray.ndsdpvar(4, 4, 5);                        % real symmetric P(t), the default
K = PhasorArray.ndsdpvar(2, 4, 5, "symmetry", "real");    % real, no symmetry
% Creates sdpvar-based PhasorArrays suitable for LMI optimization;
% see Interfacing-with-YALMIP for the symmetry names.
```

---

## 4. Scalar Signals

For **scalar periodic signals** $a(t) = \sum_k a_k e^{jk\omega t}$, vectors are more natural than 3D arrays.

### 4.1 `ScalarPhasorArray` (standalone function)

Accepts a **vector** of coefficients $[a_{-h}, \ldots, a_0, \ldots, a_h]$ and reshapes it into a `1×1×(2h+1)` `PhasorArray`.

```matlab
% Signal: a(t) = 0.5 e^{-jωt} + 1 + 0.5 e^{jωt} = 1 + cos(ωt)
s = ScalarPhasorArray([0.5, 1, 0.5]);
% → 1x1x3 PhasorArray, h=1
```

**Two-argument form (DC + positive phasors, real assumed):**

```matlab
s = ScalarPhasorArray(1, [0.5+0.3i, 0.2]);
% DC=1, two positive phasors → negative phasors inferred by conjugation
% → 1x1x5 PhasorArray, h=2
```

### 4.2 `PhasorArray.scalar` (static method)

Equivalent to `ScalarPhasorArray`:

```matlab
s = PhasorArray.scalar([0.5, 1, 0.5]);   % same as above
s = PhasorArray.scalar(5);               % DC-only scalar signal
```

---

## 5. Trigonometric Generators

### 5.1 `PhasorArray.cos` and `PhasorArray.sin`

Build scalar phasor representations of cosine and sine waves.

```matlab
c = PhasorArray.cos();            % cos(ωt), h=1
c2 = PhasorArray.cos(pi/4, 2);   % cos(2ωt + π/4), h=2
s = PhasorArray.sin();            % sin(ωt), h=1
s2 = PhasorArray.sin(pi/6, 3);   % sin(3ωt + π/6), h=3
```

> [!NOTE]
> Internally, `PhasorArray.cos()` creates `PhasorArray.scalar([1/2, 0, ..., 0, 1/2])` then applies `PhaseShift`.  
> Similarly, `PhasorArray.sin()` creates `PhasorArray.scalar([-1/(2i), 0, ..., 0, 1/(2i)])` then applies `PhaseShift`.

### 5.2 `PhaseShift` — broadcasting via phase shift

`PhaseShift` applies a phase shift $A(t) \mapsto A(t + \phi/\omega)$ by multiplying each phasor $A_k$ by $e^{jk\phi}$.

**Scalar input (shift everything):**

```matlab
c = PhasorArray.cos();
c_shifted = c.PhaseShift(pi/3);   % cos(ωt + π/3)
```

**Vector input (broadcast to build vectors/matrices):**

The broadcasting rules are:
- **Scalar PhasorArray + matrix of angles** → matrix PhasorArray
- **Row PhasorArray + column of angles** → matrix PhasorArray (one shifted copy per row)
- **Column PhasorArray + row of angles** → matrix PhasorArray (one shifted copy per column)

```matlab
c = PhasorArray.cos();                          % 1x1 scalar
phi = [0, -2*pi/3, 2*pi/3];                    % three-phase shifts
v3ph = c.PhaseShift(phi);                        % 1x3 row PhasorArray
% v3ph represents [cos(ωt), cos(ωt - 2π/3), cos(ωt + 2π/3)]
```

---

## 6. Building Three-Phase Systems

### 6.1 Three-phase cosine BEMF vector

A common use case in electrical machines:

```matlab
c = PhasorArray.cos();
bemf = c.PhaseShift([0; -2*pi/3; 2*pi/3]);
% → 3x1 PhasorArray representing a balanced three-phase cosine
%   [cos(ωt); cos(ωt - 2π/3); cos(ωt + 2π/3)]
```

### 6.2 Built-in transformations

```matlab
T_conc = PhasorArray.Concordia();          % 3x3 Concordia (αβ0)
T_clark = PhasorArray.Clark();              % 3x3 Clarke
T_park = PhasorArray.Park();                % 3x3 Park (dq0), periodic
T_dq0  = PhasorArray.dq0();                % 3x3 dq0 (power-invariant)
R_dq0  = PhasorArray.Rotdq0();             % 3x3 rotation matrix
```

All accept optional `(dephase, order, include0)` arguments:

```matlab
T_park2 = PhasorArray.Park(pi/6, 2, false);
% Park transformation at harmonic order 2, phase shift π/6, no zero sequence (2x3)
```

---

## 7. Construction from Data

### 7.1 From sampled time data: `PhasorArray.time2Phasor`

Converts a 3D array `At(n, m, Nsamples)` representing $A(t_k)$ into a `PhasorArray` via FFT.

```matlab
Ts = 2*pi;
t = (0:255)*Ts/256;  % one period, without repeating its endpoint
At = reshape([sin(t); cos(t)], 1, 2, []); % 1x2xN, time along dimension 3

ph = PhasorArray.time2Phasor(At, 1, t, "truncIndex", 5);
% Truncates to h=5 harmonics
```

Options: `"truncIndex"`, `"real"` (default `true`), `"timeDim"` (default 3).

### 7.2 From a function handle: `PhasorArray.funcToPhasorArray`

```matlab
func = @(t) [sin(t); cos(2*t)];
T = 2*pi;
[ph, feval] = PhasorArray.funcToPhasorArray(func, T, 8);
% Uses 2^8=256 sample points, auto-reduce trailing harmonics
```

Options: `"reduce"` (default `true`), `"reduceTol"` (default `1e-15`).

The returned `feval` struct contains the time vector, evaluated data, and a plotting handle:

```matlab
feval.plot(4, 'both');   % Plot 4 periods, overlay PhasorArray reconstruction
```

### 7.3 From CQT objects

This optional adapter expects an existing **compact quasi-Toeplitz object** from an external CQT matrix library, with a `symbol` method. It does not accept the output of MATLAB Wavelet Toolbox's constant-Q transform `cqt`. The external library is not bundled.

Conversion signature (requires such an object `cqtA`):
```text
ph = PhasorArray.cqt2ScalarPhasor(cqtA, "isReal", true);
```

---

## 8. Construction from Toeplitz / Fourier Matrices

### 8.1 `PhasorArray.fromTBMatrix`

Reconstruct a `PhasorArray` from a Toeplitz Block (TB) matrix.

```matlab
M = PhasorArray.random(3, 4, 8);
TBM = M.TB(5);                          % Build TB matrix with truncation at h=5
M_reconstructed = PhasorArray.fromTBMatrix(TBM, 3, 'n1');
```

### 8.2 `PhasorArray.fromF_tb`

Reconstruct from the Fourier-TB vector representation.

```matlab
M = PhasorArray.random(3, 4, 8);
TF_M = M.F_tb(5);
M_r = PhasorArray.fromF_tb(TF_M, 3);   % or PhasorArray.fromF_tb(TF_M, "h", 5)
```

---

## 9. Indexing: `()` vs `{}`

The `PhasorArray` class overloads both parenthesis and brace indexing with **different semantics**.

### 9.1 Parenthesis `()` — Raw 3D access

Parenthesis indexing accesses the **underlying 3D array** `Phasor3D` directly. The third index is the **MATLAB slice index** (from `1` to `2h+1`), where slice `k` corresponds to harmonic order $k - (h+1)$.

```matlab
pA = PhasorArray(randn(3, 3, 5));    % h=2

pA(1, 2, :)      % → 1x1x5 raw array: all harmonics of element (1,2)
pA(1, 2, 3)       % → scalar: the DC coefficient of element (1,2) (slice 3 = harmonic 0)
pA(:, :, 1)       % → 3x3 matrix: the -2 harmonic slice
```

> [!WARNING]
> `pA(i,j,k)` returns the **raw underlying value** (not a `PhasorArray`). The third index is a MATLAB array index (1 to 2h+1), not a harmonic order.

### 9.2 Brace `{}` — Harmonic-aware access

Brace indexing provides a **higher-level interface** using harmonic ordering.

**Two indices `{i, j}`** — Extract a sub-PhasorArray:

```matlab
pA{1, 2}           % → scalar PhasorArray: element (1,2) with all harmonics
pA{1:2, :}          % → 2x3 PhasorArray: first two rows, all columns
pA{:}               % → vectorized PhasorArray (column vector)
```

**Three indices `{i, j, k}`** — Extract specific harmonic coefficients:

The third index uses **harmonic order** (not slice index). It can be any integer in $(-\infty, +\infty)$: if the requested harmonic is not stored (i.e. $|k| > h$), the coefficient is returned as **zero**.

```matlab
pA{1, 1, 0}         % → the DC (0-th harmonic) coefficient of element (1,1)
pA{1, 1, 1}         % → the +1 harmonic coefficient
pA{1, 1, -1}        % → the -1 harmonic coefficient
pA{:, :, 0}         % → 3x3 matrix of DC coefficients
pA{:, :, 0:2}       % → 3x3x3 array of harmonics 0, +1, +2
pA{:, :, :}         % → the full PhasorArray (equivalent to pA)
pA{1, 1, 100}       % → 0 (harmonic 100 is absent when h < 100)
```

> [!TIP]
> **Dynamic Resurrection:** Requesting `pA{i, j, k}` for a $k > h$ always returns 0 safely. However, *assigning* to `pA{i, j, k}` for $k > h$ (e.g., `pA{1, 1, 10} = val`) will **dynamically increase** the harmonic order of the entire `PhasorArray` to accommodate the new frequency, zero-padding all other elements. This behavior mirrors MATLAB's dynamic array resizing and is useful for iterative building.

### 9.3 Brace assignment `{} =`

Assignment through braces handles automatic **harmonic padding**:

```matlab
pA = PhasorArray.zeros(3, 3);   % h=0
pA{1, 1} = PhasorArray.cos();   % Assigns cos(ωt) to position (1,1)
% pA is automatically padded to h=1

pA{2, 2, 3} = 0.5;              % Assigns 0.5 to the +3 harmonic of element (2,2)
% pA is automatically padded to h=3
```

### 9.4 Summary table

| Syntax | Third index meaning | Returns | Auto-pad? |
|:---|:---|:---|:---:|
| `pA(i,j,k)` | MATLAB slice (1 to 2h+1) | raw value | No |
| `pA{i,j}` | — | sub-PhasorArray | — |
| `pA{i,j,k}` | harmonic order ($-h$ to $+h$) | coefficient value | On assign |
| `pA{:,:,:}` | all harmonics | PhasorArray | — |

---

## 10. Concatenation

### 10.1 Horizontal concatenation `[A, B]` → `horzcat`

Works exactly like MATLAB's `[A, B]`. If `A` and `B` have **different numbers of harmonics**, they are automatically **unified** (zero-padded) via `PhasorUnif`.

```matlab
A = PhasorArray.random(2, 2, 3);   % h=3
B = PhasorArray.random(2, 3, 5);   % h=5
C = [A, B];                         % → 2x5 PhasorArray, h=5
```

### 10.2 Vertical concatenation `[A; B]` → `vertcat`

Same automatic harmonic unification:

```matlab
A = PhasorArray.random(2, 3, 3);   % h=3
B = PhasorArray.random(4, 3, 7);   % h=7
C = [A; B];                         % → 6x3 PhasorArray, h=7
```

### 10.3 Block diagonal `blkdiag(A, B, ...)`

Builds a block-diagonal periodic matrix from arbitrary `PhasorArray` inputs. Harmonics are automatically unified.

```matlab
A = PhasorArray.random(2, 2, 3);   % 2x2, h=3
B = PhasorArray.random(3, 3, 5);   % 3x3, h=5
D = blkdiag(A, B);                  % → 5x5 PhasorArray, h=5
```

### 10.4 Generic `cat(dim, A, B, ...)`

```matlab
C = cat(1, A, B);    % equivalent to [A; B]
C = cat(2, A, B);    % equivalent to [A, B]
```

### 10.5 Mixing scalars, doubles, and PhasorArrays

MATLAB dispatches to `PhasorArray` methods whenever at least one argument is a `PhasorArray`. Scalars and 2D arrays are treated as DC-only PhasorArrays:

```matlab
c = PhasorArray.cos();          % 1x1 scalar PhasorArray, h=1
s = PhasorArray.sin();          % 1x1 scalar PhasorArray, h=1

M = [c, s; -s, c];             % 2x2 rotation matrix cos/sin, h=1

% Mix with constant DC-only elements:
P = [c, 0; 0, 1];              % the 0 and 1 are promoted to PhasorArray automatically
```

### 10.6 `repmat`

```matlab
A = PhasorArray.cos();
B = repmat(A, 3, 1);   % 3x1 column of cos(ωt)
```

---

## 10b. Changing the Frequency Base: `expandBase`, `squishBase`

These operations change the **fundamental frequency** $\omega_0$ of the PhasorArray, which is useful when combining signals whose periods are integer multiples of each other.

### `expandBase(A, m)` — lower the fundamental frequency

Inserts $m-1$ zero-valued phasors between each existing one, effectively mapping harmonics $k$ to harmonics $km$. The new fundamental frequency is $\omega_1 = \omega_0 / m$.

$$A(t) = \sum_k A_k e^{jk\omega_0 t} \quad \xrightarrow{\text{expandBase}(m)} \quad \sum_k A_k e^{jkm\omega_1 t}$$

The **signal itself is unchanged** — only its representation uses a finer harmonic grid.

```matlab
A = PhasorArray.random(3, 3, 5);  % h=5, base ω₀
B = expandBase(A, 3);              % h=15, base ω₀/3
% B represents the same signal, with zeros at non-multiple harmonics
```

### `squishBase(A, m)` — raise the fundamental frequency

Keeps only every $m$-th phasor, effectively mapping the fundamental frequency from $\omega_0$ to $m\omega_0$.

```matlab
A = PhasorArray.random(3, 3, 6);  % h=6, base ω₀
B = squishBase(A, 3);              % h=2, base 3ω₀
```

> [!WARNING]
> `squishBase` **discards** harmonics that are not multiples of $m$. If those harmonics are non-zero, the operation is **lossy** and a warning is issued. Always check that the discarded harmonics are negligible.

---

## 11. Quick Reference Table

| Goal | Method | Example |
|:---|:---|:---|
| Full 3D array | `PhasorArray(A)` | `PhasorArray(randn(3,3,5))` |
| Real-valued (pos. phasors only) | `PhasorArray(A, "isreal", true)` | `PhasorArray(randn(2,2,3), "isreal", true)` |
| Zero matrix | `PhasorArray(n,m)` or `.zeros(n,m)` | `PhasorArray(3,4)` |
| Identity | `PhasorArray.eye(n)` | `PhasorArray.eye(3)` |
| Random | `PhasorArray.random(n,m,h)` | `PhasorArray.random(3,3,5)` |
| Scalar signal from vector | `ScalarPhasorArray(v)` | `ScalarPhasorArray([.5 1 .5])` |
| Cosine | `PhasorArray.cos(φ, k)` | `PhasorArray.cos(0, 1)` |
| Sine | `PhasorArray.sin(φ, k)` | `PhasorArray.sin(pi/4, 2)` |
| Phase shift / broadcast | `.PhaseShift(angles)` | `c.PhaseShift([0 -2π/3 2π/3])` |
| From time data | `PhasorArray.time2Phasor(At)` | See §7.1 |
| From function | `PhasorArray.funcToPhasorArray(f,T)` | See §7.2 |
| From TB matrix | `PhasorArray.fromTBMatrix(TB, n)` | See §8.1 |
| Symbolic | `PhasorArray.sym(n,m,h,name)` | `PhasorArray.sym(2,2,3,"M")` |
| YALMIP sdpvar | `PhasorArray.ndsdpvar(n,m,h)` | See §3.5 |
| Horizontal concat | `[A, B]` | Auto-pad harmonics |
| Vertical concat | `[A; B]` | Auto-pad harmonics |
| Block diagonal | `blkdiag(A, B)` | Auto-pad harmonics |
| Lower freq. base | `expandBase(A, m)` | $\omega_0 \to \omega_0/m$ |
| Raise freq. base | `squishBase(A, m)` | $\omega_0 \to m\omega_0$ (lossy) |
| Access raw slice | `pA(i,j,k)` | `pA(1,1,3)` → DC |
| Access harmonic | `pA{i,j,k}` | `pA{1,1,0}` → DC |
| Extract sub-PhasorArray | `pA{i,j}` | `pA{1:2,:}` |

