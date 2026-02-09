# PhasorArray Class

The `PhasorArray` class is the core of the toolbox, representing **periodic matrices** in the harmonic domain. It handles the complexity of Fourier series arithmetic, allowing you to manipulate time-periodic signals as if they were standard algebra objects.

## Constructor

### `PhasorArray`

```matlab
obj = PhasorArray(A, [options])
```

**Inputs:**
*   `A`: Can be:
    *   A 3D array of size $(n, m, 2h+1)$, where the 3rd dimension contains Fourier coefficients.
    *   A vector (converted to scalar PhasorArray).
*   `options`: Name-value pairs:
    *   `"reduce", true`: Automatically removes negligible high-order harmonics.
    *   `"isreal", true`: Enforces conjugate symmetry (for real-valued time signals).

**Alternative Constructors:**
*   `PhasorArray.eye(n, [m], [h])`: Identity matrix.
*   `PhasorArray.zeros(n, m, h)`: Zero matrix.
*   `PhasorArray.ones(n, m, h)`: Matrix of ones.
*   `PhasorArray.random(n, m, h)`: Random coefficients.
*   `ScalarPhasorArray(...)`: Helper for scalar signals (see below).

---

## Properties

*   **`Phasor3D`**: The underlying $(n \times m \times 2h+1)$ cubic array storing the harmonics.
    *   Center slice `(:, :, h+1)` corresponds to the DC component (0-th harmonic).
    *   Slices `(:, :, h+1+k)` and `(:, :, h+1-k)` correspond to $+k$ and $-k$ harmonics.

---

## Key Methods

### 1. Mathematical Operations
Standard MATLAB operators are overloaded to perform **harmonic convolution** (multiplication in time domain) or element-wise operations.

*   `+`, `-`: Addition/Subtraction of periodic signals.
*   `*`: Matrix multiplication (Convolution of Fourier series).
*   `.*`: Element-wise multiplication.
*   `inv(A)`: Computes the harmonic inverse using Block-Toeplitz algebra.
*   `A / B`, `A \ B`: Right and Left division.
*   `^`, `.*`: Power operations.
*   `transpose(A)`, `ctranspose(A) (' )`: Transpose and Conjugate Transpose.
*   `diff(A)` / `d(A)`: Time derivative (multiplication by $jk\omega$).

### 2. Analysis & Dimensions
*   `A.h`: Returns the number of harmonics $h$.
*   `size(A)`: Returns the dimensions $(n, m)$ of the matrix.
*   `isreal(A)`: Checks if the time-domain signal is real-valued.
*   `A.Energy`: Computes norms of harmonics.

### 3. Stability & Eigenvalues
*   **`HmqNEig(N, T)`**: Computes **Floquet Exponents** by building the truncated Harmonic State Matrix $(\mathcal{A} - \mathcal{N})$.
    *   `N`: Number of harmonics to use for computation.
    *   `T`: Period of the system.
*   **`HmqEig`**: Computes eigenvalues of the Toeplitz matrix $\mathcal{A}$.

### 4. Time Domain
*   **`evalTime(t, T)`**: Evaluates the periodic matrix $A(t)$ at specific time points $t$.
*   **`plot(T)`**: Plots the time-domain evolution of coefficients.
*   **`stem()`**: Visualization of Fourier coefficients magnitude/phase.

### 5. Manipulation
*   `trunc(h)`: Truncates the array to $h$ harmonics.
*   `reduce(tol)`: Removes harmonics with magnitude below `tol`.
*   `PhaseShift(angle)`: Shifts the signal in time/phase.

---

## Helper Functions

### `ScalarPhasorArray`
Creates a scalar periodic signal.

```matlab
x = ScalarPhasorArray(coeffs);
% or
x = ScalarPhasorArray(dc_val, [pos_harmonics], 'isreal', true);
```

### `PhasorArray.time2Phasor`
Converts time-domain data into a `PhasorArray` using FFT.

```matlab
P = PhasorArray.time2Phasor(time_data, 'timeDim', 2);
```
