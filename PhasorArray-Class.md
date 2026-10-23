# PhasorArray Class

The `PhasorArray` class is the core of the toolbox. It represents **periodic matrices** in the harmonic domain, overloads standard MATLAB arithmetic to perform Fourier series operations, and integrates directly with YALMIP for LMI optimization.

---

## 0. Internal Storage (`Phasor3D`)

Periodic matrices are stored internally in the `Phasor3D` property as a 3D array of size `(rows, cols, 2h+1)`.
*   **Mapping**: Slice `h+1` represents the DC component ($k=0$). Slices $1$ to $h$ represent harmonics $-h$ to $-1$. Slices $h+2$ to $2h+1$ represent harmonics $+1$ to $+h$.
*   **Constraint**: The third dimension must always be **odd** to maintain symmetry around the DC component.

---

## 1. Constructors & Initialization

### General Constructor
The main constructor handles various input formats:

**Signature**: `P = PhasorArray(A, [options])`

*   **`A` (3D Array)**: `(n, m, 2h+1)` double array of Fourier Coefficients.
    *   Slice `h+1` is the DC component ($k=0$).
    *   Slice `h+1+k` is the $+k$ harmonic.
    *   Slice `h+1-k` is the $-k$ harmonic.
*   **`A` (PhasorArray)**: Copy constructor.
*   **`n, m` (Scalars)**: Creates an $n \times m$ zero `PhasorArray`.

**Options:**
*   `"reduce", true`: Truncates negligible outer harmonics.
*   `"isreal", true`: If provided with only positive harmonics (size $h+1$), assumes the signal is real-valued and fills negative harmonics by conjugation.

---

### Static Creation Methods
Helper methods for common matrices, extended for harmonics.

#### Basic Matrices
| Method | Description | Example |
| :--- | :--- | :--- |
| **`PhasorArray.zeros`** | Creates an $n \times m$ matrix of zeros. | `Z = PhasorArray.zeros(2,2);` |
| **`PhasorArray.ones`** | Creates an $n \times m$ matrix of ones (DC=1). | `O = PhasorArray.ones(2,2);` |
| **`PhasorArray.eye`** | Creates an identity matrix. All harmonic layers contain $I_{n \times m}$. | `I = PhasorArray.eye(2);` |
| **`PhasorArray.empty`** | Creates an empty matrix. | `E = PhasorArray.empty;` |

#### Random Generation
| Method | Description |
| :--- | :--- |
| **`PhasorArray.random(nx, ny, h, [options])`** | Generates random coefficients with specific time-domain structure. |
| **`PhasorArray.randomPhasorArrayWithPole`** | Generates a specific PhasorArray with prescribed poles. |

**Example:**
```matlab
% Create a 3x3 random symmetric periodic matrix with 5 harmonics
R = PhasorArray.random(3, 3, 5, "symmetry", ["real" "symmetric"]);
```

#### Symbolic Creation
| Method | Description |
| :--- | :--- |
| **`PhasorArray.sym(nx, ny, h, name)`** | Creates a symbolic PhasorArray. |
| **`PhasorArray.ndsdpvar(n1, n2, h, [options])`** | Creates a PhasorArray populated with YALMIP `sdpvar` variables (see Optimization section). |

#### Scalar Signals
Efficient creation of specific scalar waves.

| Method | Description | Example |
| :--- | :--- | :--- |
| **`ScalarPhasorArray`** | Create from coefficients `[X_-k ... X_0 ... X_k]`. | `S = ScalarPhasorArray([0.5, 0, 0.5]);` |
| **`PhasorArray.cos(phi, k)`** | Creates $\cos(k\omega t + \phi)$. | `C = PhasorArray.cos(pi/4, 1);` |
| **`PhasorArray.sin(phi, k)`** | Creates $\sin(k\omega t + \phi)$. | `S = PhasorArray.sin(0, 2);` |

---

## 2. Information & Analysis

Methods to inspect the properties of the `PhasorArray`.

### Dimensions & Size
*   **`size(A)`**: Returns `[m, n, 2h+1]` — standard MATLAB 3D array size where `m` = rows, `n` = cols, `2h+1` = number of harmonic slices.
*   **`dim(A)`**: Returns the total number of matrix elements per time instant ($rows \times cols$).
*   **`numelt(A)`**: Same as `dim`.
*   **`h(A)`**: Returns the **highest harmonic order**.
*   **`isempty(A)`**: Returns `true` if empty.

### Property Checks
*   **`isreal(A)`**: `true` if $A(t)$ is real-valued ($X_{-k} = \overline{X_k}$).
*   **`isimag(A)`**: `true` if $A(t)$ is purely imaginary.
*   **`iscomplex(A)`**: `true` if $A(t)$ has significant imaginary components.
*   **`iszero(A)`**: `true` if $A(t)$ is numerically zero.
*   **`issymmetric(A)`**: `true` if $A(t)^T = A(t)$.
*   **`ishermitian(A)`**: `true` if $A(t)^H = A(t)$.
*   **`issquare(A)`**: `true` if rows == columns.
*   **`isvector`, `isscalar`, `isrow`, `iscolumn`, `ismatrix`**: Standard MATLAB shape checks.

### Detailed Info
*   **`A.info`**: Returns a structure with properties like energy distribution, symmetry, and harmonic content.
*   **`mreal(A)`**: Returns the real part of $A(t)$ as a `PhasorArray`.
*   **`mimag(A)`**: Returns the imaginary part of $A(t)$ as a `PhasorArray`.
*   **`mconj(A)`**: Returns the complex conjugate of $A(t)$ as a `PhasorArray`.

### Tolerances
*   **`tolReal(A)`**: Finds the lowest tolerance for which `isreal(A)` is true.
*   **`tolZero(A)`**: Finds the lowest tolerance for which `iszero(A)` is true.

---

## 3. Mathematical Operations

### Arithmetic Operators
Standard MATLAB operators are overloaded for `PhasorArray`. They perform the corresponding operations in the **harmonic domain** (e.g., multiplication becomes convolution).

| Operator | Description |
| :--- | :--- |
| `+`, `-` | Element-wise addition/subtraction. |
| `*` (`mtimes`) | **Matrix multiplication** (harmonic convolution). |
| `.*` (`times`) | Element-wise multiplication. |
| `/`, `\` | Matrix division (using harmonic inversion). |
| `./`, `.\` | Element-wise division. |
| `^` (`mpower`) | Matrix power (integer exponents). |
| `.^` (`power`) | Element-wise power. |

### Linear Algebra
*   **`inv(A)`**: Computes the inverse $A(t)^{-1}$ (pointwise in time, via FFT/IFFT).
*   **`det(A)`**: Computes the determinant $\det(A(t))$ (pointwise in time).
*   **`trace(A)`**: Computes the trace $\text{tr}(A(t))$.
*   **`diag(A)`**: Extracts the diagonal or creates a diagonal matrix.
    *   `diag(vector)` -> Diagonal matrix.
    *   `diag(matrix)` -> Vector of diagonal elements.
*   **`lqinv(A, B)`**: Solves the linear-quadratic inverse problem ($min ||A - X B||^2$).

### Calculus
*   **`d(A, [T])`**: Computes the time derivative $\dot{A}(t)$. In the harmonic domain, multiplies coefficient $k$ by $j k \omega$.
*   **`antiD(A, [T])`**: Computes the anti-derivative (primitive) of $A(t)$.

### Comparison & Logic
*   `lt (<)`, `gt (>)`, `le (<=)`, `ge (>=)`, `ne (~=)`, `eq (==)`: Element-wise comparison (based on `pvalue`).
*   `and (&)`, `or (|)`, `not (~)`: Logical operations.

---

## 4. Phasor Manipulation & Structure

### Reshaping & concatenation
*   **`reshape(A, sz)`**: Reshapes the matrix dimensions.
*   **`permute(A, order)`**: Permutes dimensions.
*   **`vect(A)`**: Vectorizes the matrix (stacks columns).
*   **`squeeze(A)` / `squeeval(A)`**: Removes singleton dimensions.
*   **`horzcat` (matrix, matrix)**: `[A, B]`
*   **`vertcat` (matrix; matrix)**: `[A; B]`
*   **`blkdiag(A, B, ...)`**: Constructs a block diagonal matrix.
*   **`repmat(A, M, N)`**: Replicates the matrix.
*   **`repeat(A, m)`**: Repeats the signal over its period (frequency scaling).

### Extraction & Assignment
*   **`extract(A, idx)`**: Extracts specific harmonics.
*   **`sub(A, i, j)`**: Extracts a submatrix `A(i, j)`.

### Indexing Semantics: `()` vs `{}`
The class overloads both parenthesis and brace indexing with different logical meanings:
*   **Parenthesis `A(i, j, k)`**: Accesses the **raw storage slice** $k$. `A(1,1,h+1)` returns the DC coefficient of element (1,1). It returns a double/symbolic value, not a `PhasorArray`.
*   **Braces `A{i, j, k}`**: Accesses the **harmonic order** $k$ (from $-h$ to $+h$). `A{1,1,0}` returns the DC coefficient. Unlike raw indexing, it handles out-of-bounds harmonics by returning zero.
*   **Braces `A{i, j}`**: Returns a scalar `PhasorArray` for element $(i,j)$ containing all its stored harmonics.

*   **`phas(A, k)`**: Extracts the $k$-th harmonic coefficient.
*   **`phasAssign(A, k, val)`**: Assigns a value to the $k$-th harmonic.

### Flipping & Rotation
*   **`transpose(A)` (`.'`)**: $A(t)^T$.
*   **`ctranspose(A)` (`'`)**: $A(t)^H$.
*   **`flip(A, dim)`**: Flips along a dimension.
*   **`fliplr(A)`, `flipud(A)`**: Flip left-right / up-down.
*   **`rot90(A)`**: Rotate 90 degrees.
*   **`retro(A)`**: Returns $A(-t)$ (Time reversal).

### Representation Forms
Utilities to convert harmonic storage formats (useful for debugging or specific solvers).
*   **`ImagRealForm`**: Maps negative harmonics to Imaginary part, positive to Real part.
*   **`RealImagForm`**: Maps negative harmonics to Real part, positive to Imaginary part.
*   **`SinCosForm`**: Sine and Cosine coefficients.
*   **`AngleAmpForm`**: Phase and Amplitude.

### Base Changing
*   **`expandBase(A, m)`**: Expands frequency base (inserts zeros).
*   **`squishBase(A, m)`**: Reduces frequency base (removes harmonics).

---

## 5. Truncation & Filtering

Methods to manage the number of harmonics and remove noise.

*   **`trunc(A, m)`**: Truncates to $m$ harmonics.
*   **`reduce(A)`**: Removes negligible harmonics.
*   **`neglect(A, tol)`**: Sets small coefficients to zero.
*   **`pad(A, k)`**: Adds zero phasors to increase harmonic count.

---

## 6. Harmonic Domain Analysis (Toeplitz & Hankel)

Tools for converting `PhasorArray` into Lifted System representations (Toeplitz/Hankel matrices).

### Toeplitz Matrices
*   **`TB(A, m)`**: **Toeplitz Block** matrix (Block is Toeplitz).
*   **`BT(A, m)`**: **Block Toeplitz** matrix (Toeplitz structure of blocks).
*   **`spTB`**, **`spBT`**: Sparse versions.
*   **`FvTB(A, h)`**, **`F_tb(A, m)`**: Fourier representation vectors compatible with TB forms.

### Hankel Matrices
*   **`TBHankel(A, m)`**: Computes Toeplitz Block Hankel matrices.
*   **`BTHankel(A, m)`**: Computes Block Toeplitz Hankel matrices.

### Eigenvalues
*   **`HmqEig(A)`**: Eigenvalues of the Toeplitz Block matrix.
*   **`HmqNEig(A)`**: Eigenvalues of `T_tb - N_tb`.

---

## 7. Time-Domain & Simulation

Methods to evaluate and simulate the system in time.

### Evaluation
*   **`evalTime(A, T, t)`**: Evaluates $A(t)$ at time points `t`.
*   **`evalp(A, angle)`**: Evaluates at a phase angle (0 to $2\pi$).
*   **`sim(A, ...)`**: Wrapper for time evaluation.

### Simulation (ODE)
*   **`initial(A, x0, T, ...)`**: Simulates free response $\dot{x} = A(t)x$.
*   **`lsim(A, tfinal, ...)`**: Simulates forced response $\dot{x} = A(t)x + B(t)u$.

---

## 8. Energy Analysis
*   **`energy(A)`**: Total energy of the signal.
*   **`realEnergy(A)`**, **`imagEnergy(A)`**: Energy of real/imaginary parts.
*   **`ACenergy(A)`**: Energy excluding DC.
*   **`DCenergy(A)`**: Energy of DC component.
*   **`pageEnergy(A)`**: Energy of each harmonic.

---

## 9. Visualization

*   **`plot(A, [T])`**: 2D plot of time evolution.
*   **`plot3D(A)`**: 3D plot (Real vs Imag vs Time).
*   **`stem(A)`**: 2D stem plot of harmonics.
*   **`stem3(A)`**: 3D stem plot of harmonics.
*   **`barsurf(A)`**: 3D bar surface plot.

---

## 10. Optimization with YALMIP

The toolbox supports defining periodic decision variables for LMI optimization.

### `PhasorArray.ndsdpvar`
Creates a `PhasorArray` where coefficients are `sdpvar` objects.

**Syntax**: `P = PhasorArray.ndsdpvar(n, n, h, [options])`

**Options**:
*   `"symmetry"`: string array of time-domain symmetries of $P(t)$, default `["real" "symmetric"]` (the Lyapunov variable). `"real"` alone gives a real matrix with no symmetry, `[]` a full complex one, `"hermitian"` a pointwise Hermitian $P(t) = P(t)^H$. The 14 names are listed by `help phasorSymmetry`; the second output reports the properties the variable satisfies.

**Example**:
```matlab
% Define a Lyapunov candidate P(t) >= 1e-3*I for all t
P = PhasorArray.ndsdpvar(2, 2, 3);
F = P.gramConstraint(1e-3, "real");
```

`gramConstraint` imposes the inequality for every $t$ exactly; a finite section `P.T_tb(h) >= 0` is only a necessary condition. See [Interfacing with YALMIP](Interfacing-with-YALMIP).
