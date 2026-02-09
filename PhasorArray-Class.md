# PhasorArray Class

The `PhasorArray` class is the core of the toolbox, representing **periodic matrices** in the harmonic domain. It handles the complexity of Fourier series arithmetic and provides seamless integration with MATLAB's matrix operations and YALMIP.

---

## 1. Constructors & Creation

### General Constructor
The main constructor handles various input formats:

```matlab
P = PhasorArray(A, [options])
```

*   **`A` (3D Array)**: `(n, m, 2h+1)` double array of Fourier Coefficients.
    *   Slice `h+1` is the DC component ($k=0$).
    *   Slice `h+1+k` is the $+k$ harmonic.
    *   Slice `h+1-k` is the $-k$ harmonic.
*   **`A` (PhasorArray)**: Copy constructor.
*   **`n, m` (Scalars)**: Creates an $n \times m$ zero `PhasorArray`.

**Options:**
*   `"reduce", true`: Truncates negligible outer harmonics.
*   `"isreal", true`: If provided with only positive harmonics (size $h+1$), assumes the signal is real-valued and fills negative harmonics by conjugation.

### Static Creation Methods
Helper methods for common matrices, similar to standard MATLAB functions but extended for harmonics.

| Method | Description |
| :--- | :--- |
| **`PhasorArray.zeros(n, m, h)`** | Creates an $n \times m$ matrix of **zeros** with $h$ harmonics. |
| **`PhasorArray.ones(n, m, h)`** | Creates an $n \times m \times h$ matrix of **ones** (DC component = 1, cosine component on every order up to h). |
| **`PhasorArray.eye(n, [m], h)`** | Creates an identity matrix. All harmonic layers contain $I_{n \times m}$ (DC = I, cosine component on every order up to h on the diagonal). |
| **`PhasorArray.random(n, m, h)`** | Generates random coefficients. Supports constraints via `time_structure`. |

#### Random with Constraints
```matlab
R = PhasorArray.random(3, 3, 5, "time_structure", "symmetric");
```
*   `time_structure`: `"real"` (default), `"symmetric"`, `"skew-symmetric"`, `"hermitian"`, `"hurwitz"` (stable).

### Scalar Signals
To create scalar signals (e.g., specific cos/sin waves) efficiently:

```matlab
% Create from specific coefficients: [X_-1, X_0, X_1]
s = ScalarPhasorArray([0.5, 0, 0.5]); 

% Create pure cosine: cos(w*t + phi) at harmonic k
c = PhasorArray.cos(phi, k); 
s = PhasorArray.sin(phi, k);
```

---

## 2. Optimization with YALMIP (`ndsdpvar`)

The toolbox allows defining **periodic decision variables** for optimization problems (LMIs).

### `PhasorArray.ndsdpvar`
Creates a `PhasorArray` populated with YALMIP `sdpvar` objects.

```matlab
P = PhasorArray.ndsdpvar(n, n, h, [options]);
```

**Options:**
*   **`"PhasorType"`**: Structure of the harmonic matrices.
    *   `"symmetric"`: $P_k = P_k^T$ (Default).
    *   `"full"`: No structure.
    *   `"hermitian"`, `"skew"`, etc.
*   **`"real"`**: `true` (Default). Enforces $P_{-k} = \text{conj}(P_k)$, ensuring $P(t)$ is real-valued.

### Advanced Usage: Periodic Diagonal Matrices
To create a periodic matrix $W(t)$ that is strictly diagonal for all $t$:

```matlab
% 1. Create a column vector of periodic variables
w = PhasorArray.ndsdpvar(n, 1, h, "PhasorType", "full");

% 2. Diagonalize it
W = diag(w); 
% W is now an (n x n) PhasorArray where W(t) is diagonal.
```

---

## 3. Operations & Manipulation

### Arithmetic
*   **Standard**: `+`, `-`, `*` (Harmonic Convolution), `/`, `\`.
*   **Element-wise**: `.*`, `./`, `.^`.
*   **Differentiation**: `A.diff()` or `d(A)` (Time derivative $\dot{X}_k = j k \omega X_k$).

### Structure & Parts
*   **`mreal(A)`**: Returns the *real part* of the time signal $A(t)$ as a PhasorArray.
    *   $Y = \text{mreal}(X) \iff Y(t) = \text{Re}(X(t))$.
*   **`mimag(A)`**: Returns the *imaginary part* of $A(t)$.
*   **`isreal(A)`**: Checks if $A(t)$ is real-valued (conjugate symmetry of harmonics).
*   **`diag(A)`**: Extracts diagonal or creates diagonal PhasorArray.

### Analysis
*   **`A.Energy`**: Total energy ($\ell_2$ norm).
*   **`A.info`**: Detailed report on energy distribution, symmetry, and harmonic content.

---

## 4. Visualization

*   **`plot(A, [T])`**: Plots the time-domain evolution $A(t)$ over period $T$.
*   **`stem3(A)`**: 3D stem plot of harmonic coefficients (Real vs Imag vs Harmonic Index).

---

## 5. Typical Workflow Example

```matlab
% 1. Define a periodic system matrix
A0 = [-1 1; -10 -1];
A1 = [0.5 0; 0 0.5];
A = PhasorArray(zeros(2,2));  % Initialize
A = A + ScalarPhasorArray(A0);                  % Add DC
A = A + ScalarPhasorArray(A1)*PhasorArray.cos;   % Add AC component

% 2. Define a Lyapunov candidate (sdpvar)
P = PhasorArray.ndsdpvar(2, 2, 5, "PhasorType", "symmetric");

% 3. Check definiteness (LMI constraint on Toeplitz form)
F = [ P.T_tb(5) >= eye(size(P.T_tb(5))) * 0.001 ]; 

% 4. Solve...
```
