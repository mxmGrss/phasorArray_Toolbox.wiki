# Interfacing with YALMIP for Optimal Control

> [!NOTE]
> This feature relies heavily on **[YALMIP](https://yalmip.github.io/)** (developed by Johan Löfberg). Proper installation of YALMIP and a compatible solver (e.g., MOSEK, SeDuMi, SDPT3) is required for optimization.

The `PhasorArray` class seamlessly integrates with YALMIP by allowing its internal storage (`Phasor3D`) to hold `sdpvar` or `ndsdpvar` objects.

## Construction of Optimization Variables

Use the static method `ndsdpvar` to create the basic building blocks. The class is designed to be **fully compatible** with standard MATLAB/PhasorArray operations, allowing you to build complex ("fancy") optimization structures.

```matlab
% 1. Create building blocks
P_vec = PhasorArray.ndsdpvar(5, 1, h); % Vector-valued optimization variable
A_full = PhasorArray.ndsdpvar(3, 3, h, 'PhasorType', 'full');

% 2. Build "fancy" structures using toolbox routines
% Construct a diagonal periodic matrix from a vector variable
D = diag(P_vec); 

% Concatenate optimization variables and numeric arrays
M_fancy = [A_full, PhasorArray.zeros(3,1,h) ; 
           P_vec.', 0 ];

% Create block-diagonal matrices of sdpvars
S = blkdiag(A_full, D);
```

### Supported Variable Structures in `ndsdpvar`
The `'PhasorType'` argument defines the structure of each **phasor slice** (standard YALMIP types):
- `'symmetric'` (default): $X_k = X_k^\top$.
- `'full'`: No internal symmetry within the slice.
- `'skew'`: $X_k = -X_k^\top$.

### Real-valued vs. Complex-valued
By default, `ndsdpvar(..., 'real', true)` ensures that the resulting `PhasorArray` represents a **real-valued periodic signal** in the time domain by enforcing conjugate symmetry between positive and negative harmonics ($X_{-k} = \text{conj}(X_k)$).

## Extracting Optimization Results

Once a solver has successfully finished (`optimize(Constraints, Objective)`), you need to extract the numerical values from the `PhasorArray` of `sdpvar`.

### 1. Shorthand: `sdpval`
The most direct way to get a numerical `PhasorArray` back:
```matlab
% X is a PhasorArray of sdpvar
X_opt = sdpval(X); 
% Returns a PhasorArray of double
```

### 2. Manual evaluation
If you need to access the underlying 3D numerical matrix or perform manual wrapping:
```matlab
% X.Value (or X.value) extracts the internal 3D ndsdpvar array
% value() is the standard YALMIP evaluation function
X_num_3D = value(X.Value); 

% Re-wrap into a PhasorArray of doubles
X_opt = PhasorArray(X_num_3D);
```

> [!TIP]
> The pattern `PhasorArray(value(X.Value))` is equivalent to `sdpval(X)`. Using `sdpval` is recommended for cleaner code.

## LMI Construction Examples

### Harmonic Lyapunov Equation
To find a periodic Lyapunov matrix $P(t) > 0$ such that $\dot{P}(t) + A^\top(t)P(t) + P(t)A(t) < 0$:

```matlab
h = 5; % Truncation order
P = PhasorArray.ndsdpvar(n, n, h, 'PhasorType', 'symmetric');

% Stability constraint (Time-domain realization check)
% Note: Use TB (Toeplitz Block) formalism for exact harmonic constraints
H_stab = P.d(T) + A' * P + P * A;
Constraints = [H_stab.TB(h) <= -1e-6 * eye(n*(2*h+1))];
Constraints = [Constraints, P.TB(h) >= 1e-6 * eye(n*(2*h+1))];
```

## Useful Indexing Semantics
- **Raw access**: `X.Value` returns the `ndsdpvar` object.
- **Harmonic access**: `X{k}` where $k$ is the harmonic order returns an `sdpvar` representing that specific harmonic slice.
