# Getting Started

This tutorial will guide you through creating your first periodic model using the `PhasorArray` class.

## 1. Creating a Periodic Signal

Let's represent a simple scalar signal $x(t) = 1 + 0.5 \cos(\omega t)$.

```matlab
T = 0.02;       % Period (50 Hz)
w = 2*pi/T;     % Angular frequency
h = 5;          % Number of harmonics to keep

% Create using coefficients directly (Central harmonic is index h+1)
% format: [ ... a_{-1} a_0 a_{1} ... ]
% For x(t), a_0 = 1, a_1 = 0.25, a_{-1} = 0.25
coeffs = [0.25, 1, 0.25]; 
x = ScalarPhasorArray(coeffs);

% OR use helper functions
x = 1 + 0.5 * PhasorArray.cos(0, 1); % 0 phase, 1st harmonic
```

## 2. Basic Arithmetic

Operations on `PhasorArray` objects handle the convolution of Fourier series for you.

```matlab
y = x^2;        % Computes the square of the periodic signal
z = inv(x);     % Computes 1/x(t) in the frequency domain

% Verify frequencies
% The DC component is located at the center of the 3rd dimension (index h+1)
% You can access harmonics directly via array indexing
dc_component = x(1,1,x.h+1); 
disp(['DC component of x: ', num2str(double(dc_component))]);
```

## 3. Defining a Periodic System Matrix A(t)

Consider a rotational matrix commonly found in frame transformations: 

$$ A(t) = \begin{bmatrix} 0 & \omega \\ -\omega & 0 \end{bmatrix} + \begin{bmatrix} \cos(\omega t) & 0 \\ 0 & \cos(\omega t) \end{bmatrix}. $$


```matlab
% Constant part
A0 = [0, w; -w, 0];
A_const = PhasorArray(A0);

% Time-varying part
A_vary = PhasorArray.eye(2) * PhasorArray.cos(0, 1);

% Total system
A = A_const + A_vary;
```

## 4. Stability Analysis (Floquet)

To check if the system $\dot{v} = A(t)v$ is stable, we compute the eigenvalues of the harmonic transition operator $(\mathcal{A} - \mathcal{N})$.

```matlab
% Compute characteristic exponents
eigenvalues = A.HmqNEig(10, T, 'fundamental');

disp('Floquet Exponents:');
disp(eigenvalues);

tol = 1e-6;
if all(real(eigenvalues) < -tol)
    disp('Numerically exponentially stable.');
elseif any(real(eigenvalues) > tol)
    disp('Numerically unstable.');
else
    disp('Near-zero real parts: no exponential-stability conclusion.');
end
```

This example is neutrally stable: its scalar cosine modulation has zero mean and commutes with the constant rotation. Tiny negative real parts are roundoff, not evidence of exponential decay.

## 5. Time Domain Simulation

You can verify your frequency-domain results by simulating in the time domain.

```matlab
% Visualize the matrix A(t)
figure;
plot(A); 
title('Periodic Matrix A(t)');
```

![Getting Started Output](https://github.com/mxmGrss/phasorArray_Toolbox/blob/main/docs/wiki_assets/getting_started_output.svg?raw=true)

## Next Steps

*   Learn more about the [Theory](Theory) behind the transformation.
*   Explore the [PhasorArray API](PhasorArray-Class) for advanced methods.
