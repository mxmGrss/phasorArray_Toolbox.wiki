# Installation

This wiki follows the **development branch `dev`** (unreleased). The Gram and Riccati certification APIs are not yet in the `main` / v2.0.0 release. Use `dev` to run these examples; a default clone checks out `main`.

## Prerequisites

*   **MATLAB**: R2021b or later is recommended.
*   **Control System Toolbox**: Required for some state-space operations.
*   **Robust Control Toolbox**: Required for some advanced synthesis commands.
*   **YALMIP** (Optional): Highly recommended if you plan to use LMI-based control design features.

## Step-by-Step

### 1. Download the Code

You can clone the repository using Git:

```bash
git clone --branch dev https://github.com/mxmGrss/phasorArray_Toolbox.git
```

Or select the **dev** branch before downloading the ZIP file from the [GitHub repository](https://github.com/mxmGrss/phasorArray_Toolbox) and extract it.

For the paper examples validated on 27 October 2026, the reproducible snapshot is [`e0b19e6`](https://github.com/mxmGrss/phasorArray_Toolbox/commit/e0b19e61bbcfe90e88b5c36ce814558fb2b977c0). After cloning, select it with:

```bash
git -C phasorArray_Toolbox checkout e0b19e61bbcfe90e88b5c36ce814558fb2b977c0
```

Record this commit when referencing these examples or the Gram API in a paper.

### 2. Run the Installer

1.  Open MATLAB.
2.  Navigate to the `phasorArray_Toolbox` directory.
3.  Run the installation script:

```matlab
installToolbox
```

This script will:
*   Add all necessary subfolders to your MATLAB Path.
*   Open the documentation.

> **Note**: The script adds the folders to the path for the **current session only** unless you save the path. To make it permanent, run `savepath` after installation.

### 3. Testing and Validation

To verify that the toolbox is correctly installed and functioning on your system, run the provided test suites.

Run the installation smoke tests first, then the complete regression suite:

```matlab
installResults = run_all_tests("install");
results = run_all_tests();
assert(all([results.Passed]), "Some regression tests failed or were incomplete.");
```

If all tests pass (all green checkmarks), the toolbox is fully operational.

## Troubleshooting

*   **"Undefined function or variable 'PhasorArray'"**: This means the toolbox is not on your path. Re-run `installToolbox` or manually add the folder `phasorArray_Toolbox/Fonctions` (and its subfolders) to your path.
*   **YALMIP Errors**: If using LMI features, ensure YALMIP is correctly installed and added to the path *before* running relevant scripts.
