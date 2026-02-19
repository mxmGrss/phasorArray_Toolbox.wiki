# Installation

Installing the PhasorArray Toolbox is straightforward.

## Prerequisites

*   **MATLAB**: R2021b or later is recommended.
*   **Control System Toolbox**: Required for some state-space operations.
*   **Robust Control Toolbox**: Required for some advanced synthesis commands.
*   **YALMIP** (Optional): Highly recommended if you plan to use LMI-based control design features.

## Step-by-Step

### 1. Download the Code

You can clone the repository using Git:

```bash
git clone https://github.com/mxmGrss/phasorArray_Toolbox.git
```

Or download the ZIP file from the [GitHub repository](https://github.com/mxmGrss/phasorArray_Toolbox) and extract it.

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

1.  **Run All Tests (Easiest)**: After running `installToolbox`, simply click the link **"Run All Global Tests"** that appears in the Command Window output.
2.  **Run Manually**: You can also run the test suites individually:
    ```matlab
    results_basic = test_PhasorArray_basic();       % Core functionality (36 tests)
    results_advanced = test_PhasorArray_advanced(); % Advanced features & solver checks (29 tests)
    ```

If all tests pass (all green checkmarks), the toolbox is fully operational.

## Troubleshooting

*   **"Undefined function or variable 'PhasorArray'"**: This means the toolbox is not on your path. Re-run `installToolbox` or manually add the folder `phasorArray_Toolbox/Fonctions` (and its subfolders) to your path.
*   **YALMIP Errors**: If using LMI features, ensure YALMIP is correctly installed and added to the path *before* running relevant scripts.
