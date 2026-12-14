# Low-Thrust Control Regularization

> Private development repository. Public release is paused until the owner has reviewed the repository manually.

This project studies minimum-fuel low-thrust trajectory design using indirect methods and compares control regularization strategies.

## Selected results

### Transfer trajectory

![Earth-to-Dionysus low-thrust transfer, with departure and arrival orbits and thrust direction](media/figures/optimal-transfer.png)

*Earth-to-Dionysus transfer for the L2-norm case at smoothing parameter ρ = 10⁻⁵. Axes are shown in AU; red arrows indicate scaled thrust direction.* The original vector figure is available as [`optimal-transfer.pdf`](media/figures/optimal-transfer.pdf).

### Numerical continuation

![Throttle, switching function, and final mass across the L2-norm smoothing continuation](media/figures/numerical-continuation.png)

*L2-norm continuation: throttle and switching function histories across smoothing values, with final mass versus smoothing parameter.* Original: [`numerical-continuation.pdf`](media/figures/numerical-continuation.pdf).

### Method comparison

![Final-mass box chart for Cartesian and modified equinoctial element formulations with Tanh and L2-Norm regularization](media/figures/method-comparison-boxchart.png)

*Final mass comparison across Cartesian and MEE formulations using Tanh and L2-Norm regularization.* Original: [`method-comparison-boxchart.pdf`](media/figures/method-comparison-boxchart.pdf).

## Contents

- `MainAnshJha.m` and `MainBatchAnshJha.m`: primary workflows.
- `Frame Convertions/`: coordinate conversion functions.
- `Plotting/`: transfer and continuation plots.
- `Symbolic/`: symbolic dynamics and code-generation scripts.
- `Generated/`: generated MATLAB source used by the workflows.
- `media/figures/`: README-ready PNG previews and the supplied original PDF figures.
- `report.pdf`: submitted course report; retained in this private repository pending review.

## Requirements and setup

MATLAB and Optimization Toolbox are required for the core workflows. CasADi is optional and needed only by workflows that call its MATLAB interface. If it is not already available, install a CasADi release compatible with your MATLAB version and add the interface to the MATLAB path according to CasADi’s installation instructions. A compatible compiler is required only when generating MEX files.

Review the selected script's settings and build requirements before running. Generated MEX binaries, serialized CasADi functions, result data, and figures are not included beyond the selected documentation figures. Regenerate computational artifacts with scripts in `Symbolic/` after confirming dependencies.

## Citation and release status

See [`CITATION.cff`](CITATION.cff) for provisional software citation metadata. Finalize the version and citation with a reviewed release. No DOI or open-source license has been selected. All rights remain reserved while ownership and course-sharing permissions are reviewed.

This repository remains private pending manual owner review. A public release requires course-sharing approval, dependency checks, and clean-clone reproduction.
