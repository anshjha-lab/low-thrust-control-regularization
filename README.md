# Low-Thrust Control Regularization

> Private development repository. Public release is paused until the owner has reviewed it manually.

This MATLAB project studies minimum-fuel low-thrust transfers using indirect methods. It compares Tanh and L2-norm control regularization in Cartesian and modified equinoctial element (MEE) coordinates.

## Selected results

### Transfer trajectory

![Earth-to-Dionysus low-thrust transfer, with departure and arrival orbits and thrust direction](media/figures/optimal-transfer.png)

*Earth-to-Dionysus transfer for the L2-norm case at smoothing parameter ρ = 10⁻⁵. Axes are in AU; red arrows indicate scaled thrust direction.* Original vector figure: [optimal-transfer.pdf](media/figures/optimal-transfer.pdf).

### Numerical continuation

![Throttle, switching function, and final mass across the L2-norm smoothing continuation](media/figures/numerical-continuation.png)

*L2-norm continuation showing throttle and switching-function histories as ρ decreases, plus final mass versus ρ.* Original: [numerical-continuation.pdf](media/figures/numerical-continuation.pdf).

### Method comparison

![Final-mass box chart for Cartesian and MEE formulations with Tanh and L2-Norm regularization](media/figures/method-comparison-boxchart.png)

*Final-mass distributions for Cartesian and MEE formulations with Tanh and L2-norm regularization.* Original: [method-comparison-boxchart.pdf](media/figures/method-comparison-boxchart.pdf).

## Repository map

- `MainAnshJha.m`: one transfer run followed by a six-stage smoothing continuation and the continuation, control, and trajectory figures.
- `MainBatchAnshJha.m`: batch runner for four coordinate/regularization combinations; default is 100 attempts per combination and may take substantial time.
- `Frame Convertions/`: Cartesian, classical-orbit-element, and MEE conversion functions.
- `Symbolic/`: source equations, derivatives, code generation, throttle smoothing, and propagation helpers.
- `Generated/`: generated MATLAB equation and derivative functions. Rebuild these from `Symbolic/`; do not hand-edit generated files.
- `Plotting/`: continuation and transfer figures.
- `media/figures/`: supplied high-resolution PDFs and README-sized PNG previews.
- `report.pdf`: submitted course report retained in this private repository.

## Requirements and first-time setup

Use MATLAB with Optimization Toolbox (`fsolve`, `ode113`). The default MEE workflow calls CasADi-generated MEX functions. It also requires a CasADi MATLAB interface compatible with your MATLAB release and a supported C compiler configured for MATLAB MEX.

From MATLAB opened at the repository root, generate the CasADi functions and MEX files before the first MEE run:

```matlab
addpath("Symbolic")
buildAllCasadi()
buildAllCasadiMex()
```

Then run:

```matlab
run("MainAnshJha.m")
```

CasADi is not required for the Cartesian symbolic workflow: set `coordinates = "cartesian"` and `cartesianBackend = "symbolic"` in `MainAnshJha.m`, then generate its MATLAB functions with:

```matlab
addpath("Symbolic")
buildAll()
```

That route requires Symbolic Math Toolbox. The batch runner defaults to MEX backends and runs all four cases; prepare the corresponding CasADi functions and MEX files first, then run `run("MainBatchAnshJha.m")` only when you intend to perform the full batch.

The build helpers skip outputs that already exist. If you change equations and need regenerated outputs, remove only the affected generated files first. After rebuilding CasADi C code, call `buildAllCasadiMex(true)` to force rebuilding existing MEX files. MEX binaries and batch result data are machine-specific/generated and are not included.

## Reproduce and adapt the figures

To generate the continuation and transfer figures for the documented L2-norm MEE example, edit the configuration near the top of `MainAnshJha.m` to:

```matlab
method = "L2-norm";
coordinates = "mee";
N_rev = 16;
rhoValues = 10.^-(0:5);
```

Then complete the first-time CasADi/MEX setup above and run the script. It seeks an initial costate using random guesses, then continues the accepted solution through ρ = 1, 10⁻¹, …, 10⁻⁵. The random guesses in this single-run script are not seeded, so convergence path and numerical values can vary. The supplied PDFs are reference results; the exact successful initial costate used to create them was not recorded here.

The box chart is produced in the analysis section of `MainBatchAnshJha.m` from completed runs across all four cases. It defaults to 100 attempts per case and writes generated data below `Results/Batch/`. This is a long computation; the checked-in box chart is provided as a reference output. Do not run the full batch unless you want to recreate that experiment.

To save a figure created in MATLAB as a vector PDF, select its figure window and run `exportgraphics(gcf,"my-figure.pdf","ContentType","vector")` before opening another figure.

## Where to change the model and plots

- **Method, coordinates, backend, orbit count, initial/target states, vehicle constants, transfer time:** configuration block near the top of `MainAnshJha.m`. Keep corresponding physical constants in `MainBatchAnshJha.m` aligned when comparing or repeating batch cases.
- **Continuation stages, shooting tolerance, retry count, and ODE tolerances:** `rhoValues`, `shootingTol`, `maxStage1Trials`, and `odeOptions` in the workflow script.
- **Control smoothing laws:** `Symbolic/smoothThrottle.m`.
- **Analytical dynamics and derivatives:** `Symbolic/buildCartesian.m` and `Symbolic/buildMEE.m`; CasADi versions are in the neighboring `build*Casadi.m` files.
- **Coordinate transformations:** functions in `Frame Convertions/`.
- **Generated dynamics, switching, Hamiltonian, and STM code:** rebuild into `Generated/` with the corresponding helper. Edit the source equations, not the generated MATLAB output.
- **Plot content and style:** `Plotting/plotContinuationControls.m`, `Plotting/plotCartesianTransfer.m`, and `Plotting/plotMEETransfer.m`.
- **Batch size, seeded attempts, and output location:** `NoOfAttempts`, `maxStage1Trials`, `cartesianBackend`, and `batchFolder` in `MainBatchAnshJha.m`.

## Citation and release status

See [`CITATION.cff`](CITATION.cff) for provisional software citation metadata. Finalize it with a reviewed release. No DOI or open-source code license has been selected. All rights remain reserved while authorship and course-sharing permissions are reviewed.

This repository remains private pending manual owner review. The supplied figures are documented reference outputs, but exact single-run costate provenance and the original batch result dataset are not included.
