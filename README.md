# Low-Thrust Control Regularization

Compare Tanh and L2-norm control smoothing for minimum-fuel Earth-to-Dionysus transfers using indirect shooting and numerical continuation. The implementation supports Cartesian and modified equinoctial element (MEE) formulations.

## Selected results

![Earth-to-Dionysus transfer with departure and arrival orbits and scaled thrust directions](media/figures/optimal-transfer.png)

*Reference L2-norm transfer at smoothing parameter ρ = 10⁻⁵. Distances are in AU and red arrows indicate scaled thrust direction.* [Vector PDF](media/figures/optimal-transfer.pdf)

![Throttle and switching-function histories across continuation stages, and final mass versus smoothing parameter](media/figures/numerical-continuation.png)

*L2-norm continuation from ρ = 1 to 10⁻⁵: throttle, switching function, and final mass.* [Vector PDF](media/figures/numerical-continuation.pdf)

![Final-mass distributions for Cartesian and MEE formulations with Tanh and L2-norm smoothing](media/figures/method-comparison-boxchart.png)

*Comparison of final mass across coordinate and smoothing choices.* [Vector PDF](media/figures/method-comparison-boxchart.pdf)

These figures are reference outputs. The successful initial costate and original batch dataset are not included, so a new solve can converge to a different trajectory or fail to converge.

## Requirements and quick start

Use MATLAB and Optimization Toolbox for the shooting solver (`fsolve`). Propagation uses MATLAB's `ode113`.

The default MEE workflow uses CasADi-generated C MEX functions. Install a CasADi MATLAB interface compatible with your MATLAB release, make it available on the MATLAB path, and configure a supported C compiler:

```matlab
mex -setup C
```

The build helpers detect CasADi on the current MATLAB path and explain how to proceed if it is unavailable. They do not assume a particular installation directory or environment variable.

From the repository root, prepare generated functions and run one transfer:

```matlab
addpath("Symbolic")
buildAllCasadi()
buildAllCasadiMex()
run("run_transfer.m")
```

The default settings are `method = "tanh"`, `coordinates = "mee"`, and `N_rev = 5`. The example uses a 4,000 kg initial mass, 0.32 N maximum thrust, 3,000 s specific impulse, and 3,534 days of flight time.

### Cartesian workflow without CasADi

In `run_transfer.m`, set `coordinates = "cartesian"` and `cartesianBackend = "symbolic"`, then run the script. The required generated MATLAB functions are already included. Regenerating those functions with `buildAll()` requires Symbolic Math Toolbox; running the included functions does not.

## Repository structure

| Path | Purpose |
| --- | --- |
| `run_transfer.m` | One transfer solve, continuation, and figures |
| `run_batch.m` | Four formulation/smoothing combinations with seeded trials |
| `benchmark.m` | Dynamics/STM timing and consistency comparisons |
| `Frame Convertions/` | Cartesian, orbital-element, and MEE transformations |
| `Symbolic/` | Equation definitions, smoothing laws, propagation helpers, and build tools |
| `Generated/` | Generated MATLAB functions; rebuild from source rather than hand-editing |
| `Plotting/` | Transfer, throttle, switching, and continuation figures |
| `media/figures/` | README PNG figures and original PDFs |
| `report.pdf` | Derivation and discussion of the method |
| `CITATION.cff` | Software citation metadata |

## Choose settings and modify the model

Configuration is near the top of `run_transfer.m` and `run_batch.m`. Update both scripts when comparing identical physical problems.

| What to change | Settings or source |
| --- | --- |
| Smoothing method | `method = "tanh"` or `"L2-norm"` in the single-run script; `cases` in the batch script |
| Formulation | `coordinates = "cartesian"` or `"mee"` |
| Cartesian backend | `cartesianBackend = "symbolic"` or `"mex"`; MEE currently uses MEX |
| Spacecraft and transfer | `BC.m0`, `params.Isp`, `params.T_max`, `BC.TOF` |
| Departure and arrival states | `r_E`, `v_E`, `r_D`, `v_D` |
| MEE revolution count | `N_rev = 5`; adds full revolutions to the unwrapped terminal longitude |
| Continuation and convergence | `rhoValues`, `shootingTol`, `maxStage1Trials`, `options`, `odeOptions` |
| Smoothing equations | `Symbolic/smoothThrottle.m` |
| Dynamics and derivatives | `Symbolic/buildCartesian.m`, `buildMEE.m`, and their CasADi equivalents |
| Coordinate transformations | `Frame Convertions/` functions |
| Plot styles and displayed quantities | `Plotting/plotContinuationControls.m`, `plotCartesianTransfer.m`, `plotMEETransfer.m` |

Dimensional position and velocity inputs are in km and km/s. The scripts scale states, mass, thrust, and time before solving; retain consistent scaling when changing the physical values. The augmented state has seven physical states and seven costates. A change to that packing must also be reflected in equation generation, shooting residuals, STM propagation, and plotting.

## Continuation, figures, and reproducibility

The single-run script finds an initial costate at ρ = 1, then continues the accepted solution through `10.^-(0:5)`. It reports terminal residuals and creates continuation, control, and transfer figures.

To explore the L2-norm five-revolution example, set these values in `run_transfer.m` and run it:

```matlab
method = "L2-norm";
coordinates = "mee";
N_rev = 5;
```

The single-run initial guesses are random. To reproduce a new experiment, add `rng(seed,"twister")` after the script's `clear` command and record the seed, solver versions, settings, and accepted initial costate. A seed does not guarantee convergence.

The batch script defaults to 100 seeded attempts per case and can take substantial time. It writes `Results/Batch/batchResults.mat` and plots final-mass distributions from completed runs:

```matlab
run("run_batch.m")
```

An existing batch file is analyzed rather than recomputed. Use a new `batchFolder` when changing configuration. If changing `NoOfAttempts`, also update the analysis section's fixed 100-attempt completion-percentage denominator.

Export a selected figure with:

```matlab
exportgraphics(gcf,"transfer.png","Resolution",180)
exportgraphics(gcf,"transfer.pdf","ContentType","vector")
```

## Rebuild after changing equations

The build helpers skip outputs that already exist. Remove the affected generated outputs before rebuilding changed equations:

- For MATLAB equations, regenerate with `buildAll()` (Symbolic Math Toolbox).
- For CasADi equations, regenerate with `buildAllCasadi()`, then use `buildAllCasadiMex(true)` to rebuild existing MEX files.

Generated C, MEX, serialized CasADi functions, and result data are excluded from Git. The included `Generated/*.m` files remain available for direct MATLAB evaluation. The optional `benchmark.m` compares MATLAB, CasADi, C MEX, and finite-difference implementations after the corresponding build steps.

## Citation and reuse

Use [CITATION.cff](CITATION.cff) to cite the software. No DOI has been assigned. See [COPYRIGHT.md](COPYRIGHT.md) for reuse terms; dependencies retain their own licenses.
