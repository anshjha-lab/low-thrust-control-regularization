# Low-Thrust Control Regularization

> Private development repository. This project is being prepared for a possible public release; the code, report, figures, and reuse terms are still under review.

This project compares control-regularization approaches for minimum-fuel low-thrust trajectory design using indirect methods. This snapshot contains the submitted report and MATLAB implementation. README visuals and clean-clone reproduction are being prepared.

## Planned overview

The final README will show a labeled transfer trajectory, a concise comparison of control or switching behavior, and (if useful) a continuation animation. Media will be kept in `media/` with captions, alt text, and source-run notes. Larger MP4 files will be linked from a tagged release.

## Contents

- `MainAnshJha.m` and `MainBatchAnshJha.m`: primary workflows.
- `Frame Convertions/`: coordinate conversion functions.
- `Plotting/`: transfer and continuation plots.
- `Symbolic/`: symbolic dynamics and code-generation scripts.
- `Generated/`: generated MATLAB source used by the workflows.
- `report.pdf`: submitted course report; included for private development and not yet reviewed for public release.

## Requirements and setup

MATLAB, Optimization Toolbox, CasADi for CasADi-based variants, and a compatible compiler for optional MEX generation. CasADi is optional for non-CasADi workflows. Install a version compatible with your MATLAB release and configure its MATLAB interface on the current MATLAB path using your preferred setup; this repository does not assume a particular installation directory.

Review the selected script's settings and build requirements before running. Generated MEX binaries, serialized CasADi functions, result data, and figures are not included. Regenerate required artifacts using scripts in `Symbolic/` after confirming dependencies.

## Citation and release status

See [`CITATION.cff`](CITATION.cff) for provisional software citation metadata. Finalize the version and citation with the first reviewed release. No DOI is assigned yet. No open-source license has been selected; all rights remain reserved while ownership and course-sharing permissions are reviewed.

## Media checklist

- [ ] Labeled trajectory figure with initial and target orbits and units.
- [ ] One or two method-comparison figures with consistent axes and captions.
- [ ] Optional continuation MP4 and compact README GIF preview.
- [ ] Figure-generation scripts and run metadata recorded.

This repository is not ready for public release. Course-sharing approval, third-party rights review, dependencies, and clean-clone reproduction remain to be completed.
