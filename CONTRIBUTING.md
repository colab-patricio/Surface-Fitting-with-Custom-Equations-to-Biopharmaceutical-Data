# Contributing

Issues and pull requests are welcome. This is a small scientific codebase, so a
few conventions keep it coherent.

## Reporting a problem

Please include the MATLAB release, the exact call you made (including any
name–value options), the dataset you used, and the full text of any error or
warning. If the problem is a fit rather than a crash, the printed report and the
relevant figure are usually the fastest way to show it.

## Style

The existing file sets the conventions; the main ones are:

- One public function, everything else a local function with a leading H1 line.
- Comments explain **why** a choice was made, not what the line does. Statistical
  decisions — the estimator, the error model, the held slope, the removal of the
  contaminated row — carry their justification next to the code.
- All estimation goes through `minimiseOver`, so the fit, the profiles and the
  additivity test share one procedure. Please do not add a parallel optimiser.
- Numerical and cosmetic constants belong in `numericSettings` or
  `figureSettings`, not inline and not in the name–value interface.
- New fields on the result struct must also be added to `emptyResult`, or the
  endpoints will not share a field order and `vertcat` will fail.
- Base MATLAB only. A contribution that requires a toolbox will not be merged;
  if a toolbox function is genuinely necessary, propose it in an issue first.

## Changes to the statistics

Changes that alter reported estimates or intervals should say what they change
and why the new behaviour is more defensible, ideally with the before-and-after
numbers for the four endpoints. Parameter recovery against the published
coefficients is the primary check; unweighted goodness of fit is not, for the
reason given in the README.

## Before opening a pull request

- Run `GrecoSurfaceFit()` with defaults and confirm it completes without
  warnings.
- Run it with `'ErrorModel', 'constant'`, `'FixSlopeForBinary', false` and
  `'DropContaminated', false` to confirm the alternative paths still execute.
- Update `CHANGELOG.md` under an *Unreleased* heading.
