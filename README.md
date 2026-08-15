# GrecoSurfaceFit

Greco-type response-surface analysis of propofol–remifentanil pharmacodynamic
interaction in MATLAB, following Kern et al. (*Anesthesiology* 2004; 100:1373–81).

A single self-contained function fits the interaction surface to four surrogate
effect measures — algometry, tetany, sedation and laryngoscopy — reports the
estimated coefficients against the published ones, tests synergy by likelihood
ratio, and draws diagnostic figures.

**The code itself requires base MATLAB only.** The reference dataset ships with
the Curve Fitting Toolbox, but none of that toolbox's functions are called.

---

## The model

The combined potency score and the effect surface are

```
u = C_A/IC50_A + C_B/IC50_B + alpha * (C_A/IC50_A) * (C_B/IC50_B)
E = Emax * u^n / (1 + u^n)
```

where `C_A` is propofol (µg/mL), `C_B` is remifentanil (ng/mL) and `alpha` is the
interaction term: `alpha = 0` is additive, `> 0` synergistic, `< 0` antagonistic.

Estimation is carried out on the scale

```
theta = [log IC50_A, log IC50_B, alpha, log n, log Emax]
```

which keeps the positive quantities positive and leaves `alpha` unconstrained.

### Estimators

| Endpoint type | Columns | Objective |
|---|---|---|
| Continuous | Algometry, Tetany | Nonlinear least squares |
| Binary (0/1) | Sedation, Laryngoscopy | Bernoulli maximum likelihood |

Least squares on 0/1 data drives the slope towards the steepest representable
step and is not consistent, so the binary endpoints are fitted by maximum
likelihood instead. Optimisation is multi-start Nelder–Mead (`fminsearch`), two
passes per start, because the objective has flat curved ridges on which a single
simplex run is unreliable.

### Inference

`alpha`, `n` and `IC50_B` trade off along a ridge of nearly equivalent surfaces,
so the quadratic (Wald) approximation is unreliable for `alpha` and can produce
intervals spanning implausible antagonism. Accordingly:

- **Synergy** is tested by a likelihood-ratio comparison against the additive
  model (`alpha = 0`).
- **`alpha`** is bracketed by a **profile likelihood** interval, which follows the
  ridge instead of approximating it by a parabola.
- **Wald** intervals are reported only for the well-determined location
  parameters, and are labelled as such in the output tables.

Every profile re-optimises all remaining free parameters, `Emax` included.
Holding one of them would produce a conditional slice through the objective
rather than a profile, and would understate the width of the evidence about the
parameter being profiled.

---

## Requirements

- MATLAB R2018b or later (`xline` / `yline` are used in the figures).
- No add-on toolboxes are called by this code. Chi-square tail probabilities and
  quantiles are obtained from `erfc` / `erfcinv`, so the Statistics and Machine
  Learning Toolbox is not needed.
- The **Curve Fitting Toolbox** is required only because the reference dataset
  ships with it; none of its functions are used. See [Dataset](#dataset).

---

## Installation

```matlab
git clone https://github.com/<user>/GrecoSurfaceFit.git
```

```matlab
addpath(genpath('/path/to/GrecoSurfaceFit'));
```

The dataset is located with `which` and `isfile`, so it must sit on the MATLAB
path or in the current working directory. It is **not** part of this repository —
see [Dataset](#dataset) below for where to obtain it or how to generate a
stand-in.

---

## Usage

Defaults reproduce the full analysis:

```matlab
[results, summary] = GrecoSurfaceFit();
```

Common variations:

```matlab
% Quiet run, no figures, tables only
[results, summary] = GrecoSurfaceFit('Verbose', false, 'MakePlots', false);

% Constant-variance error model, for comparison with the default proportional one
results = GrecoSurfaceFit('ErrorModel', 'constant');

% Estimate the Hill slope for the binary endpoints instead of holding it
results = GrecoSurfaceFit('FixSlopeForBinary', false);

% Fewer, larger panels
GrecoSurfaceFit('Panels', {'isoboles', 'residuals'}, 'PanelsPerFigure', 1);

% Keep the planted outlier, to see what it does
results = GrecoSurfaceFit('DropContaminated', false);
```

### Options

| Name | Meaning | Default |
|---|---|---|
| `DataFile` | Dataset name | `'OpioidHypnoticSynergy.txt'` |
| `DropContaminated` | Remove corrupted rows | `true` |
| `EstimateEmax` | Free `Emax` (continuous endpoints only) | `true` |
| `ErrorModel` | `'constant'` or `'proportional'` residual scaling | `'proportional'` |
| `ErrorFloor` | Prediction floor for the proportional error model | `0.05` |
| `FixSlopeForBinary` | Hold `n` at the published value | `true` |
| `BinaryTolerance` | Fraction of `{0,1}` values needed to call a column binary | `0.95` |
| `MaxSlope` | Upper bound on `n` | `200` |
| `Restarts` | Multi-start restarts | `30` |
| `ConfidenceLevel` | Interval coverage | `0.95` |
| `ProfileSlope` | Profile the objective over `n` | `true` |
| `MakePlots` | Draw diagnostic figures | `true` |
| `Panels` | Any of `'surface'`, `'isoboles'`, `'collapsed'`, `'residuals'` | all four |
| `PanelsPerFigure` | Panels per figure, 1 to 4 | `2` |
| `Verbose` | Print the console report | `true` |
| `RandomSeed` | Seed for restart jitter | `42` |

Numerical and cosmetic constants that are not part of the interface live in
`numericSettings()` and `figureSettings()`. They are reachable as `cfg.Numeric`
and `cfg.Figure` but are deliberately not exposed as name–value options.

---

## Output

### `results` — struct array, one element per endpoint

| Field | Contents |
|---|---|
| `name`, `spec` | Endpoint label and published reference coefficients |
| `theta`, `estimate` | Fitted parameters, on the estimation scale and in natural units `[IC50A, IC50B, alpha, n, Emax]` |
| `waldLow`, `waldHigh` | Wald bounds, in natural units |
| `alphaLow`, `alphaHigh` | Profile-likelihood interval for `alpha` (`NaN` where the data do not bound it) |
| `lrAlpha`, `pAlpha` | Likelihood-ratio statistic and p-value against the additive model |
| `fitted`, `resid`, `R2`, `adjR2`, `RMSE` | Goodness of fit (continuous endpoints) |
| `logLik`, `AIC`, `brier`, `accuracy` | Goodness of fit (binary endpoints) |
| `residSDLow`, `residSDHigh`, `varianceRatio` | Residual spread at the two ends of the fitted range |
| `separation` | Overlap of the two response groups on the potency score (binary endpoints) |
| `profile` | Slope profile: grid, statistic, optimum, critical level, cost of the held slope |

### `summary` — reporting tables

- `summary.parameters` — estimates, intervals, published values, LR statistic and p-value.
- `summary.fit` — estimator used and goodness-of-fit statistics.
- `summary.observations`, `summary.gridStep`, `summary.confidence` — design metadata.

### Figures

Per endpoint: fitted surface, isoboles, collapsed response, residuals. Plus one
slope-profile figure across endpoints when `ProfileSlope` is `true`.

Panels are laid out in a single row, so each figure stays legible on canvases
whose height is fixed by the client. Reduce `PanelsPerFigure` for more room per
panel, or pass a subset of `Panels` to draw fewer figures.

The surface and isobole windows are keyed to the fitted isobole rather than to
the full clinical range: under strong synergy the response saturates well inside
that range, and a surface drawn over all of it is a flat plateau with the
transition hidden against the origin. Observations outside the window are
clipped from the surface panel; the collapsed-response and residual panels show
all of them.

Isobole levels are fractions of the fitted `Emax`, so the fitted contour, its
additive reference line and the published curve are all drawn at the same
effect, and the gap between them is the interaction and nothing else.

---

## Dataset

> **The dataset is not included in this repository.**
> `OpioidHypnoticSynergy.txt` ships with the MATLAB **Curve Fitting Toolbox** and
> is MathWorks material, so it cannot be redistributed here. Install that toolbox
> and the file arrives on your MATLAB path, at which point the defaults work as
> written. See [`data/README.md`](data/README.md) for installation and
> troubleshooting.

Check whether you already have it:

```matlab
which OpioidHypnoticSynergy.txt
% ...\toolbox\curvefit\curvefit\OpioidHypnoticSynergy.txt
```

If that returns nothing, install the toolbox from **Home > Add-Ons > Get Add-Ons**
inside MATLAB and search for *Curve Fitting Toolbox*. It is a licensed MathWorks
product: it is included in campus-wide academic licences, and otherwise has to be
purchased or added to an existing licence. Nothing in `GrecoSurfaceFit` calls a
toolbox function — the dependency is on the data file alone, and any other file
with the columns below can be passed through `'DataFile'` instead.

`GrecoSurfaceFit` reads the file named by `DataFile` with `importdata`, so it
expects a whitespace- or tab-delimited text file with a single header row and
numeric data below it. The header names become the table variable names, and
these six are required:

| Column | Units / coding |
|---|---|
| `Propofol` | µg/mL |
| `Remifentanil` | ng/mL |
| `Algometry` | continuous, 0 to 1 |
| `Tetany` | continuous, 0 to 1 |
| `Sedation` | binary, 0 or 1 |
| `Laryingoscopy` | binary, 0 or 1 |

`Laryingoscopy` is misspelled in the dataset. The spelling is preserved on read
and corrected for every label in the reports and figures, so a mistake in a data
file does not propagate to every axis of every plot.

```
Propofol  Remifentanil  Algometry  Tetany  Sedation  Laryingoscopy
0.50      0.10          0.0123     0.0091  0         0
...
```

### Caveats that qualify every number this script prints

`OpioidHypnoticSynergy.txt` is a **teaching dataset derived from the published
equations**, not the raw volunteer measurements. Three properties matter for
interpretation.

**1. The binary columns are deterministic thresholdings, not Bernoulli draws.**
Responses are perfectly monotone across the design grid. They do determine a
slope — the profile likelihood has a clear interior minimum — but it is the
steepness of the thresholding step, not of the underlying pharmacodynamic curve,
and it lands an order of magnitude above the published value. The slope is
therefore held at its published value by default, leaving the level curve, which
the data do inform, to be estimated. The report states how far the held slope
sits from the profile optimum, in the units of the profile statistic, so the size
of that concession is visible in the printed output and not only in the figures.
Likelihood quantities for these endpoints are quasi-likelihoods: read them
descriptively rather than as calibrated inference, and report the 50% isobole
with a band of half a grid step rather than individual coefficients.

**2. One row duplicates a design point with all four responses corrupted.** It is
a planted outlier. It is detected and removed rather than downweighted, because
robust weighting also masks the legitimate residuals of the remaining
observations and inflates reported goodness of fit. Note that the screen sees
corruption only through the binary columns; a row corrupted in the continuous
columns alone would survive it.

**3. Residual scatter in the continuous columns grows with the fitted level** —
about 0.004 near zero against about 0.10 at the plateau, a ratio near 25. The
noise is multiplicative, so the default error model is proportional. Fitting
under constant variance lets the plateau observations dominate the sum of squares
and biases the slope upwards; the proportional fit recovers all four published
coefficients for both continuous endpoints, and the recovery is insensitive to
`ErrorFloor` over a tenfold range.

Reported r-squared values are consequently **not comparable** with the values in
the paper, which come from volunteer data. They must also **not** be used to
choose between error models: an unweighted criterion is exactly what the constant
error model minimises, so it favours that model by construction. Judge the error
model by parameter recovery and by residual structure instead.

---

## Reference

Kern SE, Xie G, White JL, Egan TD. Opioid-hypnotic synergy: a response surface
analysis of propofol-remifentanil pharmacodynamic interaction in volunteers.
*Anesthesiology* 2004; 100:1373–81.

Published coefficients used as starting values and as the reference for
comparison:

| Endpoint | IC50 propofol | IC50 remifentanil | alpha | n | R² (paper) |
|---|---|---|---|---|---|
| Algometry | 4.16 | 8.84 | 8.20 | 8.34 | 0.72 |
| Tetany | 4.57 | 21.30 | 14.70 | 6.00 | 0.71 |
| Sedation | 1.80 | 12.50 | 5.10 | 3.76 | 0.73 |
| Laryngoscopy | 5.60 | 48.90 | 33.20 | 2.20 | 0.59 |

---

## Citing this code

See [`CITATION.cff`](CITATION.cff). Please cite the original paper as well when
reporting results obtained with this implementation.

## License

[MIT](LICENSE).

## Disclaimer

Research and teaching software. It is not a medical device and must not be used
to guide clinical dosing.
