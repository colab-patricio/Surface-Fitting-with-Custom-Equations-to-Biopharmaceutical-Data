# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] — 2026-08-15

First public release.

### Added
- `GrecoSurfaceFit.m`: single-file implementation of the Greco interaction
  surface for propofol–remifentanil pharmacodynamics, with a name–value
  interface and no toolbox dependencies.
- Nonlinear least squares for continuous endpoints and Bernoulli maximum
  likelihood for binary endpoints, selected automatically per column.
- Constant and proportional error models for the continuous endpoints;
  proportional is the default, given the multiplicative scatter of the dataset.
- Multi-start Nelder–Mead optimisation with two passes per start and a barrier
  on the Hill slope.
- Likelihood-ratio test of additivity (`alpha = 0`) and profile-likelihood
  interval for `alpha`; Wald intervals for the location parameters.
- Slope profile over `n`, with grid refinement around the coarse minimiser and
  reporting of the cost of a held slope.
- Detection and removal of the contaminated design point.
- Diagnostics: separation check for binary endpoints, residual spread at the two
  ends of the fitted range for continuous ones.
- Figures: fitted surface, isoboles against the additive reference and the
  published curve, collapsed response on the potency score, residuals, and slope
  profiles.
- Console report and `summary` tables of parameters and goodness of fit.

[0.1.0]: https://github.com/<user>/GrecoSurfaceFit/releases/tag/v0.1.0
