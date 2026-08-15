function [results, summary] = GrecoSurfaceFit(varargin)
%GRECOSURFACEFIT  Propofol-remifentanil pharmacodynamic interaction surfaces.
%
%   [RESULTS, SUMMARY] = GRECOSURFACEFIT() fits the Greco-type interaction
%   surface used by Kern et al. to the four surrogate effect measures in
%   OpioidHypnoticSynergy.txt and returns a struct array of per-endpoint
%   results together with summary tables.
%
%   [...] = GRECOSURFACEFIT('Name', Value, ...) overrides the defaults
%   listed under "Options" below.
%
%   MODEL
%     u = C_A/IC50_A + C_B/IC50_B + alpha * (C_A/IC50_A) * (C_B/IC50_B)
%     E = Emax * u^n / (1 + u^n)
%
%   alpha is the interaction term: 0 is additive, > 0 synergistic and < 0
%   antagonistic. Parameters are estimated on the scale
%   theta = [log IC50_A, log IC50_B, alpha, log n, log Emax], which keeps
%   the positive quantities positive and leaves alpha unconstrained.
%
%   ESTIMATORS
%     Continuous endpoints (algometry, tetany) are fitted by nonlinear
%     least squares. Binary endpoints (sedation, laryngoscopy) are fitted
%     by Bernoulli maximum likelihood; least squares on 0/1 data drives the
%     slope towards the steepest representable step and is not consistent.
%
%   INFERENCE
%     alpha, n and IC50_B trade off along a ridge of nearly equivalent
%     surfaces, so the quadratic (Wald) approximation is unreliable for
%     alpha and can yield intervals spanning implausible antagonism.
%     Synergy is therefore tested by a likelihood-ratio comparison against
%     the additive model (alpha = 0), and alpha is bracketed by a profile
%     likelihood interval. Wald intervals are reported for the
%     well-determined location parameters and labelled as such.
%
%     Every profile re-optimises all remaining free parameters, Emax
%     included. Holding one of them would produce a conditional slice
%     through the objective rather than a profile, and would understate
%     the width of the evidence about the parameter being profiled.
%
%   DATASET CAVEATS
%     OpioidHypnoticSynergy.txt is a teaching dataset derived from the
%     published equations, not the raw volunteer measurements. Three
%     properties matter for interpretation:
%
%       * The binary columns are deterministic thresholdings rather than
%         Bernoulli draws (responses are perfectly monotone across the
%         design grid). They do determine a slope - the profile likelihood
%         has a clear interior minimum - but it is the steepness of the
%         thresholding step, not of the underlying pharmacodynamic curve,
%         and it lands an order of magnitude above the published value.
%         The slope is therefore held at its published value by default,
%         leaving the level curve, which the data do inform, to be
%         estimated. The report states how far the held slope sits from
%         the profile optimum, in the units of the profile statistic, so
%         the size of that concession is visible in the printed output and
%         not only in the figures. Likelihood quantities for these
%         endpoints are quasi-likelihoods: read them descriptively rather
%         than as calibrated inference.
%
%       * One row duplicates a design point with all four responses
%         corrupted. It is a planted outlier; it is detected and removed
%         rather than downweighted, because robust weighting also masks
%         the legitimate residuals of the remaining observations and
%         inflates reported goodness of fit.
%
%       * Residual scatter in the continuous columns grows with the fitted
%         level: about 0.004 near zero against about 0.10 at the plateau,
%         a ratio near 25. The noise is multiplicative, so the default
%         error model is proportional. Fitting under constant variance
%         lets the plateau observations dominate the sum of squares and
%         biases the slope upwards; the proportional fit recovers all four
%         published coefficients for both continuous endpoints, and the
%         recovery is insensitive to ErrorFloor over a tenfold range.
%
%     Reported r-squared values are consequently not comparable with the
%     values in the paper, which come from volunteer data.
%
%   OPTIONS
%     DataFile          Dataset name.                  'OpioidHypnoticSynergy.txt'
%     DropContaminated  Remove corrupted rows.         true
%     EstimateEmax      Free Emax (continuous only).   true
%     ErrorModel        'constant' or 'proportional'
%                       residual scaling (continuous). 'proportional'
%     ErrorFloor        Prediction floor used by the
%                       proportional error model.       0.05
%     FixSlopeForBinary Hold n at published value.     true
%     BinaryTolerance   Fraction of {0,1} values.      0.95
%     MaxSlope          Upper bound on n.              200
%     Restarts          Multi-start restarts.          30
%     ConfidenceLevel   Interval coverage.             0.95
%     ProfileSlope      Profile the objective over n.  true
%     MakePlots         Draw diagnostic figures.       true
%     Panels            Which panels to draw, any of
%                       'surface', 'isoboles',
%                       'collapsed', 'residuals'.      all four
%     PanelsPerFigure   Panels per figure, 1 to 4.     2
%     Verbose           Print a report.                true
%     RandomSeed        Seed for restart jitter.       42
%
%   Numerical and cosmetic constants that are not part of the interface
%   live in numericSettings() and figureSettings(); they are reachable as
%   cfg.Numeric and cfg.Figure but are deliberately not name-value options.
%
%   FIGURES
%     Panels are laid out in a single row, so each figure stays legible on
%     canvases whose height is fixed by the client. Reduce PanelsPerFigure
%     for more room per panel, or pass a subset of Panels to draw fewer
%     figures; drawing every panel for every endpoint produces more figures
%     than some clients will display at once.
%
%     The surface and isobole windows are keyed to the fitted isobole
%     rather than to the full clinical range. Under strong synergy the
%     response saturates well inside that range, so a surface drawn over
%     all of it is a flat plateau with the transition hidden against the
%     origin. Observations outside the window are clipped from the surface
%     panel; the collapsed-response and residual panels show all of them.
%
%     Isobole levels are fractions of the fitted Emax, so the fitted
%     contour, its additive reference line and the published curve are all
%     drawn at the same effect and the gap between them is the interaction
%     and nothing else.
%
%   REFERENCE
%     Kern SE, Xie G, White JL, Egan TD. Opioid-hypnotic synergy: a
%     response surface analysis of propofol-remifentanil pharmacodynamic
%     interaction in volunteers. Anesthesiology 2004; 100:1373-81.
%
%   Requires base MATLAB only.

cfg = parseOptions(varargin{:});
rng(cfg.RandomSeed);

data  = loadDataset(cfg);
specs = publishedReference();

collected = cell(numel(specs), 1);
for k = 1:numel(specs)
    collected{k} = fitEndpoint(data, specs(k), cfg);
end
results = vertcat(collected{:});
summary = summarise(results, data, cfg);

if cfg.Verbose
    printReport(results, summary, data);
end

if cfg.MakePlots
    for k = 1:numel(results)
        plotEndpoint(results(k), data, cfg);
    end
    if cfg.ProfileSlope
        plotSlopeProfiles(results, cfg);
    end
end
end

%% ===================================================================
%  Configuration
%  ===================================================================

function cfg = parseOptions(varargin)
%PARSEOPTIONS  Validate the public interface and attach derived settings.
p = inputParser();
p.FunctionName = 'GrecoSurfaceFit';
p.addParameter('DataFile', 'OpioidHypnoticSynergy.txt', @(x) ischar(x) || isstring(x));
p.addParameter('DropContaminated',  true, @islogical);
p.addParameter('EstimateEmax',      true, @islogical);
p.addParameter('ErrorModel', 'proportional', ...
    @(x) any(strcmpi(x, {'constant', 'proportional'})));
p.addParameter('ErrorFloor',        0.05, @(x) isscalar(x) && x > 0);
p.addParameter('FixSlopeForBinary', true, @islogical);
p.addParameter('BinaryTolerance',   0.95, @(x) isscalar(x) && x > 0.5 && x <= 1);
p.addParameter('MaxSlope',          200,  @(x) isscalar(x) && x > 1);
p.addParameter('Restarts',          30,   @(x) isscalar(x) && x >= 0);
p.addParameter('ConfidenceLevel',   0.95, @(x) isscalar(x) && x > 0 && x < 1);
p.addParameter('ProfileSlope',      true, @islogical);
p.addParameter('MakePlots',         true, @islogical);
p.addParameter('Panels', {'surface', 'isoboles', 'collapsed', 'residuals'}, ...
    @(x) iscellstr(x) || isstring(x)); %#ok<ISCLSTR>
p.addParameter('PanelsPerFigure',   2, @(x) isscalar(x) && x >= 1 && x <= 4);
p.addParameter('Verbose',           true, @islogical);
p.addParameter('RandomSeed',        42,   @isscalar);
p.parse(varargin{:});

cfg = deriveSettings(p.Results);
end

% -------------------------------------------------------------------
function cfg = deriveSettings(cfg)
%DERIVESETTINGS  Normalise user input and add everything computed from it.
cfg.DataFile   = char(cfg.DataFile);
cfg.ErrorModel = lower(char(cfg.ErrorModel));
cfg.Panels     = cellstr(cfg.Panels);

cfg.CriticalChi2   = chi2InverseOneDof(cfg.ConfidenceLevel);
cfg.CriticalNormal = sqrt(2) * erfcinv(1 - cfg.ConfidenceLevel);

% Concentrations beyond which the combination is not clinically meaningful:
% propofol ug/mL, remifentanil ng/mL. Caps every plotting window.
cfg.ClinicalRange = [14, 60];

cfg.Numeric = numericSettings(cfg);
cfg.Figure  = figureSettings();
cfg.Optim   = optimset('Display', 'off', 'MaxFunEvals', 2e5, 'MaxIter', 2e5, ...
                       'TolX', 1e-9, 'TolFun', 1e-10);
end

% -------------------------------------------------------------------
function s = numericSettings(cfg)
%NUMERICSETTINGS  Constants of the estimation and inference machinery.
s.BarrierWeight        = 1e6;    % penalty enforcing n <= MaxSlope
s.ObjectivePenalty     = 1e12;   % value returned for a non-finite objective
s.ProbabilityClamp     = 1e-9;   % keeps log(p) and log(1-p) finite
s.MaxBracketExpansions = 12;     % doublings while bracketing a profile bound
s.MaxBisections        = 40;
s.BisectionTolerance   = 1e-4;   % relative to the point estimate
s.JacobianStep         = 1e-6;   % central-difference steps, relative
s.HessianStep          = 1e-4;
s.ConditionFloor       = 1e-12;  % rcond below this is reported as weak
s.ResidualBins         = [0.2, 0.8];  % fitted levels defining "near 0"/"near 1"

% Slope profile. The coarse grid spans the whole admissible range so the
% shape is visible; the refinement resolves the neighbourhood of the
% minimum, where the objective can rise by two orders of magnitude within
% one coarse step. Without it the plotted profile is an interpolation
% between three points and its crossing of the critical level is an
% artefact of that interpolation.
s.SlopeProfileFloor    = 0.5;
s.SlopeProfileCeiling  = cfg.MaxSlope * 1.5;  % past the barrier, to show the rise
s.SlopeProfilePoints   = 40;
s.SlopeProfileRefine   = 25;
end

% -------------------------------------------------------------------
function s = figureSettings()
%FIGURESETTINGS  Constants of the diagnostic figures.
s.GridPoints    = 160;             % prediction grid, per axis
s.IsoboleLevels = [0.50, 0.95];    % as fractions of Emax
s.SurfaceMargin = 1.60;            % window, in units of the 50% intercepts
s.IsoboleMargin = 1.35;            % window, in units of the largest isobole
s.PanelWidth    = 620;
s.PanelHeight   = 480;
s.ProfileZoom   = 10;              % show the profile up to this many criticals

s.Colour = struct( ...
    'Fitted',    [0.00 0.45 0.74], ...
    'Additive',  [0.85 0.33 0.10], ...
    'Published', [0.35 0.35 0.35], ...
    'Model',     [0.85 0.15 0.15], ...
    'Marker',    [0.25 0.25 0.25], ...
    'Highlight', [0.47 0.25 0.80]);
end

%% ===================================================================
%  Data
%  ===================================================================

function specs = publishedReference()
%PUBLISHEDREFERENCE  Coefficients reported by Kern et al. (2004).
%   Column is the variable name in the dataset, Name is the label used in
%   reports and figures. They differ because the dataset misspells
%   laryngoscopy, and a spelling mistake in a data file should not
%   propagate to every axis of every figure.
specs = struct( ...
    'Column', {'Algometry', 'Tetany', 'Sedation', 'Laryingoscopy'}, ...
    'Name',   {'Algometry', 'Tetany', 'Sedation', 'Laryngoscopy' }, ...
    'IC50A',  {4.16,  4.57,  1.80,  5.60 }, ...   % propofol,     ug/mL
    'IC50B',  {8.84,  21.30, 12.50, 48.90}, ...   % remifentanil, ng/mL
    'Alpha',  {8.20,  14.70, 5.10,  33.20}, ...
    'Slope',  {8.34,  6.00,  3.76,  2.20 }, ...
    'R2',     {0.72,  0.71,  0.73,  0.59 });
end

% -------------------------------------------------------------------
function data = loadDataset(cfg)
%LOADDATASET  Read the dataset, screen it and package the predictors.
assert(~isempty(which(cfg.DataFile)) || isfile(cfg.DataFile), ...
    'GrecoSurfaceFit:MissingData', ...
    'Dataset "%s" was not found on the MATLAB path.', cfg.DataFile);

raw = importdata(cfg.DataFile);
T   = array2table(raw.data, 'VariableNames', raw.textdata);

contaminated = contaminatedRows(T, cfg);

data.Contaminated = T(contaminated, :);
data.Dropped      = cfg.DropContaminated && any(contaminated);
if data.Dropped
    T = T(~contaminated, :);
end

data.Table    = T;
data.CA       = T.Propofol;
data.CB       = T.Remifentanil;
data.N        = height(T);
data.GridStep = [designRatio(T.Propofol), designRatio(T.Remifentanil)];
end

% -------------------------------------------------------------------
function mask = contaminatedRows(T, cfg)
%CONTAMINATEDROWS  Rows whose nominally binary responses are neither 0 nor 1.
%   This screen sees corruption only through the binary columns; a row
%   corrupted in the continuous columns alone would survive it.
columns = {publishedReference().Column};
binary  = columns(cellfun(@(v) isBinaryColumn(T.(v), cfg.BinaryTolerance), columns));

mask = false(height(T), 1);
for k = 1:numel(binary)
    mask = mask | ~ismember(T.(binary{k}), [0 1]);
end
end

% -------------------------------------------------------------------
function tf = isBinaryColumn(z, tolerance)
%ISBINARYCOLUMN  True when a response is 0/1 apart from a few stray values.
z  = z(~isnan(z));
tf = mean(ismember(z, [0 1])) >= tolerance && min(z) >= 0 && max(z) <= 1;
end

% -------------------------------------------------------------------
function ratio = designRatio(x)
%DESIGNRATIO  Median multiplicative spacing of a geometric design grid.
v = unique(x(x > 0));
if numel(v) < 2
    ratio = NaN;
else
    ratio = median(v(2:end) ./ v(1:end-1));
end
end

%% ===================================================================
%  Model
%  ===================================================================

function u = potencyScore(theta, CA, CB)
%POTENCYSCORE  Combined normalised potency, including the interaction term.
u = CA ./ exp(theta(1)) + CB ./ exp(theta(2)) ...
    + theta(3) .* (CA ./ exp(theta(1))) .* (CB ./ exp(theta(2)));
u = max(u, 0);   % strong antagonism could otherwise drive u negative
end

% -------------------------------------------------------------------
function E = grecoSurface(theta, CA, CB)
%GRECOSURFACE  Effect predicted by the interaction model.
%   Evaluated as Emax/(1 + u^-n) so that u = 0 yields exactly 0 and large u
%   saturates at Emax without an Inf/Inf indeterminate form.
E = exp(theta(5)) ./ (1 + potencyScore(theta, CA, CB) .^ (-exp(theta(4))));
E(~isfinite(E)) = exp(theta(5));
end

% -------------------------------------------------------------------
function u = effectScale(fraction, n)
%EFFECTSCALE  Potency score at which the model attains FRACTION of Emax.
%   Inverts E/Emax = u^n/(1 + u^n). Under additivity the isobole for that
%   fraction is the straight line through u * IC50_A and u * IC50_B, which
%   is what makes this the common reference for fitted and published
%   curves alike.
u = (fraction ./ (1 - fraction)) .^ (1 ./ n);
end

%% ===================================================================
%  Objectives
%  ===================================================================

function residual = scaledResidual(theta, CA, CB, z, cfg)
%SCALEDRESIDUAL  Residual vector on the scale the objective minimises.
%   'constant' assumes homoscedastic error. 'proportional' divides each
%   residual by its predicted value (floored, so predictions near zero do
%   not dominate), which suits responses whose scatter grows with the
%   level. Point estimates are consistent either way; the choice governs
%   the intervals and the likelihood-ratio statistics.
prediction = grecoSurface(theta, CA, CB);
residual   = z - prediction;
if strcmp(cfg.ErrorModel, 'proportional')
    residual = residual ./ max(prediction, cfg.ErrorFloor);
end
end

% -------------------------------------------------------------------
function sse = residualSumOfSquares(theta, CA, CB, z, cfg)
%RESIDUALSUMOFSQUARES  Objective for the continuous endpoints.
sse = sum(scaledResidual(theta, CA, CB, z, cfg) .^ 2);
sse = guardObjective(sse, cfg);
end

% -------------------------------------------------------------------
function nll = bernoulliDeviance(theta, CA, CB, z, cfg)
%BERNOULLIDEVIANCE  Negative log-likelihood for 0/1 responses.
clamp = cfg.Numeric.ProbabilityClamp;
p     = min(max(grecoSurface(theta, CA, CB), clamp), 1 - clamp);
nll   = -sum(z .* log(p) + (1 - z) .* log(1 - p));
nll   = guardObjective(nll, cfg);
end

% -------------------------------------------------------------------
function value = guardObjective(value, cfg)
%GUARDOBJECTIVE  Replace a non-finite objective by a large finite penalty,
%   so the simplex retreats from the region instead of stalling on NaN.
if ~isfinite(value)
    value = cfg.Numeric.ObjectivePenalty;
end
end

% -------------------------------------------------------------------
function obj = objectiveFor(isBinary, CA, CB, z, cfg)
%OBJECTIVEFOR  The objective appropriate to one endpoint, as a closure.
if isBinary
    obj = @(theta) bernoulliDeviance(theta, CA, CB, z, cfg);
else
    obj = @(theta) residualSumOfSquares(theta, CA, CB, z, cfg);
end
end

%% ===================================================================
%  Estimation
%  ===================================================================

function r = fitEndpoint(data, spec, cfg)
%FITENDPOINT  Estimate one interaction surface and its diagnostics.
r          = emptyResult();
r.name     = spec.Name;
r.spec     = spec;
r.z        = data.Table.(spec.Column);
r.isBinary = isBinaryColumn(r.z, cfg.BinaryTolerance);

theta0 = [log(spec.IC50A), log(spec.IC50B), spec.Alpha, log(spec.Slope), 0];
free   = freeParameters(r.isBinary, cfg);

r.freeIdx    = free;
r.nFree      = numel(free);
r.slopeFixed = ~ismember(4, free);
r.emaxFree   =  ismember(5, free);
r.estimator  = pick(r.isBinary, 'Bernoulli MLE', 'NLS');

obj = objectiveFor(r.isBinary, data.CA, data.CB, r.z, cfg);
[r.theta, r.objective, r.exitflag] = multiStart(obj, theta0, free, cfg);
r.estimate = backTransform(r.theta);

[r.waldLow, r.waldHigh] = waldIntervals(obj, r.theta, free, r.isBinary, r.z, data, cfg);
[r.lrAlpha, r.pAlpha]   = additivityTest(obj, r.theta, free, r.isBinary, ...
                                         numel(r.z), r.objective, cfg);
[r.alphaLow, r.alphaHigh] = profileInterval(obj, r.theta, free, 3, r.isBinary, ...
                                            numel(r.z), r.objective, cfg);

r = appendFitStatistics(r, data, cfg);

if r.isBinary
    r.separation = separationDiagnostic(data.CA, data.CB, r.z, r.theta);
end
if cfg.ProfileSlope
    r.profile = profileSlope(r, data, cfg);
end
end

% -------------------------------------------------------------------
function free = freeParameters(isBinary, cfg)
%FREEPARAMETERS  Indices of theta that are estimated rather than held.
if isBinary
    % Thresholded responses determine the steepness of the threshold step,
    % not of the pharmacodynamic curve; holding n at the published value
    % keeps the level curve estimable and the estimates interpretable.
    % Emax is not free either: a probability saturates at one.
    free = pick(cfg.FixSlopeForBinary, 1:3, 1:4);
    return
end
free = pick(cfg.EstimateEmax, 1:5, 1:4);
end

% -------------------------------------------------------------------
function [theta, fval, exitflag] = multiStart(obj, theta0, free, cfg)
%MULTISTART  Repeated Nelder-Mead from perturbed starting values.
%   The objective has flat, curved ridges, so a single simplex run from a
%   single start is unreliable.
bounded = @(full) obj(full) + ...
    cfg.Numeric.BarrierWeight * max(0, full(4) - log(cfg.MaxSlope)) ^ 2;

bestF    = Inf;
bestX    = theta0(free);
exitflag = 0;

for restart = 0:cfg.Restarts
    start = pick(restart == 0, theta0(free), jitterStart(theta0, free));
    [f, x, flag] = minimiseOver(bounded, theta0, free, start, cfg);
    if isfinite(f) && f < bestF
        bestF    = f;
        bestX    = x;
        exitflag = flag;
    end
end

theta = insert(theta0, free, bestX);
fval  = obj(theta);
end

% -------------------------------------------------------------------
function [fval, x, exitflag] = minimiseOver(obj, template, idx, start, cfg)
%MINIMISEOVER  Minimise OBJ over the entries of TEMPLATE selected by IDX.
%   Two passes: the second restarts the simplex at the first one's answer,
%   which is how fminsearch escapes the collapsed simplex it tends to end
%   on. Every optimisation in this file goes through here, so the fitting,
%   the profiles and the additivity test all use the same procedure.
if isempty(idx)
    fval     = obj(template);
    x        = [];
    exitflag = 1;
    return
end

target       = @(v) obj(insert(template, idx, v));
x            = fminsearch(target, start, cfg.Optim);
[x, fval, exitflag] = fminsearch(target, x, cfg.Optim);
end

% -------------------------------------------------------------------
function start = jitterStart(theta0, free)
%JITTERSTART  Perturb the full parameter vector, then select the free part.
perturbed      = theta0;
perturbed(1:2) = perturbed(1:2) + 0.6 * randn(1, 2);   % log IC50s
perturbed(3)   = perturbed(3)   * exp(0.8 * randn);    % alpha
perturbed(4)   = perturbed(4)   + 0.6 * randn;         % log n
perturbed(5)   = perturbed(5)   + 0.2 * randn;         % log Emax
start = perturbed(free);
end

% -------------------------------------------------------------------
function full = insert(template, idx, values)
%INSERT  Copy of TEMPLATE with the entries at IDX replaced by VALUES.
full      = template;
full(idx) = values;
end

% -------------------------------------------------------------------
function est = backTransform(theta)
%BACKTRANSFORM  Natural units: [IC50A, IC50B, alpha, n, Emax].
est = [exp(theta(1)), exp(theta(2)), theta(3), exp(theta(4)), exp(theta(5))];
end

%% ===================================================================
%  Inference
%  ===================================================================

function [low, high] = waldIntervals(obj, theta, free, isBinary, z, data, cfg)
%WALDINTERVALS  Curvature-based intervals on the estimated parameters.
%   Adequate for the well-determined location parameters; alpha is
%   bracketed separately by profile likelihood. Held parameters get a
%   standard error of zero, so their interval collapses to the point.
if isBinary
    hessian = numericalHessian(@(x) obj(insert(theta, free, x)), theta(free), cfg);
    covar   = pseudoInverse(hessian, cfg);
else
    residual = @(x) scaledResidual(insert(theta, free, x), data.CA, data.CB, z, cfg);
    jacobian = numericalJacobian(residual, theta(free), cfg);
    sigma2   = obj(theta) / max(numel(z) - numel(free), 1);
    covar    = sigma2 * pseudoInverse(jacobian' * jacobian, cfg);
end

stderr       = zeros(1, 5);
stderr(free) = sqrt(max(diag(covar), 0))';

low  = backTransform(theta - cfg.CriticalNormal * stderr);
high = backTransform(theta + cfg.CriticalNormal * stderr);
end

% -------------------------------------------------------------------
function [stat, pValue] = additivityTest(obj, theta, free, isBinary, N, fHat, cfg)
%ADDITIVITYTEST  Likelihood-ratio test of H0: alpha = 0 (additive surface).
others = setdiff(free, 3);
f0     = minimiseOver(obj, insert(theta, 3, 0), others, theta(others), cfg);

stat   = likelihoodRatioStatistic(f0, fHat, isBinary, N);
pValue = chi2TailOneDof(stat);
end

% -------------------------------------------------------------------
function stat = likelihoodRatioStatistic(fConstrained, fFull, isBinary, N)
%LIKELIHOODRATIOSTATISTIC  Deviance difference on a common chi-square scale.
%   Vectorised over FCONSTRAINED so a whole profile can be rescaled at once.
if isBinary
    stat = 2 * (fConstrained - fFull);                              % log-likelihoods
else
    stat = N * log(max(fConstrained, eps) ./ max(fFull, eps));      % Gaussian NLS
end
stat = max(stat, 0);
end

% -------------------------------------------------------------------
function [low, high] = profileInterval(obj, theta, free, idx, isBinary, N, fHat, cfg)
%PROFILEINTERVAL  Likelihood-based interval for one parameter.
%   Follows the ridge instead of approximating it by a parabola, so the
%   interval stays inside the region the data actually support.
statAt = @(value) profileStatistic(obj, theta, free, idx, value, isBinary, N, fHat, cfg);
scale  = max(abs(theta(idx)), 1);
low    = searchCrossing(statAt, theta(idx), -scale, cfg);
high   = searchCrossing(statAt, theta(idx), +scale, cfg);
end

% -------------------------------------------------------------------
function stat = profileStatistic(obj, theta, free, idx, value, isBinary, N, fHat, cfg)
%PROFILESTATISTIC  Objective re-optimised with one parameter held fixed.
others = setdiff(free, idx);
f      = minimiseOver(obj, insert(theta, idx, value), others, theta(others), cfg);
stat   = likelihoodRatioStatistic(f, fHat, isBinary, N);
end

% -------------------------------------------------------------------
function bound = searchCrossing(statAt, centre, step, cfg)
%SEARCHCROSSING  Expand outwards to bracket the critical level, then bisect.
%   Returns NaN when the objective never crosses the threshold, which means
%   the data do not bound the parameter on that side. Bisection assumes the
%   profile is monotone between the centre and the bracket, which holds for
%   a well-behaved profile and is the usual caveat of this construction.
critical  = cfg.CriticalChi2;
outer     = centre;
bracketed = false;

for k = 1:cfg.Numeric.MaxBracketExpansions
    outer = centre + step * 2 ^ (k - 1);
    if statAt(outer) > critical
        bracketed = true;
        break
    end
end
if ~bracketed
    bound = NaN;
    return
end

inner     = centre;
tolerance = cfg.Numeric.BisectionTolerance * max(1, abs(centre));
for k = 1:cfg.Numeric.MaxBisections
    mid = 0.5 * (inner + outer);
    if statAt(mid) > critical
        outer = mid;
    else
        inner = mid;
    end
    if abs(outer - inner) < tolerance
        break
    end
end
bound = 0.5 * (inner + outer);
end

% -------------------------------------------------------------------
function sep = separationDiagnostic(CA, CB, z, theta)
%SEPARATIONDIAGNOSTIC  Overlap of the two response groups on the potency
%   score. Complete separation means the slope is not identifiable.
u  = potencyScore(theta, CA, CB);
u0 = u(z < 0.5);
u1 = u(z >= 0.5);
if isempty(u0) || isempty(u1)
    sep = struct('complete', false, 'nOverlap', NaN, 'gap', NaN);
    return
end
sep.complete = max(u0) < min(u1);
sep.nOverlap = sum(u0 >= min(u1)) + sum(u1 <= max(u0));
sep.gap      = min(u1) - max(u0);
end

%% ===================================================================
%  Slope profile
%  ===================================================================

function profile = profileSlope(r, data, cfg)
%PROFILESLOPE  Objective as a function of n, other free parameters re-optimised.
%   Every parameter the fit itself estimated is re-optimised at each n,
%   Emax included. Holding Emax would make this a conditional slice rather
%   than a profile and would exaggerate how sharply the data pin n.
%
%   The profile is referenced to the best value attained anywhere on the
%   grid, not to the reported fit: when n is held at a published value the
%   fit is not the maximum, and referencing to it would clip every point
%   that improves on it and hide where the evidence about n actually ends.
%   PROFILE.ATFITTED is the gap between the two, which is exactly the cost
%   of holding the slope.
num    = cfg.Numeric;
obj    = objectiveFor(r.isBinary, data.CA, data.CB, r.z, cfg);
others = setdiff(r.freeIdx, 4);

coarse       = logspace(log10(num.SlopeProfileFloor), ...
                        log10(num.SlopeProfileCeiling), num.SlopeProfilePoints);
coarseValues = evaluateSlopeProfile(obj, r.theta, others, coarse, cfg);

fine       = refinementGrid(coarse, coarseValues, num.SlopeProfileRefine);
fineValues = evaluateSlopeProfile(obj, r.theta, others, fine, cfg);

[profile.n, order] = sort([coarse, fine]);
values             = [coarseValues, fineValues];
values             = values(order);

reference  = min([values, r.objective]);
[~, best]  = min(values);

profile.stat     = likelihoodRatioStatistic(values, reference, r.isBinary, numel(r.z));
profile.atFitted = likelihoodRatioStatistic(r.objective, reference, r.isBinary, numel(r.z));
profile.optimum  = profile.n(best);
profile.critical = cfg.CriticalChi2;
profile.range    = [min(profile.n), max(profile.n)];
profile.label    = pick(r.isBinary, '2\Deltalog-likelihood', 'N\cdotlog(SSE/SSE_{min})');
end

% -------------------------------------------------------------------
function values = evaluateSlopeProfile(obj, theta, others, nValues, cfg)
%EVALUATESLOPEPROFILE  Minimise the objective at each fixed slope.
values = zeros(1, numel(nValues));
for k = 1:numel(nValues)
    values(k) = minimiseOver(obj, insert(theta, 4, log(nValues(k))), ...
                             others, theta(others), cfg);
end
end

% -------------------------------------------------------------------
function grid = refinementGrid(coarse, values, nPoints)
%REFINEMENTGRID  Interior points spanning the coarse minimiser's neighbours.
%   The endpoints are dropped because they are already coarse grid points.
[~, k] = min(values);
lo = coarse(max(k - 1, 1));
hi = coarse(min(k + 1, numel(coarse)));

if nPoints < 1 || ~(hi > lo)
    grid = zeros(1, 0);
    return
end
grid = logspace(log10(lo), log10(hi), nPoints + 2);
grid = grid(2:end-1);
end

%% ===================================================================
%  Goodness of fit and reporting
%  ===================================================================

function r = appendFitStatistics(r, data, cfg)
%APPENDFITSTATISTICS  Unweighted goodness of fit on the natural scale.
r.fitted    = grecoSurface(r.theta, data.CA, data.CB);
r.resid     = r.z - r.fitted;
r.residMean = mean(r.resid);
r.residSD   = std(r.resid);

if r.isBinary
    clamp      = cfg.Numeric.ProbabilityClamp;
    p          = min(max(r.fitted, clamp), 1 - clamp);
    r.logLik   = sum(r.z .* log(p) + (1 - r.z) .* log(1 - p));
    r.AIC      = -2 * r.logLik + 2 * r.nFree;
    r.brier    = mean(r.resid .^ 2);
    r.accuracy = mean((r.fitted >= 0.5) == (r.z >= 0.5));
    return
end

sse     = sum(r.resid .^ 2);
sst     = sum((r.z - mean(r.z)) .^ 2);
r.R2    = 1 - sse / sst;
r.adjR2 = 1 - (sse / (numel(r.z) - r.nFree)) / (sst / (numel(r.z) - 1));
r.RMSE  = sqrt(sse / (numel(r.z) - r.nFree));

% Residual spread at the two ends of the fitted range. A large ratio means
% the error is proportional rather than constant, which leaves the
% estimates consistent but misspecifies intervals and likelihood ratios
% computed under a constant-variance assumption.
bins        = cfg.Numeric.ResidualBins;
nearZero    = r.resid(r.fitted < bins(1));
nearPlateau = r.resid(r.fitted > bins(2));
if numel(nearZero) > 2 && numel(nearPlateau) > 2
    r.residSDLow    = std(nearZero);
    r.residSDHigh   = std(nearPlateau);
    r.varianceRatio = r.residSDHigh / max(r.residSDLow, eps);
end
end

% -------------------------------------------------------------------
function summary = summarise(results, data, cfg)
%SUMMARISE  Assemble the reporting tables.
number = @(f) arrayfun(f, results(:));
text   = @(f) arrayfun(f, results(:), 'UniformOutput', false);
range  = @(lo, hi) sprintf('[%.2f, %.2f]', lo, hi);

Response  = text(@(r) r.name);
Estimator = text(@(r) r.estimator);

IC50A     = number(@(r) r.estimate(1));
IC50A_CI  = text(@(r) range(r.waldLow(1), r.waldHigh(1)));
IC50A_pub = number(@(r) r.spec.IC50A);

IC50B     = number(@(r) r.estimate(2));
IC50B_CI  = text(@(r) range(r.waldLow(2), r.waldHigh(2)));
IC50B_pub = number(@(r) r.spec.IC50B);

alpha     = number(@(r) r.estimate(3));
alpha_CI  = text(@(r) range(r.alphaLow, r.alphaHigh));
alpha_pub = number(@(r) r.spec.Alpha);
LR_alpha  = number(@(r) r.lrAlpha);
p_alpha   = number(@(r) r.pAlpha);

nHill     = number(@(r) r.estimate(4));
nHill_pub = number(@(r) r.spec.Slope);
nHill_src = text(@(r) pick(r.slopeFixed, 'fixed', 'estimated'));
Emax      = number(@(r) r.estimate(5));

R2        = number(@(r) r.R2);
R2_paper  = number(@(r) r.spec.R2);
RMSE      = number(@(r) r.RMSE);
logLik    = number(@(r) r.logLik);
AIC       = number(@(r) r.AIC);
Brier     = number(@(r) r.brier);
Accuracy  = number(@(r) r.accuracy);
ResidMean = number(@(r) r.residMean);
ResidSD   = number(@(r) r.residSD);

summary.parameters = table(Response, IC50A, IC50A_CI, IC50A_pub, ...
    IC50B, IC50B_CI, IC50B_pub, alpha, alpha_CI, alpha_pub, ...
    LR_alpha, p_alpha, nHill, nHill_pub, nHill_src, Emax);

summary.fit = table(Response, Estimator, R2, R2_paper, RMSE, ...
    logLik, AIC, Brier, Accuracy, ResidMean, ResidSD);

summary.observations = data.N;
summary.gridStep     = data.GridStep;
summary.confidence   = cfg.ConfidenceLevel;
end

% -------------------------------------------------------------------
function printReport(results, summary, data)
%PRINTREPORT  Console report, including the caveats that qualify it.
if ~isempty(data.Contaminated)
    fprintf('Contaminated observation(s) detected:\n');
    disp(data.Contaminated);
    fprintf('%s\n\n', pick(data.Dropped, 'Removed before fitting.', 'Retained.'));
end

fprintf('Observations used: %d\n', summary.observations);
fprintf('Design grid spacing: %.2fx (propofol), %.2fx (remifentanil)\n\n', ...
    summary.gridStep(1), summary.gridStep(2));

held = arrayfun(@(r) r.slopeFixed && ~isempty(r.profile), results);
for k = 1:numel(results)
    fprintf('%s\n', endpointLine(results(k)));
end

fprintf('\n===== Parameters (%.0f%% intervals) =====\n\n', 100 * summary.confidence);
disp(summary.parameters);
fprintf(['\nIC50 intervals are Wald. The alpha interval is profile likelihood and\n' ...
         'LR_alpha is the likelihood-ratio statistic against the additive model.\n']);

if any(held)
    critical = results(find(held, 1)).profile.critical;
    fprintf(['\nWhere the slope is held, the report gives the profile statistic at\n' ...
             'the held value: the amount by which the objective could improve if n\n' ...
             'were estimated instead, on the same scale as the critical level of\n' ...
             '%.2f. A large gap is expected here and is not a failure of the fit.\n' ...
             'It is the thresholded construction of the binary columns asserting\n' ...
             'itself, and it is the reason those coefficients are reported as a\n' ...
             'level curve rather than as calibrated estimates.\n'], critical);
end

fprintf('\n===== Goodness of fit (unweighted) =====\n\n');
disp(summary.fit);
fprintf(['\nR-squared and RMSE are unweighted and apply to continuous endpoints\n' ...
         'only. They are not comparable with the published values, which come\n' ...
         'from volunteer data, and they must NOT be used to choose between\n' ...
         'error models: an unweighted criterion is exactly what the constant\n' ...
         'error model minimises, so it favours that model by construction.\n' ...
         'Judge the error model by parameter recovery and by residual\n' ...
         'structure instead. For binary endpoints the likelihood is a\n' ...
         'quasi-likelihood because the responses are thresholded rather than\n' ...
         'sampled: read the statistics descriptively, and report the 50%%\n' ...
         'isobole with a band of half a grid step rather than individual\n' ...
         'coefficients.\n\n']);
end

% -------------------------------------------------------------------
function entry = endpointLine(r)
%ENDPOINTLINE  One line per endpoint: estimator, slope handling, diagnostics.
entry = sprintf('%-14s %-16s slope %s', r.name, ['(' r.estimator ')'], ...
                pick(r.slopeFixed, 'fixed', 'estimated'));
notes = {dispersionNote(r), heldSlopeNote(r)};
notes = notes(~cellfun(@isempty, notes));
if ~isempty(notes)
    entry = [entry ' | ' strjoin(notes, ' | ')];
end
end

% -------------------------------------------------------------------
function note = dispersionNote(r)
%DISPERSIONNOTE  Separation for binary endpoints, heteroscedasticity otherwise.
note = '';
if r.isBinary
    if ~isempty(r.separation)
        note = sprintf('%s (%d overlapping)', ...
            pick(r.separation.complete, 'complete separation', 'partial overlap'), ...
            r.separation.nOverlap);
    end
elseif ~isnan(r.varianceRatio)
    note = sprintf('residual SD %.4f near 0, %.4f near 1 (ratio %.1f)', ...
        r.residSDLow, r.residSDHigh, r.varianceRatio);
end
end

% -------------------------------------------------------------------
function note = heldSlopeNote(r)
%HELDSLOPENOTE  How much the held slope costs, against the profile optimum.
%   Without this the table shows "slope fixed" and nothing else, and the
%   size of the concession is visible only to someone who opens the
%   profile figure.
note = '';
if ~r.slopeFixed || isempty(r.profile)
    return
end
note = sprintf('held n = %.2f costs %.1f vs profile optimum n = %.1f', ...
    r.estimate(4), r.profile.atFitted, r.profile.optimum);
end

%% ===================================================================
%  Numerical helpers
%  ===================================================================

function J = numericalJacobian(fun, x, cfg)
%NUMERICALJACOBIAN  Central-difference Jacobian of a vector-valued function.
step = cfg.Numeric.JacobianStep;
f0   = fun(x);
J    = zeros(numel(f0), numel(x));
for i = 1:numel(x)
    h = max(step, step * abs(x(i)));
    J(:, i) = (fun(insert(x, i, x(i) + h)) - fun(insert(x, i, x(i) - h))) / (2 * h);
end
end

% -------------------------------------------------------------------
function H = numericalHessian(fun, x, cfg)
%NUMERICALHESSIAN  Central-difference Hessian of a scalar function.
step = cfg.Numeric.HessianStep;
n    = numel(x);
H    = zeros(n);
h    = max(step, step * abs(x));
for i = 1:n
    for j = i:n
        pp = x; pp(i) = pp(i) + h(i); pp(j) = pp(j) + h(j);
        pm = x; pm(i) = pm(i) + h(i); pm(j) = pm(j) - h(j);
        mp = x; mp(i) = mp(i) - h(i); mp(j) = mp(j) + h(j);
        mm = x; mm(i) = mm(i) - h(i); mm(j) = mm(j) - h(j);
        H(i, j) = (fun(pp) - fun(pm) - fun(mp) + fun(mm)) / (4 * h(i) * h(j));
        H(j, i) = H(i, j);
    end
end
end

% -------------------------------------------------------------------
function Ci = pseudoInverse(M, cfg)
%PSEUDOINVERSE  Guarded inverse; near-singularity is itself diagnostic.
condition = rcond(M);
if condition < cfg.Numeric.ConditionFloor
    warning('GrecoSurfaceFit:WeakIdentification', ...
        'Information matrix nearly singular (rcond = %.2e); parameters weakly identified.', ...
        condition);
    Ci = pinv(M);
else
    Ci = inv(M);
end
end

% -------------------------------------------------------------------
function p = chi2TailOneDof(x)
%CHI2TAILONEDOF  Upper tail probability of chi-square with one d.f.
p = erfc(sqrt(max(x, 0) / 2));
end

% -------------------------------------------------------------------
function x = chi2InverseOneDof(level)
%CHI2INVERSEONEDOF  Quantile of chi-square with one d.f.
x = (sqrt(2) * erfcinv(1 - level)) ^ 2;
end

% -------------------------------------------------------------------
function out = pick(condition, whenTrue, whenFalse)
%PICK  Expression-level conditional.
if condition
    out = whenTrue;
else
    out = whenFalse;
end
end

% -------------------------------------------------------------------
function r = emptyResult()
%EMPTYRESULT  Field template, so results concatenate into a struct array.
%   Every field assigned anywhere in the fitting path must appear here, or
%   the endpoints will not share a field order and vertcat will fail.
r = struct('name', '', 'spec', struct(), 'z', [], 'isBinary', false, ...
    'estimator', '', 'freeIdx', [], 'nFree', NaN, ...
    'slopeFixed', false, 'emaxFree', false, ...
    'theta', [], 'estimate', [], 'waldLow', [], 'waldHigh', [], ...
    'alphaLow', NaN, 'alphaHigh', NaN, 'lrAlpha', NaN, 'pAlpha', NaN, ...
    'objective', NaN, 'exitflag', NaN, ...
    'fitted', [], 'resid', [], 'residMean', NaN, 'residSD', NaN, ...
    'R2', NaN, 'adjR2', NaN, 'RMSE', NaN, ...
    'residSDLow', NaN, 'residSDHigh', NaN, 'varianceRatio', NaN, ...
    'logLik', NaN, 'AIC', NaN, 'brier', NaN, 'accuracy', NaN, ...
    'separation', [], 'profile', []);
end

%% ===================================================================
%  Figures
%  ===================================================================

function plotEndpoint(r, data, cfg)
%PLOTENDPOINT  Diagnostic views of one fitted endpoint.
%   Panels are drawn in a single row and spread across as many figures as
%   PanelsPerFigure requires. A single row keeps each panel's aspect ratio
%   usable when the figure height is fixed by the client rather than by
%   the Position property.
%
%   Each painter builds its own prediction grid when it runs, so an
%   unselected panel costs nothing and each grid resolves the window it is
%   actually drawn on.
window = plotWindows(r, cfg);
nGrid  = cfg.Figure.GridPoints;

catalogue = {
    'surface',   @(ax) plotSurface(ax, r, data, ...
                        predictionGrid(r, window.surface, nGrid), window.surface)
    'isoboles',  @(ax) plotIsoboles(ax, r, ...
                        predictionGrid(r, window.isobole, nGrid), window.isobole, cfg)
    'collapsed', @(ax) plotCollapsedResponse(ax, r, data, cfg)
    'residuals', @(ax) plotResiduals(ax, r, cfg)
    };
selected = catalogue(ismember(catalogue(:, 1), cfg.Panels), 2);

drawPanelRows(selected, cfg.PanelsPerFigure, r.name, cfg);
end

% -------------------------------------------------------------------
function window = plotWindows(r, cfg)
%PLOTWINDOWS  Concentration windows for the surface and isobole panels.
%   Both are keyed to the fitted isoboles rather than to the full clinical
%   range. Under strong synergy the surface saturates well inside that
%   range, so drawing all of it puts the entire transition in one corner
%   and fills the rest of the panel with plateau.
fig    = cfg.Figure;
levels = fig.IsoboleLevels;

% Axis intercepts of the 50% isobole are the IC50s themselves.
halfMax = r.estimate(1:2);
largest = max(effectScale(levels, r.estimate(4))) * halfMax;

window.surface = min(fig.SurfaceMargin * halfMax, cfg.ClinicalRange);
window.isobole = min(fig.IsoboleMargin * largest, cfg.ClinicalRange);
end

% -------------------------------------------------------------------
function grid = predictionGrid(r, window, nPoints)
%PREDICTIONGRID  Model surface over a rectangular concentration window.
[grid.CA, grid.CB] = meshgrid(linspace(0, window(1), nPoints), ...
                              linspace(0, window(2), nPoints));
grid.E = grecoSurface(r.theta, grid.CA, grid.CB);
end

% -------------------------------------------------------------------
function drawPanelRows(drawFcns, perFigure, nameStem, cfg)
%DRAWPANELROWS  Distribute panel painters across single-row figures.
nPanels = numel(drawFcns);
if nPanels == 0
    return
end
perFigure = max(1, min(perFigure, nPanels));
nFigures  = ceil(nPanels / perFigure);

for figIdx = 1:nFigures
    first = (figIdx - 1) * perFigure + 1;
    last  = min(first + perFigure - 1, nPanels);
    count = last - first + 1;

    name = nameStem;
    if nFigures > 1
        name = sprintf('%s (%d/%d)', nameStem, figIdx, nFigures);
    end
    figure('Name', name, 'Color', 'w', 'Position', ...
        [60, 60, cfg.Figure.PanelWidth * count, cfg.Figure.PanelHeight]);

    for k = 1:count
        drawFcns{first + k - 1}(subplot(1, count, k));
    end
end
end

% -------------------------------------------------------------------
function plotSurface(ax, r, data, grid, window)
%PLOTSURFACE  Fitted surface with the observations overlaid.
%   Linear axes: logarithmic axes compress the transition into a vertical
%   wall and hide the outward bowing that expresses synergy. Observations
%   beyond the window are clipped; the collapsed and residual panels are
%   where every observation is accounted for.
surf(ax, grid.CA, grid.CB, grid.E, 'EdgeColor', 'none', 'FaceAlpha', 0.85);
hold(ax, 'on')
scatter3(ax, data.CA, data.CB, r.z, 14, 'k', 'filled', 'MarkerFaceAlpha', 0.65);
hold(ax, 'off')

xlabel(ax, 'Propofol (\mug/mL)');
ylabel(ax, 'Remifentanil (ng/mL)');
zlabel(ax, r.name);
xlim(ax, [0 window(1)]);
ylim(ax, [0 window(2)]);
zlim(ax, [0 max(1.05, max(r.z))]);
title(ax, sprintf('%s: fitted surface', r.name));
view(ax, 135, 30);
pbaspect(ax, [1 1 0.75]);
colormap(ax, parula);
colorbar(ax);
styleAxes(ax);
end

% -------------------------------------------------------------------
function plotIsoboles(ax, r, grid, window, cfg)
%PLOTISOBOLES  Fitted level curves against the additive reference.
%   The gap between the curved fitted isobole and the straight additive
%   line is the graphical expression of synergy.
%
%   Levels are fractions of the fitted Emax, and the additive line is
%   placed at the potency score that attains the same fraction. Both
%   therefore sit at one effect. Contouring at an absolute 0.95 while
%   drawing the reference line for an Emax of one would put them at
%   effects that differ by several per cent whenever Emax is estimated.
levels = cfg.Figure.IsoboleLevels;
colour = cfg.Figure.Colour;
styles = {'-', '--', '-.', ':'};
fitted = gobjects(numel(levels), 1);

hold(ax, 'on')
for k = 1:numel(levels)
    style = styles{min(k, numel(styles))};
    [~, fitted(k)] = contour(ax, grid.CA, grid.CB, grid.E, ...
        levels(k) * r.estimate(5) * [1 1], ...
        'LineWidth', 2, 'LineColor', colour.Fitted, 'LineStyle', style);

    intercepts = effectScale(levels(k), r.estimate(4)) * r.estimate(1:2);
    additive   = plot(ax, [intercepts(1), 0], [0, intercepts(2)], ...
        ':', 'Color', colour.Additive, 'LineWidth', 1.5);
    if k > 1
        set(additive, 'HandleVisibility', 'off');   % one legend entry suffices
    end
end

published = [log(r.spec.IC50A), log(r.spec.IC50B), r.spec.Alpha, log(r.spec.Slope), 0];
[~, reference] = contour(ax, grid.CA, grid.CB, grecoSurface(published, grid.CA, grid.CB), ...
    [0.5 0.5], 'LineWidth', 1.5, 'LineColor', colour.Published, 'LineStyle', '-.');
hold(ax, 'off')

xlim(ax, [0 window(1)]);
ylim(ax, [0 window(2)]);
xlabel(ax, 'Propofol (\mug/mL)');
ylabel(ax, 'Remifentanil (ng/mL)');

percent = arrayfun(@(L) sprintf('%.0f%%', 100 * L), levels, 'UniformOutput', false);
labels  = cellfun(@(p) ['fitted ' p], percent, 'UniformOutput', false);

title(ax, sprintf('Isoboles at %s of E_{max}', strjoin(percent, ' and ')));
legend(ax, [fitted(:); reference], [labels, {'published 50%'}], ...
    'Location', 'northeast', 'FontSize', 9);
styleAxes(ax);
box(ax, 'on')
end

% -------------------------------------------------------------------
function plotCollapsedResponse(ax, r, data, cfg)
%PLOTCOLLAPSEDRESPONSE  Two-drug surface reduced to its one-dimensional core.
%   Every observation is placed on the potency score u, where the model is
%   a single sigmoid. The width of the band containing both response groups
%   is the information the data carry about the slope, read at a glance.
%   Observations at u = 0 fall off a logarithmic axis and are not drawn.
colour = cfg.Figure.Colour;
u      = potencyScore(r.theta, data.CA, data.CB);

positive = u(u > 0);
if isempty(positive)
    positive = 1;
end
gridU = logspace(log10(min(positive)), log10(max(u) * 1.2), 300);
curve = exp(r.theta(5)) ./ (1 + gridU .^ (-exp(r.theta(4))));

semilogx(ax, u, r.z, 'o', 'MarkerSize', 5, 'MarkerEdgeColor', colour.Marker);
hold(ax, 'on')
semilogx(ax, gridU, curve, '-', 'Color', colour.Model, 'LineWidth', 2);
xline(ax, 1, 'k:', 'LineWidth', 1.2);
hold(ax, 'off')

xlabel(ax, 'Potency score u');
ylabel(ax, r.name);
ylim(ax, [-0.08, max(1.08, max(r.z) * 1.05)]);
title(ax, sprintf('Collapsed response (n = %.2f, %s)', ...
    r.estimate(4), pick(r.slopeFixed, 'fixed', 'estimated')));
legend(ax, {'observed', 'model'}, 'Location', 'northwest', 'FontSize', 9);
styleAxes(ax);
end

% -------------------------------------------------------------------
function plotResiduals(ax, r, cfg)
%PLOTRESIDUALS  Residuals against fitted values.
colour = cfg.Figure.Colour;

plot(ax, r.fitted, r.resid, 'o', 'MarkerSize', 5, 'MarkerEdgeColor', colour.Marker);
hold(ax, 'on')
yline(ax, 0, '-', 'Color', colour.Model, 'LineWidth', 1.4);
yline(ax, r.residMean, '--', 'Color', colour.Fitted, 'LineWidth', 1.2);
hold(ax, 'off')

xlabel(ax, 'Predicted');
ylabel(ax, 'Residual');
span = max(0.05, 1.1 * max(abs(r.resid)));
ylim(ax, [-span span]);
if r.isBinary
    title(ax, sprintf('Residuals | accuracy %.3f, Brier %.3f', r.accuracy, r.brier));
else
    title(ax, sprintf('Residuals: mean %.3f, SD %.3f (R^2 = %.3f)', ...
        r.residMean, r.residSD, r.R2));
end
styleAxes(ax);
end

% -------------------------------------------------------------------
function plotSlopeProfiles(results, cfg)
%PLOTSLOPEPROFILES  Evidence about the Hill slope, endpoint by endpoint.
%   A profile with a clear minimum means the data determine n; a flat or
%   monotone profile means they do not.
painters = arrayfun(@(r) {@(ax) plotOneProfile(ax, r, cfg)}, results);
drawPanelRows(painters, cfg.PanelsPerFigure, 'Slope profile', cfg);
end

% -------------------------------------------------------------------
function plotOneProfile(ax, r, cfg)
%PLOTONEPROFILE  One slope profile, cropped to the range worth reading.
%   The objective can rise by two orders of magnitude within a factor of
%   two in n, so plotting the whole profiled range leaves a spike no one
%   can read. The axes are cropped to where the statistic is comparable
%   with the critical level, and the full profiled range is named on the
%   x-label so the crop is not mistaken for the extent of the computation.
colour = cfg.Figure.Colour;
top    = profileCeiling(r.profile, cfg);
[lo, hi] = profileSpan(r.profile, top, [r.spec.Slope, r.estimate(4)]);

semilogx(ax, r.profile.n, r.profile.stat, '-', 'Color', colour.Fitted, 'LineWidth', 2);
hold(ax, 'on')
yline(ax, r.profile.critical, '--', 'Color', colour.Model, 'LineWidth', 1.2);
xline(ax, r.spec.Slope, ':', 'Color', [0.15 0.15 0.15], 'LineWidth', 1.4);
xline(ax, r.estimate(4), '-.', 'Color', colour.Highlight, 'LineWidth', 1.4);
hold(ax, 'off')

xlabel(ax, sprintf('n (Hill slope), profiled over %.1f to %.0f', ...
    r.profile.range(1), r.profile.range(2)));
ylabel(ax, r.profile.label);
xlim(ax, [lo, hi]);
ylim(ax, [0, top]);
title(ax, sprintf('%s: slope profile', r.name));
legend(ax, {'profile', 'critical level', 'published n', 'fitted n'}, ...
    'Location', 'north', 'FontSize', 9);
styleAxes(ax);
end

% -------------------------------------------------------------------
function top = profileCeiling(profile, cfg)
%PROFILECEILING  Upper y-limit: enough to show the critical crossing, and
%   enough to show the whole arc back up to a held slope when there is one.
top = max(20, cfg.Figure.ProfileZoom * profile.critical);
if isfinite(profile.atFitted)
    top = max(top, 1.2 * profile.atFitted);
end
top = min(top, max(profile.stat));      % no empty headroom above a flat profile
top = max(top, 2 * profile.critical);   % but always room to see the crossing
end

% -------------------------------------------------------------------
function [lo, hi] = profileSpan(profile, top, mustInclude)
%PROFILESPAN  Slope range to display: where the statistic is below TOP,
%   padded by one grid step, and always containing MUSTINCLUDE.
inside = find(profile.stat <= top);
if isempty(inside)
    lo = profile.range(1);
    hi = profile.range(2);
else
    lo = profile.n(max(inside(1)   - 1, 1));
    hi = profile.n(min(inside(end) + 1, numel(profile.n)));
end

mustInclude = mustInclude(isfinite(mustInclude) & mustInclude > 0);
lo = min([lo, mustInclude]);
hi = max([hi, mustInclude]);
if ~(hi > lo)
    hi = lo * 1.1;
end
end

% -------------------------------------------------------------------
function styleAxes(ax)
%STYLEAXES  Shared axis appearance.
set(ax, 'FontSize', 11, 'LineWidth', 0.8, 'Box', 'on', ...
    'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.15, 'Layer', 'top');
ax.Title.FontSize = 12;
ax.Title.FontWeight = 'bold';
end
