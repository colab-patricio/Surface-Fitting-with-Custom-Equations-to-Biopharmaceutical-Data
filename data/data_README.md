# Data

This folder is empty by design.

## Where the dataset comes from

`GrecoSurfaceFit` reads `OpioidHypnoticSynergy.txt`, which **ships with the
MATLAB Curve Fitting Toolbox**. It is MathWorks material, covered by the
MathWorks Software License Agreement, and is not redistributed here — do not
copy it into this folder if you intend to push the repository publicly.

Install the toolbox and the file arrives on your MATLAB path automatically. No
function from the toolbox is called by this code; the dependency is on the data
file alone.

## Checking whether you already have it

```matlab
which OpioidHypnoticSynergy.txt
% ...\toolbox\curvefit\curvefit\OpioidHypnoticSynergy.txt
```

A blank answer means either the toolbox is not installed or its folder is off the
path. Distinguish the two with:

```matlab
ver curvefit                                  % installed products
license('test', 'Curve_Fitting_Toolbox')      % 1 if the licence covers it
```

## Installing the toolbox

From inside MATLAB: **Home > Add-Ons > Get Add-Ons**, search for *Curve Fitting
Toolbox*, and install. The Add-On Explorer signs in with your MathWorks account
and adds the product to an existing installation without reinstalling MATLAB.

Curve Fitting Toolbox is a licensed MathWorks product. It is included in
campus-wide academic licences, so most university users already have access
through their institution. Otherwise it must be purchased, or added to an
existing individual licence, from the MathWorks website.

If the toolbox is installed but the file still is not found, add its folder
explicitly:

```matlab
addpath(fullfile(matlabroot, 'toolbox', 'curvefit', 'curvefit'));
```

## Using a different dataset

Any file with the columns below can be passed through `'DataFile'`, including
real experimental data:

```matlab
GrecoSurfaceFit('DataFile', 'MyStudy.txt');
```

Whitespace- or tab-delimited text, one header row, numeric data below it. These
six column names are required:

| Column | Units / coding |
|---|---|
| `Propofol` | µg/mL |
| `Remifentanil` | ng/mL |
| `Algometry` | continuous, 0 to 1 |
| `Tetany` | continuous, 0 to 1 |
| `Sedation` | binary, 0 or 1 |
| `Laryingoscopy` | binary, 0 or 1 |

`Laryingoscopy` is misspelled in the toolbox file. The spelling is preserved on
read, so that a file written for this code stays compatible with that one, and
corrected for every label in the reports and figures.

The caveats in the main README about thresholded binary responses and
multiplicative noise are properties of the toolbox dataset, not of the model.
Check whether they apply before carrying the defaults over to measured data — in
particular, `FixSlopeForBinary` should be `false` for genuinely sampled binary
responses, and `ErrorModel` should be chosen from the residual structure of your
own data rather than assumed.
