# Linear Mixed-Effects Modeling of Freezing Behavior Using Regional Photometry Signals

A MATLAB code example for fitting freezing behavior from regional photometry features.
The example uses FrA L5PN and PV signals as separate fixed-effect predictors and fits
an animal-specific random intercept within each experimental group.

The repository contains analysis code and documentation. Input data, fitted results,
figures and dataset-specific summaries are not included.

## What the code demonstrates

- Loading a user-supplied MATLAB feature table and filtering incomplete observations.
- Fitting the same linear mixed-effects model separately for five example groups.
- Extracting coefficients, unadjusted p-values and 95% confidence intervals.
- Visualizing fixed-effect fitted values independently of animal random intercepts.
- Saving each local run to a separate output folder.

```matlab
frz_pct ~ dauc_FrA_L5PN + dauc_FrA_PV + (1|ani)
```

The default configuration illustrates raw dF/F features, FrA L5PN/PV delta-AUC,
the first tone and a 2-second freezing response window. There is no parameter search
or configuration ranking. The FrA names provide a concrete regional example;
other regions require corresponding changes to predictor and input-column names.

## Requirements

- MATLAB with Statistics and Machine Learning Toolbox.
- A user-prepared MAT file containing the table `tb_analysis`.

The code has been checked with MATLAB R2023a. See the
[input format](docs/input-format.md) for required columns and feature definitions.
Preparing features from raw recordings is outside this example's scope.

## Run with your own data

Set the path to your input MAT file, then run the script:

```matlab
setenv('PHOTOMETRY_INPUT_MAT', 'C:\path\to\your_features.mat');
run('PHOTOMETRY_correlation_FrA_fixed.m');
```

Alternatively, place your input file at `data/tb_analysis.mat`. The `data/` directory
is ignored by Git. Repository paths are resolved from the script location.
Edit the settings near the beginning of the script to adapt the example to your data.
Changing descriptive bout/AUC settings does not regenerate input features.

## Local output

Running the code creates a timestamped folder under `results/runs/` with model objects,
coefficient tables, fitted values, diagnostic summaries, scatter plots and a coefficient
comparison plot. Both PNG and editable MATLAB FIG files are generated.
The entire results directory is ignored by Git, as are common input-data formats.

## Method notes

The default feature is the current approximately 1-second AUC minus the preceding
approximately 1-second AUC, evaluated at 0.05-second steps on a 20 Hz grid.
AUC uses the original sample units rather than multiplying by the sampling interval.
The response is the fraction of 40 grid points marked as freezing, expressed as a percentage.

The feature and response windows overlap by approximately 1 second. Fitted relationships
from this example should not be interpreted as strictly prospective predictions or
as held-out predictive performance. Overlapping observations within an animal are
repeated measurements.

## Validate with your own input

After setting `PHOTOMETRY_INPUT_MAT`, run:

```matlab
run(fullfile('tests', 'validate_analysis.m'));
```

This check runs the analysis and verifies model outputs, fixed-effect predictions,
display clipping and figure generation. It does not depend on bundled data, reference
coefficients, sample sizes or biological findings.
