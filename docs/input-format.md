# Input feature table

Supply your own MAT file containing a MATLAB table named `tb_analysis`.
Point `PHOTOMETRY_INPUT_MAT` to its absolute path, or place it at
`data/tb_analysis.mat`. No input dataset is distributed with this repository.

## Required numeric columns

| Column | Meaning |
| --- | --- |
| `group` | Experimental group identifier, numbered 1-5 in this example |
| `ani` | Animal identifier within a group; identifiers are not renumbered |
| `epo` | Tone epoch; the default analysis selects epoch 1 |
| `time` | Time coordinate in seconds on the prepared analysis grid |
| `auc_FrA_L5PN` | L5PN AUC; used to check whether an animal has this channel |
| `auc_FrA_PV` | PV AUC; used to check whether an animal has this channel |
| `dauc_FrA_L5PN` | L5PN delta-AUC predictor |
| `dauc_FrA_PV` | PV delta-AUC predictor |
| `frz_fu_filt_2s` | Number of freezing-marked grid points in a complete 2-second window |

Additional columns are permitted and are ignored by this example.
Both FrA channels are required for an animal; A1/AC channels are not required.
Rows with nonfinite predictors or responses are excluded from model fitting.
Each fitted group requires at least 20 valid rows and two animals.

## Default feature conventions

- Use raw dF/F features without z-scoring.
- Evaluate features on a 20 Hz grid, with a sliding step of 0.05 seconds.
- Calculate each AUC over 20 grid points, retaining sample-based integration units.
- Define delta-AUC as the current approximately 1-second AUC minus the preceding,
  non-overlapping approximately 1-second AUC.
- For this configuration, use freezing events previously filtered for bouts of
  at least 5 seconds. The model does not enforce bout duration from raw events.
- Define `frz_fu_filt_2s` over 40 grid points and mark incomplete end-of-tone
  response windows as missing rather than using a shortened window.

The script calculates `frz_pct = frz_fu_filt_2s / 40 * 100`.
The current AUC and freezing response windows begin together, so they overlap.
Negative photometry feature values are valid; the two channels are modeled separately.

## Adapting the example

The default group labels and FrA channel names are defined in the script.
When changing regions, update the required input columns, model formula, channel
availability checks and plot labels consistently. Generate your features separately
using the timing and integration conventions appropriate for your study.

Input files and generated output remain local and are excluded by `.gitignore`.
