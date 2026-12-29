# EEG code examples

Resting-state EEG connectivity and statistics in MATLAB, by [Joshua Cain, PhD](https://joshuacain.com).

> **These examples are deliberately incomplete.** Each file shows one long, continuous part of the work. Private steps were removed on purpose, and every gap is marked in the code and explained below.

## Where the examples fit

```mermaid
flowchart LR
  A[Cleaned EEG] --> B[Surface Laplacian] --> C[Personal frequency bands] --> D[Filter and phase] --> E[Connectivity] --> F[Regions] --> G[Statistics and figure]
  classDef shown fill:#d9f2e6,stroke:#1b7f5a,color:#000
  classDef hidden fill:#eeeeee,stroke:#888888,color:#000,stroke-dasharray:5 5
  class B,C,D,E,F,G shown
  class A hidden
```

Green steps are shown, with small parts removed. Grey dashed steps are not published.

## What to look at

| File | What it shows |
|---|---|
| [`restingConnectivity.m`](examples/restingConnectivity.m) | One recording, from cleaned data to region-by-region connectivity (wPLI, debiased wPLI and phase clustering) |
| [`compareConditions.m`](examples/compareConditions.m) | Paired tests with Holm correction, drawn as a figure with every subject visible |

Some problems worth a look:

- **Cuts in the data.** No filter or window crosses a point where a bad section was removed.
- **People differ.** Frequency bands follow each person's own alpha peak, which is rejected if it is only the slope of the spectrum.
- **Slow and fast rhythms.** Filter length is set in cycles, so it suits every band.
- **Similar names.** Electrode labels must match in full, so P1 never picks up FP1.
- **Clear figures.** Significance brackets stack without overlapping, and small groups with missing recordings are handled.

## What is missing, and why

| ID | Removed step | Why |
|---|---|---|
| E1 | Turning recording markers into conditions | Specific to the study design |
| E2 | What the full pipeline does with the results | Unpublished work |

E1 is a call that stops with an error. E2 is marked by a comment. Data loading, artifact removal, region definitions and the script that links the steps are also left out. There are no participant data, dates or file paths here.

## Notes

- **Checks:** both files were tested in GNU Octave on synthetic data, with a stand-in for E1 and for the Laplacian. The connectivity values matched a separate, direct calculation. They were not run in MATLAB or on real EEG in this form.
- **Origin:** adapted from the author's research scripts, then corrected, largely rewritten and documented for publication.
- **Methods:** [phase-lag index and its debiased form](https://doi.org/10.1016/j.neuroimage.2011.01.055), NeuroImage, 2011.
- **Use:** view only. See [LICENSE](LICENSE).
