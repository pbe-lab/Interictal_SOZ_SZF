# Resting-state aperiodic activity and directed connectivity entropy in pediatric drug-resistant epilepsy

Code accompanying:

> Silliman et al. (2026). *Resting state aperiodic activity and directed connectivity entropy identify seizure onset zones and predict postsurgical outcome in pediatric drug resistant epilepsy.*

## Overview

This repository contains MATLAB code to calculate 1/f (aperiodic) slope and connectivity entropy from resting-state intracranial LFP data, and to build tables for linear mixed-effects modeling, SOZ prediction and outcome prediction.

## Requirements

- MATLAB R2025a or later
- MathWorks toolboxes:
  - Statistics and Machine Learning Toolbox
  - Signal Processing Toolbox
  - Parallel Computing Toolbox
- Third-party toolboxes (not included; download and add to your MATLAB path):
  - [FieldTrip](https://www.fieldtriptoolbox.org/download/) [1]
  - [MVGC](https://www.mathworks.com/matlabcentral/fileexchange/78727-the-multivariate-granger-causality-mvgc-toolbox) [2]

## Setup

1. Clone this repo:
   ```bash
   git clone https://github.com/pbe-lab/Interictal.git
   ```
2. Add FieldTrip and MVGC to your MATLAB path (these have special considerations when installing; please refer to their respective ReadMes when setting up for the first time)
3. Load your data struct `results_postprocessed` (see Data below).

## Repository structure
 
```
Interictal
├── startup.m
├── README.md
├── LICENSE/
├── src/
│   ├── runLOPO_GLMeval.m 
│   ├── avgPrecision.m
│   ├── get_MVAR_PDC_pbel.m                 adapted from [4]
│   └── r2lme.m
├── scripts/
│   ├── script01_get1fandEntropy.m          Calculates 1/f slope and entropy from preprocessed neural data
│   ├── script02_buildTables.m              Builds tables for linear mixed-effects modeling, SOZ prediction, outcomes models
│   ├── script03_runLMEs.m                  Runs nested linear mixed-effects models
│   ├── script04_patientLevelDifferences.m  Compares 1/f, ingoing entropy, and outgoing entropy across patients, plots figure as seen in mansucript Fig 2
│   ├── script05_SOZprediction.m            Predicts SOZ using interictal and MNI models; compares outputs, plots a four panel figure as seen in manuscript Fig 4
│   └── script06_outcomePrediction.m        Predicts surgical outcome w/ full feature, reduced feature, and MNI coordinate models and generates null distributions
└── external/
    ├── README.md
    ├── pdc.m                               from [4]
    ├── Af.m                                from [4]
    └── delong.m                            from [5]

```

## Data

Patient data are not included in this repository. Scripts expect a struct `results_postprocessed` with the fields below. "N" is the number of patients unless noted.

**Patient-level**

| Field | Description | Size / type |
|---|---|---|
| `ptIDs` | Unique patient identifiers | N × 1, double or categorical |
| `age` | Patient age | N × 1, double |
| `pts_to_include` | vector of patients with outcome data, desired etiology, etc. | N x 1, double
| `Outcomes` | Postsurgical outcome (0/1); 1 = favorable, 0 = not favorable | N × 1, double |

**Node-level** (cell arrays with one cell per patient; "nodes" are gray matter electrode nodes)

| Field | Description | Size / type |
|---|---|---|
| `labels_final` | Electrode names (e.g. `Up_01`, `Up_03`) | nodes × 1, cell |
| `MNI` | MNI coordinates (X, Y, Z) of each node's first contact | nodes × 3, double |
| `ptCortex` | Cortical region name (any atlas; ours uses HCPex [3]) | nodes × 1, cell |
| `thisPt_SOZidx` | Clinician-labeled SOZ flag (0/1) | nodes × 1, logical |
| `isSOZ` | SOZ flags for all nodes pooled across patients | total nodes × 1, categorical |

**Signals** (cell arrays with one cell per patient)

| Field | Description | Size / type |
|---|---|---|
| `bipolarReferencedLFP` | Demeaned, bipolar re-referenced resting-state LFP (Fs = 1000 Hz) | timepoints × channels, double |
| `timevector` | Time vector for the rest segment (Fs = 1000 Hz) | timepoints × 1, double |
| `bipolar_DS` | Same LFP downsampled to 200 Hz and arranged for MVAR fitting and PDC/entropy calculation as 60-s epochs | channels × timepoints × trials, double |

## Usage

Run the scripts in numerical order

script01 extracts 1/f and entropy features from neural data
script02 builds node-level tables which are used for LMEs and SOZ prediction; also builds patient level feature vectors for outcome prediction
script03 runs nested LMEs
script04 generates patient level summaries of 1/f, Hout, and Hin differences between SOZ and non-SOZ, generates three-panel figure in style of Fig 2
script05 runs node level SOZ prediction models under leave-one-out cross validation, generates four-panel figure in style of Fig 4
script06 runs patient level outcome prediction models under leave-one-out cross validation and generates their null distributions with 10,000 permutations

## Citation

If you use this code, please cite the paper above.

## License

MIT (see `LICENSE`).

## References

[1] Oostenveld R, Fries P, Maris E, Schoffelen JM (2011). FieldTrip: Open source software for advanced analysis of MEG, EEG, and invasive electrophysiological data. *Computational Intelligence and Neuroscience*, 2011, 156869. doi:10.1155/2011/156869

[2] Barnett L, Seth AK (2014). The MVGC multivariate Granger causality toolbox: a new approach to Granger-causal inference. *Journal of Neuroscience Methods*, 223, 50–68. doi:10.1016/j.jneumeth.2013.10.018

[3] Huang CC, Rolls ET, Feng J, Lin CP (2022). An extended Human Connectome Project multimodal parcellation atlas of the human cortex and subcortical areas. *Brain Structure and Function*, 227(3), 763–778. doi:10.1007/s00429-021-02421-6

[4] Khalilian-Gourtani A, Wang R, Chen X, Yu L, Dugan P, Friedman D, Doyle W, Devinsky O, Wang Y, Flinker A. A corollary discharge circuit in human speech.Proc Natl Acad Sci U S A. 2024 Dec 10; 121(50):e2404121121. doi: 10.1073/pnas.2404121121. Epub 2024 Dec 3. PMID: 39625978; PMCID: PMC11648673.

[5] Rock Christian (2026). DeLong's test for AUC (https://www.mathworks.com/matlabcentral/fileexchange/172309-delong-s-test-for-auc), MATLAB Central File Exchange. Retrieved December 22, 2026.
