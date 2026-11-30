# PlatformTrials_SharedPlacebos

Code for comparing three approaches to incorporating shared control participants when accounting for changing pooled treatment allocation ratios over time: (1) stratification by sub-trial after assigning each shared control to a single sub-trial; (2) stratification by treatment eligibility; and (3) weighting participants by the number of sub-trials to which they contributed data. The TICO/ACTIV-3 data are publicly available at: https://public-data.ccbr.umn.edu/.

## Files

| File | Description |
|---|---|
| `simple_design_v2.R` | Simulation study (one Slurm array task) |
| `slurm_sim.sh` | Slurm script that runs `simple_design_v2.R` as a 2,000-task array job |
| `merge.R` | Combines the per-task simulation output into a single results file |
| `tico.R` | Applies the three approaches to the TICO public data |

Paths in `slurm_sim.sh` and `merge.R`, and the `setwd("")` in `simple_design_v2.R`, need to be set for your own environment.
