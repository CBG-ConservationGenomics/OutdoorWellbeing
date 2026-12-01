# OutdoorWellbeing

Visit-level HRV analysis scripts for Isaac Ferber’s Outdoor Wellbeing masters project.

## Quick start

```bash
Rscript run_all.R                 # simulated data_example/
HRV_DATA_DIR=data Rscript run_all.R   # real data in data/
```

Pipeline scripts live under `R/` (`01_qc.R` … `05_publication_table.R`). `run_all.R` at the repo root sources them in order.
