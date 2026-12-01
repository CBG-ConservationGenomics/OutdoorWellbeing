# OutdoorWellbeing

Visit-level HRV analysis scripts for Isaac Ferber’s Outdoor Wellbeing masters project.

## Quick start

```bash
HRV_DATA_DIR=data Rscript run_all.R
```

`compile_analysis_dataset.py` at the repo root builds the analysis dataset. Pipeline scripts live under `R/` (`01_qc.R` … `05_publication_table.R`); `run_all.R` sources them in order.
