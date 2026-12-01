# Run the full pipeline from the project folder:
#   Rscript run_all.R                 # uses simulated data_example/
#   HRV_DATA_DIR=data Rscript run_all.R   # uses real data in data/
if (Sys.getenv("HRV_DATA_DIR", "data_example") == "data_example" &&
    !file.exists("data_example/visits.csv")) source("R/00_simulate_example_data.R")
for (s in c("R/01_qc.R", "R/02_models.R", "R/05_publication_table.R",
           "R/03_figures.R", "R/04_joint_display.R")) {
  message("\n==================== ", s, " ====================")
  source(s, local = new.env())
}

