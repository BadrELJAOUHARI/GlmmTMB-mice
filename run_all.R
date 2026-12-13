# Run from the folder containing the R scripts.
source("02_simulation_study.R")
write_tables(run_simulation())
source("03_plots.R")
