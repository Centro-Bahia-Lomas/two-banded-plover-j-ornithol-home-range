# Run the whole analysis: Rscript run_all.R
# Steps are cached in cache/, so a re-run only recomputes what is missing.
# Expect several hours on a laptop the first time (ctmm model selection).
for (s in c("01_triage_and_residency.R", "02_akde_and_population.R", "03_excursions.R",
            "04_fidelity.R", "05_neighbour_overlap.R")) {
  message("\n########## ", s, " ##########")
  source(s, local = new.env())
}
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
