# Checks the regenerated results against the values reported in the manuscript and supplement
# (data/reference/headline_values.csv): participant flow, the share of CKD-status changes each testing
# strategy finds and its tests per change, the within-strategy mortality hazard ratios and the DXA-adjusted
# hazard ratios. Also checks that every expected result table and figure exists.
# Writes results/verification/headline_check.csv; stops with an error on any mismatch.

source("code/00_setup.R")
ref <- read.csv(file.path(paths$reference, "headline_values.csv"))
check <- do.call(rbind, lapply(seq_len(nrow(ref)), function(i) {
  r <- ref[i, ]
  d <- read.csv(file.path(paths$tables, r$table))
  keys <- strsplit(strsplit(r$row, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
  sel <- Reduce(`&`, lapply(keys, function(k) as.character(d[[k[1]]]) == paste(k[-1], collapse = "=")))
  if (sum(sel) != 1) stop("Selection '", r$row, "' in ", r$table, " returned ", sum(sel), " rows")
  value <- as.numeric(d[sel, r$column])
  data.frame(table = r$table, row = r$row, column = r$column, reported = r$value, regenerated = value,
             match = isTRUE(abs(value - r$value) <= 1e-6 * max(1, abs(r$value))))
}))
write.csv(check, file.path(paths$verification, "headline_check.csv"), row.names = FALSE)

expected_tables <- c("flow", "R1_rules_head_to_head", "R2_within_rule_mortality", "R2b_direction_mortality", "R3_dxa_counts",
                     "R3_dxa_fat_or_filtration", "R4_dxa_adjusted_mortality", "R5_kdigo_G_reclassification",
                     "R5b_kdigo_risk_reclassification", "R5c_kdigo_risk_change_found", "R6_clinical_impact", "R7_subgroups",
                     "R8_threshold_map", "R9_peralta_operating_point", "S1_peralta_cutpoints", "S2_direction_by_race",
                     "S3_risk_changes_by_window", "T1_characteristics", "T1b_smd", "checks_main")
expected_figures <- c("Figure1_where_changes_occur", "Figure2_workload_and_yield", "Figure3_KDIGO_risk_reclassification_NHANES1999_2002",
                      "Figure4_mortality_forest", "eFigure1_flow", "eFigure2_KDIGO_risk_reclassification_NHANESIII", "eFigure3_subgroups")
missing_tables <- expected_tables[!file.exists(file.path(paths$tables, paste0(expected_tables, ".csv")))]
missing_figures <- expected_figures[!file.exists(file.path(paths$figures, paste0(expected_figures, ".pdf")))]
internal <- read.csv(file.path(paths$tables, "checks_main.csv"))
cat(sprintf("Headline values: %d of %d match the reported values\n", sum(check$match), nrow(check)))
cat("Internal checks of the main analysis passing:", sum(internal$pass), "of", nrow(internal), "\n")
cat("Missing tables:", if (length(missing_tables)) paste(missing_tables, collapse = ", ") else "none",
    "; missing figures:", if (length(missing_figures)) paste(missing_figures, collapse = ", ") else "none", "\n")
if (!all(check$match)) { print(check[!check$match, ]); stop("Headline values differ from the reported values") }
if (!all(internal$pass)) stop("An internal check of the main analysis failed")
if (length(missing_tables) || length(missing_figures)) stop("Missing outputs")
