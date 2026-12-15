############################################################
# CATS
# Cross reactivity in Antigen T cell interactionS
# CMD model to run replicate simulations
# Created by Darshak Bhatt
# Copyright (c) 2026 Darshak Bhatt
# Licensed under the MIT License.
# See the LICENSE file in the repository root for details.
############################################################

library(tidyverse)

base_script <- "model.R"
n_replicates <- 10
total_tcells <- 10

cytokine_factors <- c(1, 2)
kill_probabilities <- c(0.25, 0.5, 1)

# Ratios are tumor-specific : comparator T cells
ratios <- c(0.1, 0.5, 1, 2, 5, 10)

# Cancer cells express tumor antigen only
fixed_cancer <- list(
  cancer_tumor = 1000,
  cancer_viral = 0,
  cancer_dual = 0,
  cancer_null = 0
)

# Create scenarios comparing tumor-specific cells with either
# viral-specific or dual-specific cells, keeping the total fixed.
make_pair_scenarios <- function(comparator, ratios, total_tcells) {
  map_dfr(ratios, function(ratio) {
    n_tumor <- round(total_tcells * ratio / (1 + ratio))
    n_comparator <- total_tcells - n_tumor
    
    tibble(
      condition = paste0("tumor_to_", comparator, "_", ratio),
      tcell_tumor = n_tumor,
      tcell_viral = if (comparator == "viral") n_comparator else 0,
      tcell_dual = if (comparator == "dual") n_comparator else 0
    )
  })
}

# Include single-population controls and ratio comparisons.
scenarios <- bind_rows(
  tibble(
    condition = c("no_tcells", "tumor_only", "viral_only", "dual_only"),
    tcell_tumor = c(0, total_tcells, 0, 0),
    tcell_viral = c(0, 0, total_tcells, 0),
    tcell_dual = c(0, 0, 0, total_tcells)
  ),
  make_pair_scenarios("viral", ratios, total_tcells),
  make_pair_scenarios("dual", ratios, total_tcells)
) %>%
  mutate(scenario = condition)

total_runs <- nrow(scenarios) *
  length(cytokine_factors) *
  length(kill_probabilities) *
  n_replicates

all_results <- vector("list", total_runs)
run_number <- 0

for (factor_value in cytokine_factors) {
  for (kill_value in kill_probabilities) {
    for (scenario_id in seq_len(nrow(scenarios))) {
      for (replicate_id in seq_len(n_replicates)) {
        run_number <- run_number + 1
        
        scenario_row <- scenarios[scenario_id, ]
        
        scenario_name <- scenario_row$scenario[[1]]
        tumor_initial <- scenario_row$tcell_tumor[[1]]
        viral_initial <- scenario_row$tcell_viral[[1]]
        dual_initial <- scenario_row$tcell_dual[[1]]
        
        parameter_overrides <- c(
          fixed_cancer,
          list(
            tcell_tumor = tumor_initial,
            tcell_viral = viral_initial,
            tcell_dual = dual_initial,
            tcell_none = 0,
            cytokine_kill_factor = factor_value,
            kill_probability = kill_value
          )
        )
        
        run_seed <- 1000 + run_number
        
        cat(
          "Running simulation", run_number, "of", total_runs,
          "| cytokine factor", factor_value,
          "| kill probability", kill_value,
          "|", scenario_name,
          "| replicate", replicate_id, "\n"
        )
        
        run_env <- new.env(parent = globalenv())
        run_env$parameter_overrides <- parameter_overrides
        run_env$run_seed <- run_seed
        
        sys.source(base_script, envir = run_env)
        
        final <- tail(run_env$sim, 1)
        
        cat(
          "Completed simulation", run_number, "of", total_runs,
          "| Cancer cells:", final$cancer_total,
          "| T cells:", final$T_tumor + final$T_viral +
            final$T_dual + final$T_none,
          "| Total kills:", sum(run_env$sim$kills),
          "\n"
        )
        
        all_results[[run_number]] <- run_env$sim %>%
          mutate(
            scenario = scenario_name,
            cytokine_kill_factor = factor_value,
            kill_probability = kill_value,
            tcell_tumor_initial = tumor_initial,
            tcell_viral_initial = viral_initial,
            tcell_dual_initial = dual_initial,
            replicate = replicate_id,
            run_number = run_number,
            run_seed = run_seed
          )
      }
    }
  }
}

combined_results <- bind_rows(all_results)

write.csv(
  combined_results,
  "all_simulation_replicates.csv",
  row.names = FALSE
)
