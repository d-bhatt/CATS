############################################################
# CATS
# Cross reactivity in Antigen T cell interactionS
# T cell ratio plots
# Created by Darshak Bhatt
# Copyright (c) 2026 Darshak Bhatt
# Licensed under the MIT License.
# See the LICENSE file in the repository root for details.
############################################################

library(tidyverse)

results <- read_csv("all_simulation_replicates.csv", show_col_types = FALSE)

# Get the final cancer count for each scenario, parameter combination, and replicate
endpoint <- results %>%
  group_by(
    scenario,
    cytokine_kill_factor,
    kill_probability,
    replicate
  ) %>%
  slice_max(day, n = 1, with_ties = FALSE) %>%
  ungroup()

# Match each run to its no-T-cell reference with the same parameter values
reference <- endpoint %>%
  filter(scenario == "no_tcells") %>%
  select(
    cytokine_kill_factor,
    kill_probability,
    replicate,
    reference_cancer = cancer_total
  )

# Calculate endpoint cancer count relative to the matching reference
ratio_endpoint <- endpoint %>%
  filter(str_detect(scenario, "^tumor_to_(viral|dual)_")) %>%
  left_join(
    reference,
    by = c("cytokine_kill_factor", "kill_probability", "replicate")
  ) %>%
  mutate(
    comparator = if_else(
      str_detect(scenario, "^tumor_to_viral_"),
      "Viral-specific",
      "Dual-specific"
    ),
    ratio = tcell_tumor_initial /
      if_else(
        comparator == "Viral-specific",
        tcell_viral_initial,
        tcell_dual_initial
      ),
    relative_cancer_pct = 100 * cancer_total / reference_cancer
  )

# Summarize replicates for each parameter combination, ratio, and comparator
plot_data <- ratio_endpoint %>%
  group_by(
    kill_probability,
    cytokine_kill_factor,
    comparator,
    ratio
  ) %>%
  summarise(
    mean_relative_cancer = mean(relative_cancer_pct, na.rm = TRUE),
    se = sd(relative_cancer_pct, na.rm = TRUE) /
      sqrt(sum(!is.na(relative_cancer_pct))),
    .groups = "drop"
  )

#plot avg
ggplot(
  plot_data,
  aes(
    x = ratio,
    y = mean_relative_cancer,
    color = factor(cytokine_kill_factor),
    group = factor(cytokine_kill_factor)
  )
) +
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  geom_errorbar(
    aes(
      ymin = mean_relative_cancer - se,
      ymax = mean_relative_cancer + se
    ),
    width = 0.08
  ) +
  facet_grid(
    rows = vars(kill_probability),
    cols = vars(comparator),
    labeller = labeller(
      kill_probability = function(x) paste("Kill probability =", x)
    )
  ) +
  scale_x_log10(breaks = c(0.1, 0.5, 1, 2, 5, 10)) +
  coord_cartesian(ylim = c(0, 100)) +
  scale_color_manual(
    values = c(
      "1" = "#377EB8",
      "2" = "#E41A1C"
    ),
    name = "Cytokine kill factor"
  ) +
  labs(
    x = "Tumor-specific : comparator T-cell ratio",
    y = "Endpoint cancer cells relative to no-T-cell control (%)"
  ) +
  theme_minimal() +
  theme(panel.spacing = grid::unit(1, "lines"))


#plot replicates
ggplot(
  plot_data,
  aes(
    x = ratio,
    y = mean_relative_cancer,
    color = factor(cytokine_kill_factor),
    group = factor(cytokine_kill_factor)
  )
) +
  # Individual replicate outcomes
  geom_point(
    data = ratio_endpoint,
    aes(
      x = ratio,
      y = relative_cancer_pct,
      color = factor(cytokine_kill_factor)
    ),
    inherit.aes = FALSE,
    position = position_jitter(width = 0.04, height = 0),
    alpha = 0.45,
    size = 1.8
  ) +
  # Mean across replicates
  geom_line(linewidth = 1) +
  geom_point(size = 2.5) +
  geom_errorbar(
    aes(
      ymin = mean_relative_cancer - se,
      ymax = mean_relative_cancer + se
    ),
    width = 0.08
  ) +
  facet_grid(
    rows = vars(kill_probability),
    cols = vars(comparator),
    labeller = labeller(
      kill_probability = function(x) paste("Kill probability =", x)
    )
  ) +
  scale_x_log10(breaks = c(0.1, 0.5, 1, 2, 5, 10)) +
  coord_cartesian(ylim = c(0, 100)) +
  scale_color_manual(
    values = c(
      "1" = "#377EB8",
      "2" = "#E41A1C"
    ),
    name = "Cytokine kill factor"
  ) +
  labs(
    x = "Tumor-specific : comparator T-cell ratio",
    y = "Endpoint cancer cells relative to no-T-cell control (%)"
  ) +
  theme_minimal() +
  theme(panel.spacing = grid::unit(1, "lines"))
