############################################################
# CATS
# Cross reactivity in Antigen T cell interactionS
# Summary plots 
# Created by Darshak Bhatt
# Copyright (c) 2026 Darshak Bhatt
# Licensed under the MIT License.
# See the LICENSE file in the repository root for details.
############################################################

#Read output file
library(tidyverse)
results <- read_csv("all_simulation_replicates.csv", show_col_types = FALSE)


# ------------------------------------------------------------
# SUMMARIZE REPLICATES WITH 95% T-BASED CONFIDENCE INTERVALS
# ------------------------------------------------------------

summarise_ci <- function(data, value_column) {
  data %>%
    group_by(
      kill_probability,
      cytokine_kill_factor,
      scenario,
      day
    ) %>%
    summarise(
      mean = mean(.data[[value_column]], na.rm = TRUE),
      sd = sd(.data[[value_column]], na.rm = TRUE),
      n = sum(!is.na(.data[[value_column]])),
      se = sd / sqrt(n),
      t_critical = if_else(
        n > 1,
        qt(0.975, df = n - 1),
        NA_real_
      ),
      lower = mean - t_critical * se,
      upper = mean + t_critical * se,
      .groups = "drop"
    )
}

# Shared facet layout: one panel per cytokine factor and scenario
facet_by_factor_and_scenario <- function() {
  facet_wrap(
    vars(cytokine_kill_factor, scenario),
    labeller = labeller(
      cytokine_kill_factor = function(x) paste("Cytokine factor =", x)
    )
  )
}

# ------------------------------------------------------------
# CANCER COUNTS BY CELL TYPE
# ------------------------------------------------------------

cancer_summary <- results %>%
  select(
    kill_probability,
    cytokine_kill_factor,
    scenario,
    day,
    tumor_only,
    viral_only,
    dual,
    null
  ) %>%
  pivot_longer(
    cols = c(tumor_only, viral_only, dual, null),
    names_to = "cell_type",
    values_to = "count"
  ) %>%
  group_by(
    kill_probability,
    cytokine_kill_factor,
    scenario,
    day,
    cell_type
  ) %>%
  summarise(
    mean = mean(count, na.rm = TRUE),
    sd = sd(count, na.rm = TRUE),
    n = sum(!is.na(count)),
    se = sd / sqrt(n),
    t_critical = if_else(
      n > 1,
      qt(0.975, df = n - 1),
      NA_real_
    ),
    lower = mean - t_critical * se,
    upper = mean + t_critical * se,
    .groups = "drop"
  )

p1 <- ggplot(
  cancer_summary,
  aes(
    x = day,
    y = mean,
    color = cell_type,
    fill = cell_type,
    linetype = factor(kill_probability),
    group = interaction(cell_type, kill_probability)
  )
) +
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper,
      group = interaction(cell_type, kill_probability)
    ),
    alpha = 0.1,
    color = NA,
    na.rm = TRUE
  ) +
  geom_line(linewidth = 1) +
  facet_by_factor_and_scenario() +
  scale_color_manual(values = c(
    tumor_only = "red",
    viral_only = "blue",
    dual = "green",
    null = "black"
  )) +
  scale_fill_manual(values = c(
    tumor_only = "red",
    viral_only = "blue",
    dual = "green",
    null = "black"
  )) +
  scale_linetype_discrete(name = "Kill probability") +
  coord_cartesian(ylim = c(0, NA)) +
  theme_minimal() +
  labs(
    title = "Cancer cells by type",
    subtitle = "Mean and 95% confidence interval across replicates",
    x = "Day",
    y = "Mean living cancer cells",
    color = "Cancer cell type",
    fill = "Cancer cell type"
  )

# ------------------------------------------------------------
# T-CELL POPULATIONS
# ------------------------------------------------------------

tcell_summary <- results %>%
  select(
    kill_probability,
    cytokine_kill_factor,
    scenario,
    day,
    T_tumor,
    T_viral,
    T_dual,
    T_none
  ) %>%
  pivot_longer(
    cols = c(T_tumor, T_viral, T_dual, T_none),
    names_to = "tcell_type",
    values_to = "count"
  ) %>%
  group_by(
    kill_probability,
    cytokine_kill_factor,
    scenario,
    day,
    tcell_type
  ) %>%
  summarise(
    mean = mean(count, na.rm = TRUE),
    sd = sd(count, na.rm = TRUE),
    n = sum(!is.na(count)),
    se = sd / sqrt(n),
    t_critical = if_else(
      n > 1,
      qt(0.975, df = n - 1),
      NA_real_
    ),
    lower = mean - t_critical * se,
    upper = mean + t_critical * se,
    .groups = "drop"
  )

p2 <- ggplot(
  tcell_summary,
  aes(
    x = day,
    y = mean,
    color = tcell_type,
    fill = tcell_type,
    linetype = factor(kill_probability),
    group = interaction(tcell_type, kill_probability)
  )
) +
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper,
      group = interaction(tcell_type, kill_probability)
    ),
    alpha = 0.15,
    color = NA,
    na.rm = TRUE
  ) +
  geom_line(linewidth = 1) +
  facet_by_factor_and_scenario() +
  scale_linetype_discrete(name = "Kill probability") +
  coord_cartesian(ylim = c(0, NA)) +
  theme_minimal() +
  labs(
    title = "T-cell population dynamics",
    subtitle = "Mean and 95% confidence interval across replicates",
    x = "Day",
    y = "Mean T-cell count",
    color = "T-cell type",
    fill = "T-cell type"
  )

# ------------------------------------------------------------
# DAILY KILLS
# ------------------------------------------------------------

kills_summary <- summarise_ci(results, "kills")

p3 <- ggplot(
  kills_summary,
  aes(
    x = day,
    y = mean,
    linetype = factor(kill_probability),
    group = kill_probability
  )
) +
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper,
      group = kill_probability
    ),
    fill = "red",
    alpha = 0.2,
    na.rm = TRUE
  ) +
  geom_line(color = "red", linewidth = 1) +
  facet_by_factor_and_scenario() +
  scale_linetype_discrete(name = "Kill probability") +
  coord_cartesian(ylim = c(0, NA)) +
  theme_minimal() +
  labs(
    title = "Daily cancer kills",
    subtitle = "Mean and 95% confidence interval across replicates",
    x = "Day",
    y = "Mean kills"
  )

# ------------------------------------------------------------
# TOTAL CYTOKINE
# ------------------------------------------------------------

cytokine_summary <- summarise_ci(results, "cytokine")

p4 <- ggplot(
  cytokine_summary,
  aes(
    x = day,
    y = mean,
    linetype = factor(kill_probability),
    group = kill_probability
  )
) +
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper,
      group = kill_probability
    ),
    fill = "blue",
    alpha = 0.2,
    na.rm = TRUE
  ) +
  geom_line(color = "blue", linewidth = 1) +
  facet_by_factor_and_scenario() +
  scale_linetype_discrete(name = "Kill probability") +
  coord_cartesian(ylim = c(0, NA)) +
  theme_minimal() +
  labs(
    title = "Total cytokine",
    subtitle = "Mean and 95% confidence interval across replicates",
    x = "Day",
    y = "Mean cytokine"
  )

# ------------------------------------------------------------
# DISPLAY AND SAVE
# ------------------------------------------------------------

print(p1)
print(p2)
print(p3)
print(p4)

ggsave("cancer_cells_CI.png", p1, width = 20, height = 14)
ggsave("tcell_dynamics_CI.png", p2, width = 20, height = 14)
ggsave("daily_kills_CI.png", p3, width = 20, height = 14)
ggsave("cytokine_CI.png", p4, width = 20, height = 14)
