# CATS

**Cross reactivity in Antigen T cell interactionS**

<p align="center">
  <img src="icon_2.svg" alt="CATS icon" width="180">
</p>


CATS is a stochastic, agent-based R simulation of interactions between T-cells with different specificities and target cell populations expressing different antigens. The model includes random encounters, antigen recognition, cell killing, cytokine-associated killing effects, and stochastic cancer and T-cell birth and death events. It is an exploratory simulation model and not a clinical prediction tool.

## Features

- Simulates four cancer-cell types: tumor-antigen-only, viral-antigen-only, dual-antigen, and antigen-null.
- Simulates four T-cell specificities: tumor-specific, viral-specific, cross-reactive/dual-specific, and non-specific.
- Models random T-cell encounters with living cancer cells.
- Tracks external antigen stimulation periods, T-cell activation, cytokine levels, and cancer-cell kills.
- Includes a Shiny interface for adjusting parameters and viewing results.

## Repository files
- `model.R` — base simulation model and default parameters.
- `app.R` —Graphical User Shiny interface for configuring and running the simulation.
- `cmd_run.R` —Command line code for running many simulations and replicates.
- `realtime_plots.R` and `Tcellratio_plots.R` —Code to plot endpoint and longitudinal interaction results.
