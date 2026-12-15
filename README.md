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


## Graphical summary
<p align="center">
  <img src="model_overview.svg" alt="model overview" height="300">
</p>

**CATS model overview.** T cells encounter cancer cells expressing tumor antigen A, viral antigen B, both antigens, or neither. Antigen-specific and cross-reactive recognition can activate T cells and lead to cancer-cell killing.

## GUI interface
<p align="center">
  <img
    src="shiny_app_screenshot.png"
    alt="Screenshot of the CATS Shiny app, showing simulation settings and output plots">
</p>

**GUI interface.** CATS Shiny app interface for setting simulation parameters and viewing cancer-cell, T-cell, cytokine, and killing results.

## Repository files
- `model.R` — base simulation model and default parameters.
- `app.R` —Graphical User Shiny interface for configuring and running the simulation.
- `cmd_run.R` —Command line code for running many simulations and replicates.
- `realtime_plots.R` and `Tcellratio_plots.R` —Code to plot endpoint and longitudinal interaction results.

## Citation
If you use CATS in your work, please cite the following:

Darshak K. Bhatt
Cross reactivity in Antigen T cell interactionS (CATS) model
December 2026
