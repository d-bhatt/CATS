############################################################
# CATS
# Cross reactivity in Antigen T cell interactionS 
# Shiny GUI app
# Created by Darshak Bhatt
# Copyright (c) 2026 Darshak Bhatt
# Licensed under the MIT License.
# See the LICENSE file in the repository root for details.
############################################################

library(shiny)
library(tidyverse)

ui <- fluidPage(
  titlePanel("Cancer–T Cell Simulation"),
  
  sidebarLayout(
    sidebarPanel(
      tabsetPanel(
        id = "settings_tabs",
        
        tabPanel(
          "General",
          numericInput("days", "Simulation days", value = 10, min = 1, step = 1),
          numericInput("seed", "Random seed", value = 123, min = 1, step = 1)
        ),
        
        tabPanel(
          "Cancer cells",
          numericInput("cancer_tumor", "Expressing only tumor antigen", value = 250, min = 0, step = 1),
          numericInput("cancer_viral", "Expressing only viral antigen", value = 250, min = 0, step = 1),
          numericInput("cancer_dual", "Expressing both antigens", value = 0, min = 0, step = 1),
          numericInput("cancer_null", "Expressing no target antigen", value = 0, min = 0, step = 1)
        ),
        
        tabPanel(
          "T cells",
          numericInput("tcell_tumor", "Tumor-specific T cells", value = 50, min = 0, step = 1),
          numericInput("tcell_viral", "Viral-specific T cells", value = 0, min = 0, step = 1),
          numericInput("tcell_dual", "Cross-reactive T cells", value = 0, min = 0, step = 1),
          numericInput("tcell_none", "Non-specific T cells", value = 50, min = 0, step = 1),
          numericInput("kill_probability", "Kill probability", value = 1, min = 0, max = 1, step = 0.05)
        ),
        
        tabPanel(
          "Cytokine help",
          numericInput("cytokine_per_active", "Cytokine per active T cell", value = 10, min = 0, step = 1),
          numericInput("cytokine_kill_factor", "Cytokine kill multiplier", value = 2, min = 1, step = 0.1)
        ),
        
        tabPanel(
          "External antigens",
          checkboxInput("external_tumor_antigen", "Add external tumor antigen", value = FALSE),
          numericInput("external_tumor_antigen_day", "Tumor antigen starts on day", value = 2, min = 1, step = 1),
          numericInput("external_tumor_antigen_duration", "Tumor antigen duration (days)", value = 2, min = 1, step = 1),
          
          checkboxInput("external_viral_antigen", "Add external viral antigen", value = TRUE),
          numericInput("external_viral_antigen_day", "Viral antigen starts on day", value = 1, min = 1, step = 1),
          numericInput("external_viral_antigen_duration", "Viral antigen duration (days)", value = 10, min = 1, step = 1)
        )
      ),
      
      br(),
      actionButton("run", "Run simulation", class = "btn-primary"),
      br(), br(),
      downloadButton("download", "Download results")
    ),
    
    mainPanel(
      textOutput("summary"),
      tabsetPanel(
        tabPanel("Cancer cells", plotOutput("cancerPlot")),
        tabPanel("T-cell populations", plotOutput("tcellPlot")),
        tabPanel("Activity and cytokine", plotOutput("activityPlot")),
        tabPanel("Kills", plotOutput("killsPlot"))
      )
    )
  )
)

server <- function(input, output, session) {
  sim_data <- eventReactive(input$run, {
    count_inputs <- list(
      days = input$days,
      cancer_tumor = input$cancer_tumor,
      cancer_viral = input$cancer_viral,
      cancer_dual = input$cancer_dual,
      cancer_null = input$cancer_null,
      tcell_tumor = input$tcell_tumor,
      tcell_viral = input$tcell_viral,
      tcell_dual = input$tcell_dual,
      tcell_none = input$tcell_none
    )
    
    validate(
      need(
        all(vapply(count_inputs, function(x) {
          !is.null(x) && is.finite(x) && x >= 0 && x == floor(x)
        }, logical(1))),
        "Days and initial cell counts must be non-negative whole numbers."
      ),
      need(
        is.finite(input$kill_probability) &&
          input$kill_probability >= 0 &&
          input$kill_probability <= 1,
        "Kill probability must be between 0 and 1."
      ),
      need(
        is.finite(input$cytokine_per_active) &&
          input$cytokine_per_active >= 0,
        "Cytokine per active T cell must be non-negative."
      ),
      need(
        is.finite(input$cytokine_kill_factor) &&
          input$cytokine_kill_factor >= 1,
        "Cytokine kill multiplier must be at least 1."
      )
    )
    
    overrides <- c(
      count_inputs,
      list(
        kill_probability = input$kill_probability,
        cytokine_per_active = input$cytokine_per_active,
        cytokine_kill_factor = input$cytokine_kill_factor
      )
    )
    
    run_env <- new.env(parent = globalenv())
    run_env$parameter_overrides <- overrides
    run_env$run_seed <- as.integer(input$seed)
    
    tryCatch({
      sys.source("model.R", envir = run_env)
      run_env$sim
    }, error = function(e) {
      validate(need(FALSE, paste("Simulation failed:", conditionMessage(e))))
    })
  }, ignoreInit = TRUE)
  
  output$summary <- renderText({
    dat <- sim_data()
    req(nrow(dat) > 0)
    
    final <- tail(dat, 1)
    
    paste0(
      "Completed day ", final$day,
      " | Cancer cells: ", final$cancer_total,
      " | T cells: ",
      final$T_tumor + final$T_viral + final$T_dual + final$T_none,
      " | Kills: ", sum(dat$kills)
    )
  })
  
  output$cancerPlot <- renderPlot({
    sim_data() %>%
      select(day, tumor_only, viral_only, dual, null) %>%
      pivot_longer(-day, names_to = "population", values_to = "cells") %>%
      ggplot(aes(day, cells, color = population)) +
      geom_line(linewidth = 1) +
      geom_point() +
      labs(x = "Day", y = "Living cancer cells", color = "Population") +
      theme_minimal(base_size = 16)
  })
  
  output$tcellPlot <- renderPlot({
    sim_data() %>%
      select(day, T_tumor, T_viral, T_dual, T_none) %>%
      pivot_longer(-day, names_to = "population", values_to = "cells") %>%
      ggplot(aes(day, cells, color = population)) +
      geom_line(linewidth = 1) +
      geom_point() +
      labs(x = "Day", y = "T cells", color = "Population") +
      theme_minimal(base_size = 16)
  })
  
  output$activityPlot <- renderPlot({
    sim_data() %>%
      select(day, active_T, cytokine) %>%
      pivot_longer(-day, names_to = "measure", values_to = "value") %>%
      ggplot(aes(day, value, color = measure)) +
      geom_line(linewidth = 1) +
      geom_point() +
      labs(x = "Day", y = "Count / level", color = "Measure") +
      theme_minimal(base_size = 16)
  })
  
  output$killsPlot <- renderPlot({
    ggplot(sim_data(), aes(day, kills)) +
      geom_col(fill = "#377EB8") +
      labs(x = "Day", y = "Cancer cells killed that day") +
      theme_minimal(base_size = 16)
  })
  
  output$download <- downloadHandler(
    filename = function() {
      paste0("simulation_results_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(sim_data(), file, row.names = FALSE)
    }
  )
}

shinyApp(ui, server)
