############################################################
# CATS
# Cross reactivity in Antigen T cell interactionS
#
# Created by Darshak Bhatt
# Copyright (c) 2026 Darshak Bhatt
# Licensed under the MIT License.
# See the LICENSE file in the repository root for details.
############################################################


library(tidyverse)

if (exists("run_seed", inherits = TRUE)) {
  set.seed(run_seed)
} else {
  set.seed(123)
}


############################################################
# USER PARAMETERS
############################################################

pars <- list(
  
  # Simulation
  days = 10,
  
  # Initial cancer populations
  cancer_tumor = 250,
  cancer_viral = 250,
  cancer_dual = 0,
  cancer_null = 0,
  
  # Initial T-cell populations
  tcell_tumor = 50,
  tcell_viral = 0,
  tcell_dual = 0,
  tcell_none = 50,
  
  # Cancer dynamics
  cancer_division_rate = 0.6,
  cancer_death_rate = 0.1,
  
  # T-cell dynamics
  inactive_t_division = 0.3,
  active_t_division = 0.8,
  
  inactive_t_death = 0.2,
  active_t_death = 0.3,
  
  # Killing
  kill_probability = 1,
  cytokine_kill_factor = 2.0, #e.g. 2 = 2x% boost with help of cytokines
  encounters_per_tcell = 10,
  
  # Cytokine
  cytokine_per_active = 10,
  
  # External stimulation
  external_tumor_antigen = FALSE,
  external_viral_antigen = TRUE,

  # external antigen duration
  external_tumor_antigen_day = 2,
  external_tumor_antigen_duration = 2,
  
  external_viral_antigen_day = 1,
  external_viral_antigen_duration = 10
  
)

if (exists("parameter_overrides", inherits = TRUE)) {
  pars <- modifyList(pars, parameter_overrides)
}


############################################################
# CANCER CONSTRUCTOR
############################################################

create_cancer <- function(n, tumor, viral){
  
  tibble(
    id = seq_len(n),
    tumor = tumor,
    viral = viral,
    alive = TRUE
  )
}

############################################################
# T CELL CONSTRUCTOR
############################################################

create_tcell <- function(n, specificity){
  
  tibble(
    id = seq_len(n),
    specificity = specificity,
    active = FALSE,
    cytokine = 0
  )
}

############################################################
# INITIALIZE CANCER
############################################################

cancer <- bind_rows(
  
  create_cancer(
    pars$cancer_tumor,
    TRUE,
    FALSE
  ),
  
  create_cancer(
    pars$cancer_viral,
    FALSE,
    TRUE
  ),
  
  create_cancer(
    pars$cancer_dual,
    TRUE,
    TRUE
  ),
  
  create_cancer(
    pars$cancer_null,
    FALSE,
    FALSE
  )
  
)

cancer$id <- seq_len(nrow(cancer))

############################################################
# INITIALIZE T CELLS
############################################################

tcells <- bind_rows(
  
  create_tcell(
    pars$tcell_tumor,
    "tumor"
  ),
  
  create_tcell(
    pars$tcell_viral,
    "viral"
  ),
  
  create_tcell(
    pars$tcell_dual,
    "dual"
  ),
  
  create_tcell(
    pars$tcell_none,
    "none"
  )
  
)

tcells$id <- seq_len(nrow(tcells))

############################################################
# RECOGNITION
############################################################

recognizes <- function(spec, target){
  
  if(spec == "tumor")
    return(target$tumor)
  
  if(spec == "viral")
    return(target$viral)
  
  if(spec == "dual")
    return(target$tumor | target$viral)
  
  FALSE
}

############################################################
# EXTERNAL ACTIVATION
############################################################

activate_tcells <- function(tcells, day) {
  
  tcells$active <- FALSE
  
  tumor_antigen_present <-
    !is.null(pars$external_tumor_antigen_day) &&
    day >= pars$external_tumor_antigen_day &&
    day < pars$external_tumor_antigen_day +
    pars$external_tumor_antigen_duration
  
  viral_antigen_present <-
    !is.null(pars$external_viral_antigen_day) &&
    day >= pars$external_viral_antigen_day &&
    day < pars$external_viral_antigen_day +
    pars$external_viral_antigen_duration
  
  if (tumor_antigen_present) {
    tcells$active[
      tcells$specificity %in% c("tumor", "dual")
    ] <- TRUE
  }
  
  if (viral_antigen_present) {
    tcells$active[
      tcells$specificity %in% c("viral", "dual")
    ] <- TRUE
  }
  
  tcells$cytokine <- ifelse(
    tcells$active,
    pars$cytokine_per_active,
    0
  )
  
  tcells
}


############################################################
# T CELL KILLING
############################################################

perform_killing <- function(cancer, tcells){
  
  if(sum(cancer$alive)==0)
    return(list(cancer=cancer,
                tcells=tcells,
                kills=0))
  
  kills <- 0
  
  for(i in seq_len(nrow(tcells))){
    
    for(e in
        seq_len(pars$encounters_per_tcell)){
      
      live_idx <- which(cancer$alive)
      
      if(length(live_idx)==0)
        break
      
      target_idx <- sample(
        live_idx,
        1
      )
      
      target <- cancer[target_idx,]
      
      recog <- recognizes(
        tcells$specificity[i],
        target
      )
      
      if (recog) {
        tcells$active[i] <- TRUE
        
        p_kill <- pars$kill_probability
        
        # Cytokines from other active T cells boost cognate killing.
        # Scale by the fraction of the population that is active.
        active_fraction <- mean(tcells$active)
        p_kill <- p_kill * (
          1 + (pars$cytokine_kill_factor - 1) * active_fraction
        )
        p_kill <- min(p_kill, 1)
        
        if (runif(1) < p_kill) {
          cancer$alive[target_idx] <- FALSE
          kills <- kills + 1
        }
      }
      
    }
  }
  
  tcells$cytokine <-
    ifelse(
      tcells$active,
      pars$cytokine_per_active,
      0
    )
  
  list(
    cancer = cancer,
    tcells = tcells,
    kills = kills
  )
}

############################################################
# NATURAL CANCER DEATH
############################################################

apply_cancer_death <- function(cancer){
  
  live_idx <- which(cancer$alive)
  
  if(length(live_idx)==0)
    return(cancer)
  
  die <- runif(length(live_idx)) <
    pars$cancer_death_rate
  
  cancer$alive[
    live_idx[die]
  ] <- FALSE
  
  cancer
}

############################################################
# CANCER DIVISION
############################################################

divide_cancer <- function(cancer){
  
  live_cells <- cancer %>%
    filter(alive)
  
  if(nrow(live_cells)==0)
    return(cancer)
  
  offspring <- list()
  
  current_max_id <- max(cancer$id)
  
  for(i in seq_len(nrow(live_cells))){
    
    nchild <- rpois(
      1,
      pars$cancer_division_rate
    )
    
    if(nchild > 0){
      
      child <- live_cells[
        rep(i,nchild),
      ]
      
      child$id <-
        current_max_id +
        seq_len(nchild)
      
      current_max_id <-
        max(child$id)
      
      offspring[[length(
        offspring
      ) + 1]] <- child
    }
  }
  
  if(length(offspring)>0){
    
    cancer <- bind_rows(
      cancer,
      bind_rows(offspring)
    )
  }
  
  cancer
}

############################################################
# T CELL DEATH
############################################################

apply_tcell_death <- function(tcells){
  
  death_rate <- ifelse(
    tcells$active,
    pars$active_t_death,
    pars$inactive_t_death
  )
  
  survive <- runif(
    nrow(tcells)
  ) > death_rate
  
  tcells[survive,]
}

############################################################
# T CELL DIVISION
############################################################

divide_tcells <- function(tcells){
  
  if(nrow(tcells)==0)
    return(tcells)
  
  offspring <- list()
  
  current_max_id <- max(tcells$id)
  
  for(i in seq_len(nrow(tcells))){
    
    rate <- ifelse(
      tcells$active[i],
      pars$active_t_division,
      pars$inactive_t_division
    )
    
    nchild <- rpois(
      1,
      rate
    )
    
    if(nchild > 0){
      
      child <- tcells[
        rep(i,nchild),
      ]
      
      child$id <-
        current_max_id +
        seq_len(nchild)
      
      current_max_id <-
        max(child$id)
      
      offspring[[length(
        offspring
      ) + 1]] <- child
    }
  }
  
  if(length(offspring)>0){
    
    tcells <- bind_rows(
      tcells,
      bind_rows(offspring)
    )
  }
  
  tcells
}

############################################################
# STORAGE
############################################################

results <- list()

############################################################
# SIMULATION LOOP
############################################################

for(day in seq_len(pars$days)){
  
  tcells <- activate_tcells(tcells, day)
  
  out <- perform_killing(
    cancer,
    tcells
  )
  
  cancer <- out$cancer
  tcells <- out$tcells
  kills <- out$kills
  
  cancer <- apply_cancer_death(
    cancer
  )
  
  cancer <- divide_cancer(
    cancer
  )
  
  tcells <- apply_tcell_death(
    tcells
  )
  
  tcells <- divide_tcells(
    tcells
  )
  
  live <- cancer %>%
    filter(alive)
  
  results[[day]] <- tibble(
    
    day = day,
    
    cancer_total = nrow(live),
    
    tumor_only =
      sum(
        live$tumor &
          !live$viral
      ),
    
    viral_only =
      sum(
        !live$tumor &
          live$viral
      ),
    
    dual =
      sum(
        live$tumor &
          live$viral
      ),
    
    null =
      sum(
        !live$tumor &
          !live$viral
      ),
    
    T_tumor =
      sum(
        tcells$specificity==
          "tumor"
      ),
    
    T_viral =
      sum(
        tcells$specificity==
          "viral"
      ),
    
    T_dual =
      sum(
        tcells$specificity==
          "dual"
      ),
    
    T_none =
      sum(
        tcells$specificity==
          "none"
      ),
    
    active_T =
      sum(
        tcells$active
      ),
    
    cytokine =
      sum(
        tcells$cytokine
      ),
    
    kills = kills
  )
  
  
  if (sum(cancer$alive) == 0) {
    message("No living cancer cells remain; stopping at day ", day)
    break
  }
  
  
}

############################################################
# COMBINE RESULTS
############################################################

sim <- bind_rows(results)

############################################################
# EXPORT
############################################################

write.csv(
  sim,
  "simulation_results.csv",
  row.names = FALSE
)

############################################################
# FINAL COUNTS
############################################################
final <- tail(sim, 1)

cat(
  "Simulation complete | Days:", final$day,
  "| Cancer cells:", final$cancer_total,
  "| T cells:", final$T_tumor + final$T_viral +
    final$T_dual + final$T_none,
  "| Kills:", sum(sim$kills),
  "\n"
)
