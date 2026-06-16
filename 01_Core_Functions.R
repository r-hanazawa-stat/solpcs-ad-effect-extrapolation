# ----------------------------------------------------------------------------
# 01_Core_Functions.R (ADNI / ADAS-Cog13 対応版)
# ----------------------------------------------------------------------------

library(deSolve)
library(dplyr)

maxtau <- 3000         
plot_maxtau <- 20     
trial_duration <- 1.5

# ★ 修正: ADAS13 (85点) のリミットを追加しました
score_limits_fading <- c("MMSE" = 0, "ADAS11" = 70, "ADAS13" = 85, "ADAS14" = 90, "CDR" = 16)

prog_func_sigmoid <- function(t, y, parms, outcome, ...) {
  gam <- parms; c <- y
  r <- if (outcome == "MMSE") { gam * c * (30 - c) / 30
  } else if (outcome == "CDR") { gam * c * (c - 18) / 18
  } else if (outcome == "ADAS14") { gam * c * (c - 90) / 90
  } else if (outcome == "ADAS13") { gam * c * (c - 85) / 85  # ★ ADAS13用を追加
  } else { gam * c * (c - 70) / 70 }
  return(list(r))
}

prog_func_glm <- function(t, y, parms, outcome, nu, ...) {
  gam <- parms; c <- y
  r <- if (outcome == "MMSE") { gam * c * (1 - (c / 30)^nu)
  } else if (outcome == "CDR") { gam * c * ((c / 18)^nu - 1)
  } else if (outcome == "ADAS14") { gam * c * ((c / 90)^nu - 1)
  } else if (outcome == "ADAS13") { gam * c * ((c / 85)^nu - 1) # ★ ADAS13用を追加
  } else { gam * c * ((c / 70)^nu - 1) }
  return(list(r))
}

# ★ 修正: 引数に solver_method を追加（デフォルトは "lsoda"）
generate_trajectory <- function(gamma_val, outcome, score_baseline, slowing_factor, model_type, init_score, solver_method = "lsoda") {
  
  init <- init_score
  time_seq <- seq(0, maxtau, by = 1/12)
  
  if (model_type == "GLM_nu0.5") {
    selected_func <- function(t, y, p, out, ...) prog_func_glm(t, y, p, out, nu = 0.5, ...)
  } else if (model_type == "GLM_nu2.0") {
    selected_func <- function(t, y, p, out, ...) prog_func_glm(t, y, p, out, nu = 2.0, ...)
  } else {
    selected_func <- prog_func_sigmoid
  }
  
  # ★ 修正: method 引数に solver_method を渡す
  ode_res <- ode(y = init, times = time_seq, func = selected_func, parms = gamma_val, outcome = outcome, method = solver_method)
  traj <- data.frame(DisTime = ode_res[, "time"], Pred = ode_res[, 2])
  
  max_out <- ifelse(outcome == "MMSE", 30, 0)
  if (outcome == "MMSE") { traj$Pred[traj$Pred > max_out] <- max_out } else { traj$Pred[traj$Pred < max_out] <- max_out }
  
  score_direction <- ifelse(traj$Pred[2] > traj$Pred[1], "increasing", "decreasing")
  placebo_curve <- approxfun(traj$DisTime, traj$Pred, rule = 2)
  traj_distinct <- traj %>% distinct(Pred, .keep_all = TRUE)
  inverse_placebo_curve <- approxfun(traj_distinct$Pred, traj_distinct$DisTime, rule = 2)
  
  t0 <- inverse_placebo_curve(score_baseline)
  if (is.na(t0)) return(NULL)
  
  change_from_baseline <- placebo_curve(t0 + trial_duration) - score_baseline
  score_at_trial_end_treated <- score_baseline + change_from_baseline * (1 - slowing_factor)
  t_equiv_for_delay <- inverse_placebo_curve(score_at_trial_end_treated)
  time_delay_at_trial_end <- (t0 + trial_duration) - t_equiv_for_delay
  
  initial_time_saving_rate <- time_delay_at_trial_end / trial_duration
  if(is.na(initial_time_saving_rate)) initial_time_saving_rate <- 0
  if(initial_time_saving_rate >= 0.999) initial_time_saving_rate <- 0.999
  
  traj_after_t0 <- traj %>% filter(DisTime >= t0)
  data_cont <- traj_after_t0 %>% mutate(DisTime = t0 + (DisTime - t0) * (1 / (1 - initial_time_saving_rate))) %>% filter(DisTime <= maxtau) %>% distinct(DisTime, .keep_all = TRUE)
  
  data_short1 <- data_cont %>% filter(DisTime <= (t0 + trial_duration))
  data_short2 <- traj_after_t0 %>% filter(DisTime > (t0 + trial_duration), DisTime <= maxtau - time_delay_at_trial_end) %>% mutate(DisTime = DisTime + time_delay_at_trial_end)
  data_short <- bind_rows(data_short1, data_short2) %>% distinct(DisTime, .keep_all = TRUE)
  
  score_limit <- score_limits_fading[outcome]
  time_step <- 1/12
  time_points_fade <- seq(t0, maxtau, by = time_step)
  fading_scores <- numeric(length(time_points_fade))
  fading_scores[1] <- score_baseline
  
  effect_faded <- FALSE
  faded_time_offset <- 0
  
  placebo_slope_func <- function(score) {
    t1 <- inverse_placebo_curve(score)
    h <- ifelse(score_direction == "increasing", 0.01, -0.01)
    t2 <- inverse_placebo_curve(score + h)
    if (is.na(t1) || is.na(t2) || t2 == t1) return(0)
    return(h / (t2 - t1))
  }
  
  for (i in 2:length(time_points_fade)) {
    current_score <- fading_scores[i-1]
    if(effect_faded){
      plac_time <- time_points_fade[i] - faded_time_offset
      change_in_score <- (placebo_curve(plac_time) - placebo_curve(plac_time - time_step))
      fading_scores[i] <- current_score + change_in_score
      next
    }
    fading_ratio <- if (score_direction == "increasing") {
      pmax(0, 1 - (current_score - score_baseline) / (score_limit - score_baseline))
    } else { pmax(0, 1 - (score_baseline - current_score) / (score_baseline - score_limit)) }
    
    ts_rate <- initial_time_saving_rate * fading_ratio
    if (time_points_fade[i] <= (t0 + trial_duration)) { ts_rate <- initial_time_saving_rate }
    
    slope <- placebo_slope_func(current_score)
    change_in_score <- slope * time_step * (1 - ts_rate)
    next_score <- current_score + change_in_score
    fading_scores[i] <- next_score
    
    has_faded_now <- if (score_direction == "increasing") next_score >= score_limit else next_score <= score_limit
    if(has_faded_now && !effect_faded){
      effect_faded <- TRUE
      time_at_fade <- time_points_fade[i]
      score_at_fade <- fading_scores[i]
      placebo_time_at_fade <- inverse_placebo_curve(score_at_fade)
      faded_time_offset <- time_at_fade - placebo_time_at_fade
    }
  }
  data_fade <- data.frame(DisTime = time_points_fade, Pred = fading_scores) %>% distinct(DisTime, .keep_all=TRUE)
  
  return(list(
    t0 = t0, traj_placebo = traj, 
    curve_short = approxfun(data_short$DisTime, data_short$Pred, rule = 2),
    curve_cont = approxfun(data_cont$DisTime, data_cont$Pred, rule = 2),
    curve_fade = approxfun(data_fade$DisTime, data_fade$Pred, rule = 2),
    data_short = data_short, data_cont = data_cont, data_fade = data_fade
  ))
}