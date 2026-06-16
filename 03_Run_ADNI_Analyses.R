rm(list = ls())

library(dplyr)
library(tidyr)
library(lme4)
library(deSolve)
library(openxlsx)


base_path <- "./datafolder" 
out_dir <- file.path(base_path, "Output")
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

outcomes <- c("MMSE", "ADAS11", "CDR")
score_limits_fading <- c("MMSE"=0, "ADAS11"=70, "CDR"=16)

slowing_factor <- 0.35
maxtau <- 3000         
trial_duration <- 1.5


prog_func_sigmoid <- function(t, y, parms, outcome, ...) {
  gam <- parms; c <- y
  r <- if (outcome == "MMSE") { gam * c * (30 - c) / 30
  } else if (outcome == "CDR") { gam * c * (c - 18) / 18
  } else { gam * c * (c - 70) / 70 }
  return(list(r))
}

generate_trajectory <- function(gamma_val, outcome, score_baseline, slowing_factor, init_score) {
  time_seq <- seq(0, maxtau, by = 1/12)
  ode_res <- ode(y = init_score, times = time_seq, func = prog_func_sigmoid, parms = gamma_val, outcome = outcome, method = "lsoda")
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
  
  effect_faded <- FALSE; faded_time_offset <- 0
  placebo_slope_func <- function(score) {
    t1 <- inverse_placebo_curve(score); h <- ifelse(score_direction == "increasing", 0.01, -0.01)
    t2 <- inverse_placebo_curve(score + h)
    if (is.na(t1) || is.na(t2) || t2 == t1) return(0)
    return(h / (t2 - t1))
  }
  
  for (i in 2:length(time_points_fade)) {
    current_score <- fading_scores[i-1]
    if(effect_faded){
      plac_time <- time_points_fade[i] - faded_time_offset
      fading_scores[i] <- current_score + (placebo_curve(plac_time) - placebo_curve(plac_time - time_step))
      next
    }
    fading_ratio <- if (score_direction == "increasing") { pmax(0, 1 - (current_score - score_baseline) / (score_limit - score_baseline))
    } else { pmax(0, 1 - (score_baseline - current_score) / (score_baseline - score_limit)) }
    
    ts_rate <- initial_time_saving_rate * fading_ratio
    if (time_points_fade[i] <= (t0 + trial_duration)) ts_rate <- initial_time_saving_rate
    
    slope <- placebo_slope_func(current_score)
    fading_scores[i] <- current_score + slope * time_step * (1 - ts_rate)
    
    has_faded_now <- if (score_direction == "increasing") fading_scores[i] >= score_limit else fading_scores[i] <= score_limit
    if(has_faded_now && !effect_faded){
      effect_faded <- TRUE; faded_time_offset <- time_points_fade[i] - inverse_placebo_curve(fading_scores[i])
    }
  }
  data_fade <- data.frame(DisTime = time_points_fade, Pred = fading_scores) %>% distinct(DisTime, .keep_all=TRUE)
  
  return(list(t0 = t0, traj_placebo = traj, curve_short = approxfun(data_short$DisTime, data_short$Pred, rule = 2), curve_cont = approxfun(data_cont$DisTime, data_cont$Pred, rule = 2), curve_fade = approxfun(data_fade$DisTime, data_fade$Pred, rule = 2)))
}



ADNI_Raw <- read.csv(file.path(base_path, "ADNI_Origin.csv"), header = TRUE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))

Data_Temp <- ADNI_Raw %>% 
  filter(AB %in% c("Posi", "Positive", "Ab+", "1", "Nega")) %>% 
  filter(bl_MMSE >= 16 & bl_MMSE <= 26) %>%
  filter(bl_Diagnostic != "CN" | bl_Diagnostic != "SMC") %>% 
  mutate(
    USUBJID = ID,
    MONTH = M,
    TRIAL = "ADNI", 
    TRTG = 0,       
    ALL = 1,        
    MMSERN = as.numeric(MMSE), 
    MMSEBLVALTR = as.numeric(bl_MMSE),
    MMSECHGBLTR = as.numeric(MMSE) - as.numeric(bl_MMSE),
    bl_MMSE = as.numeric(bl_MMSE), 
    ADAS11RN = as.numeric(ADAS11),
    ADAS11BLVALTR = as.numeric(bl_ADAS11),
    ADAS11CHGBLTR = as.numeric(ADAS11) - as.numeric(bl_ADAS11),
    bl_ADAS11 = as.numeric(bl_ADAS11),
    CDRRN = as.numeric(CDRSB),
    CDRBLVALTR = as.numeric(bl_CDRSB),
    CDRCHGBLTR = as.numeric(CDRSB) - as.numeric(bl_CDRSB),
    bl_CDR = as.numeric(bl_CDRSB),
    Visit_year = as.numeric(Visit_year),
    bl_Diagnostic = as.factor(bl_Diagnostic)
  ) %>% filter(!is.na(MONTH))

Valid_Subjects <- Data_Temp %>%
  group_by(USUBJID) %>%
  summarise(
    Has_Baseline_All = any(MONTH == 0 & !is.na(MMSERN) & !is.na(ADAS11RN) & !is.na(CDRRN)),
    Has_Followup_All = any(MONTH > 0 & !is.na(MMSERN) & !is.na(ADAS11RN) & !is.na(CDRRN))
  ) %>%
  filter(Has_Baseline_All & Has_Followup_All) %>% pull(USUBJID)

Data_Origin <- Data_Temp %>% filter(USUBJID %in% Valid_Subjects)

n_subjects <- length(unique(Data_Origin$USUBJID))

results_table <- list()
gamma_save_list <- list()

for (out in outcomes) {
  cat(paste0("  -> Estimating Gamma for ", out, "...\n"))
  
  if (out == "MMSE") { out_col <- "MMSERN"; chg_col <- "MMSECHGBLTR"
  } else if (out == "ADAS11") { out_col <- "ADAS11RN"; chg_col <- "ADAS11CHGBLTR"
  } else if (out == "CDR") { out_col <- "CDRRN"; chg_col <- "CDRCHGBLTR" }
  
  df <- Data_Origin %>% filter(!is.na(.data[[out_col]]) & !is.na(.data[[chg_col]]) & !is.na(Visit_year) & !is.na(bl_Diagnostic))
  
  model <- lmer(as.formula(paste0(chg_col, " ~ 0 + bl_Diagnostic:Visit_year + (0 + Visit_year|USUBJID)")), 
                data = df, control = lmerControl(optim="Nelder_Mead"), REML = FALSE)
  
  fixed_effects <- fixef(model)
  ran_ef <- ranef(model)$USUBJID
  
  Est <- df %>% filter(MONTH == 0) %>% select(USUBJID, bl_Diagnostic) %>% distinct() %>% mutate(USUBJID = as.character(USUBJID))
  Est$Fixed_Name <- paste0("bl_Diagnostic", Est$bl_Diagnostic, ":Visit_year")
  fix_df <- data.frame(Fixed_Name = names(fixed_effects), Fixed_Effect = unname(fixed_effects), stringsAsFactors = FALSE)
  ran_df <- data.frame(USUBJID = as.character(rownames(ran_ef)), Random_Effect = ran_ef$Visit_year, stringsAsFactors = FALSE)
  
  Est <- Est %>% left_join(ran_df, by="USUBJID") %>% left_join(fix_df, by="Fixed_Name")
  Est$Tilde_Beta <- Est$Fixed_Effect + Est$Random_Effect
  
  Mean_df <- df %>% group_by(USUBJID) %>% summarise(Mean = mean(.data[[out_col]], na.rm=TRUE)) %>% mutate(USUBJID = as.character(USUBJID))
  Est <- Est %>% left_join(Mean_df, by="USUBJID")
  
  if (out == "MMSE") { Est <- Est %>% filter(Tilde_Beta < 0) %>% mutate(RMean = Mean * (30 - Mean) / 30)
  } else if (out == "ADAS11") { Est <- Est %>% filter(Tilde_Beta > 0) %>% mutate(RMean = Mean * (Mean - 70) / 70)
  } else if (out == "CDR") { Est <- Est %>% filter(Tilde_Beta > 0) %>% mutate(RMean = Mean * (Mean - 18) / 18) }
  
  gamma_model <- lm(Tilde_Beta ~ 0 + RMean, data = Est)
  gam_est <- coef(gamma_model)["RMean"]
  ci <- confint(gamma_model, level = 0.95)
  gam_lci <- ci[1]; gam_uci <- ci[2]
  
  base_data <- Data_Origin %>% filter(MONTH == 0)
  bs_score <- median(base_data[[out_col]], na.rm=TRUE) 
  
  if (out == "MMSE") {
    init_val <- max(base_data[[out_col]], na.rm=TRUE); if (init_val == 30) init_val <- 29
  } else if (out == "ADAS11") {
    init_val <- min(base_data[[out_col]], na.rm=TRUE); if (init_val == 0) init_val <- 1
  } else if (out == "CDR") {
    init_val <- min(base_data[[out_col]], na.rm=TRUE); if (init_val == 0) init_val <- 1
  }
  
  out_for_gamma <- switch(out, "MMSE"="MMSE", "ADAS11"="ADAS11", "CDR"="CDR")
  gamma_save_list[[length(gamma_save_list) + 1]] <- data.frame(Trial = "ADNI", Outcome = out_for_gamma, Gamma = gam_est, Gamma_95CI_L = gam_lci, Gamma_95CI_U = gam_uci, Init_Val = init_val)
  
  suppressWarnings({
    res_est <- generate_trajectory(gam_est, out, bs_score, slowing_factor, init_val)
    res_lci <- generate_trajectory(gam_lci, out, bs_score, slowing_factor, init_val)
    res_uci <- generate_trajectory(gam_uci, out, bs_score, slowing_factor, init_val)
  })
  if(is.null(res_est)) next
  
  inverse_placebo_mean_curve <- approxfun(res_est$traj_placebo$Pred, res_est$traj_placebo$DisTime, rule = 2)
  t0_mean <- res_est$t0
  
  calc_cross_delay <- function(years, res_obj) {
    target_abs_time <- res_obj$t0 + years
    if (target_abs_time > maxtau) return(c(NA, NA, NA))
    time_plac_mean_short <- inverse_placebo_mean_curve(res_obj$curve_short(target_abs_time))
    time_plac_mean_cont  <- inverse_placebo_mean_curve(res_obj$curve_cont(target_abs_time))
    time_plac_mean_fade  <- inverse_placebo_mean_curve(res_obj$curve_fade(target_abs_time))
    
    delay_short <- (target_abs_time - res_obj$t0) - (time_plac_mean_short - t0_mean)
    delay_cont  <- (target_abs_time - res_obj$t0) - (time_plac_mean_cont - t0_mean)
    delay_fade  <- (target_abs_time - res_obj$t0) - (time_plac_mean_fade - t0_mean)
    return(c(delay_short, delay_cont, delay_fade))
  }
  
  delays_5_est <- calc_cross_delay(5, res_est); delays_5_lci <- calc_cross_delay(5, res_lci); delays_5_uci <- calc_cross_delay(5, res_uci)
  delays_10_est <- calc_cross_delay(10, res_est); delays_10_lci <- calc_cross_delay(10, res_lci); delays_10_uci <- calc_cross_delay(10, res_uci)
  
  format_delay_ci <- function(idx, est, lci, uci) {
    v_est <- est[idx]; v_l <- min(lci[idx], uci[idx]); v_u <- max(lci[idx], uci[idx])
    sprintf("%.2f [%.2f, %.2f]", v_est, pmin(v_l, v_u), pmax(v_l, v_u))
  }
  
  
  t0_str <- sprintf("%.2f [%.2f, %.2f]", t0_mean, min(res_lci$t0, res_uci$t0), max(res_lci$t0, res_uci$t0))
  
  str_short <- paste(format_delay_ci(1, delays_5_est, delays_5_lci, delays_5_uci), "/", format_delay_ci(1, delays_10_est, delays_10_lci, delays_10_uci))
  str_cont  <- paste(format_delay_ci(2, delays_5_est, delays_5_lci, delays_5_uci), "/", format_delay_ci(2, delays_10_est, delays_10_lci, delays_10_uci))
  str_fade  <- paste(format_delay_ci(3, delays_5_est, delays_5_lci, delays_5_uci), "/", format_delay_ci(3, delays_10_est, delays_10_lci, delays_10_uci))
  
  out_for_table <- switch(out, "MMSE"="MMSE", "ADAS11"="ADAS-Cog11", "CDR"="CDR-SB")
  
  results_table[[length(results_table) + 1]] <- data.frame(
    Cohort = sprintf("ADNI (n = %d)", n_subjects), Outcome = out_for_table, ` ` = "", 
    `Baseline time, year [95% CI]` = t0_str, # ★ カラム名を変更
    `Enduring short-term delay, year` = str_short,
    `Stage-dependent fading slowing, year` = str_fade, `Stage-independent continued slowing, year` = str_cont,
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

final_table <- bind_rows(results_table)
write.xlsx(final_table, file = file.path(out_dir, "Table_S3_ADNI_Results.xlsx"), rowNames = FALSE, overwrite = TRUE)
write.csv(bind_rows(gamma_save_list), file.path(base_path, "ADNI_Gamma_Results.csv"), row.names = FALSE)
