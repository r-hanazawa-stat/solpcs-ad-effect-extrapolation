# ----------------------------------------------------------------------------
# 02_Run_Analyses.R
# 実行計画マトリクスに基づく全パターンのシミュレーションと結果出力
# ----------------------------------------------------------------------------

library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyr)
library(openxlsx)

# --- パス設定 ---
base_path <- "./260526_BMC_revised_program" # 作業フォルダのパスに変更してください
source(file.path(base_path, "01_Core_Functions.R"))
# --- フォルダの自動作成 ---
if(!dir.exists(file.path(base_path, "Output", "Figures"))) dir.create(file.path(base_path, "Output", "Figures"), recursive = TRUE)
if(!dir.exists(file.path(base_path, "Output", "Tables"))) dir.create(file.path(base_path, "Output", "Tables"), recursive = TRUE)

# ★ 修正: analysis_plan に "Sens_ode45" の行を追加しました
analysis_plan <- data.frame(
  Analysis_ID     = c("Primary", "Sens_MI", "Sens_GLM_0.5", "Sens_GLM_2.0", "Sens_Trt_29", "Sens_Trt_19.5", "Sens_ode45"),
  Data_Target     = c("Normal",  "MI",      "GLM_nu0.5",    "GLM_nu2.0",    "Normal",      "Normal",        "Normal"),
  Model_Type      = c("Sigmoid", "Sigmoid", "GLM_nu0.5",    "GLM_nu2.0",    "Sigmoid",     "Sigmoid",       "Sigmoid"),
  Solver_Method   = c("lsoda",   "lsoda",   "lsoda",        "lsoda",        "lsoda",       "lsoda",         "ode45"),
  Slowing_Factor  = c(0.35,      0.35,      0.35,           0.35,           0.29,          0.195,           0.35),
  stringsAsFactors = FALSE
)

# --- データ読み込み ---
df_gamma <- read.csv(file.path(base_path, "Master_Gamma_Results_GLM.csv"))
df_ape <- read.csv(file.path(base_path, "Master_APE_Results_GLM.csv"))
trials <- c("LZAM", "LZAN", "LFAN", "LFBC")
outcomes <- c("MMSE", "ADAS11", "ADAS14", "CDR")
trial_labels <- c("LZAM"="EXPEDITION1", "LZAN"="EXPEDITION2", "LFAN"="IDENTITY1", "LFBC"="IDENTITY2")
outcome_labels <- c("MMSE"="MMSE", "ADAS11"="ADAS-Cog11", "ADAS14"="ADAS-Cog14", "CDR"="CDR-SB")

baseline_matrix <- list(
  "LZAM" = c("MMSE"=21, "ADAS11"=20, "ADAS14"=32, "CDR"=4.5),
  "LZAN" = c("MMSE"=21, "ADAS11"=21, "ADAS14"=32, "CDR"=4.5),
  "LFAN" = c("MMSE"=21, "ADAS11"=21, "ADAS14"=34, "CDR"=5.0),
  "LFBC" = c("MMSE"=21, "ADAS11"=23, "ADAS14"=34, "CDR"=5.0)
)
ode_inits_matrix <- list(
  "LZAM" = c("MMSE"=29, "ADAS11"=3, "ADAS14"=7, "CDR"=1.0),
  "LZAN" = c("MMSE"=29, "ADAS11"=3, "ADAS14"=5, "CDR"=0.5),
  "LFAN" = c("MMSE"=28, "ADAS11"=3, "ADAS14"=5, "CDR"=0.5),
  "LFBC" = c("MMSE"=29, "ADAS11"=5, "ADAS14"=9, "CDR"=0.5)
)

for (row_idx in 1:nrow(analysis_plan)) {
  current_plan <- analysis_plan[row_idx, ]
  df_target <- df_gamma %>% filter(Analysis_Type == current_plan$Data_Target)
  df_target_ape <- df_ape %>% filter(Analysis_Type == current_plan$Data_Target)
  results_table <- list()
  
  for (tr in trials) {
    tr_label <- trial_labels[tr]
    plots_for_trial <- list()
    
    for (out in outcomes) {
      out_label <- outcome_labels[out]
      row_data <- df_target %>% filter(Trial == tr, Outcome == out)
      if (nrow(row_data) == 0) next
      
      bs_score <- baseline_matrix[[tr]][out]
      init_val <- ode_inits_matrix[[tr]][out]
      
      # ★ 修正: current_plan$Solver_Method を引数として渡す
      res_est <- generate_trajectory(row_data$Gamma, out, bs_score, current_plan$Slowing_Factor, current_plan$Model_Type, init_val, current_plan$Solver_Method)
      res_lci <- generate_trajectory(row_data$Gamma_95CI_L, out, bs_score, current_plan$Slowing_Factor, current_plan$Model_Type, init_val, current_plan$Solver_Method)
      res_uci <- generate_trajectory(row_data$Gamma_95CI_U, out, bs_score, current_plan$Slowing_Factor, current_plan$Model_Type, init_val, current_plan$Solver_Method)
      
      if (is.null(res_est) || is.null(res_lci) || is.null(res_uci)) next
      
      traj_distinct <- res_est$traj_placebo %>% distinct(Pred, .keep_all = TRUE)
      inverse_placebo_mean_curve <- approxfun(traj_distinct$Pred, traj_distinct$DisTime, rule = 2)
      t0_mean <- res_est$t0
      
      calc_cross_delay <- function(years, res_obj) {
        target_abs_time <- res_obj$t0 + years
        if (target_abs_time > maxtau) return(c(NA, NA, NA))
        
        score_short <- res_obj$curve_short(target_abs_time)
        score_cont  <- res_obj$curve_cont(target_abs_time)
        score_fade  <- res_obj$curve_fade(target_abs_time)
        
        time_plac_mean_short <- inverse_placebo_mean_curve(score_short)
        time_plac_mean_cont  <- inverse_placebo_mean_curve(score_cont)
        time_plac_mean_fade  <- inverse_placebo_mean_curve(score_fade)
        
        delay_short <- (target_abs_time - res_obj$t0) - (time_plac_mean_short - t0_mean)
        delay_cont  <- (target_abs_time - res_obj$t0) - (time_plac_mean_cont - t0_mean)
        delay_fade  <- (target_abs_time - res_obj$t0) - (time_plac_mean_fade - t0_mean)
        
        return(c(delay_short, delay_cont, delay_fade))
      }
      
      delays_5_est <- calc_cross_delay(5, res_est)
      delays_5_lci <- calc_cross_delay(5, res_lci)
      delays_5_uci <- calc_cross_delay(5, res_uci)
      
      delays_10_est <- calc_cross_delay(10, res_est)
      delays_10_lci <- calc_cross_delay(10, res_lci)
      delays_10_uci <- calc_cross_delay(10, res_uci)
      
      # ★ 修正: 信頼区間の区切りを [, ] (半角カンマ＋半角スペース) に変更しました
      t0_str <- sprintf("%.2f [%.2f, %.2f]", res_est$t0, min(res_lci$t0, res_uci$t0), max(res_lci$t0, res_uci$t0))
      format_delay_ci <- function(idx, est, lci, uci) {
        v_est <- est[idx]; v_l <- min(lci[idx], uci[idx]); v_u <- max(lci[idx], uci[idx])
        sprintf("%.2f [%.2f, %.2f]", v_est, pmin(v_l, v_u), pmax(v_l, v_u))
      }
      
      str_short <- paste(format_delay_ci(1, delays_5_est, delays_5_lci, delays_5_uci), "/", format_delay_ci(1, delays_10_est, delays_10_lci, delays_10_uci))
      str_cont  <- paste(format_delay_ci(2, delays_5_est, delays_5_lci, delays_5_uci), "/", format_delay_ci(2, delays_10_est, delays_10_lci, delays_10_uci))
      str_fade  <- paste(format_delay_ci(3, delays_5_est, delays_5_lci, delays_5_uci), "/", format_delay_ci(3, delays_10_est, delays_10_lci, delays_10_uci))
      
      row_ape <- df_target_ape %>% filter(Trial == tr, Outcome == out)
      std_ape_val <- if(nrow(row_ape) > 0) sprintf("%.3f", row_ape$Std_APE[1]) else "NA"
      
      results_table[[length(results_table) + 1]] <- data.frame(
        Trial = tr_label, Outcome = out_label, Standardized_APE = std_ape_val, Baseline_time_t0 = t0_str,
        Enduring_short_term = str_short, Stage_dependent_fading = str_fade, Stage_independent_continued = str_cont,
        stringsAsFactors = FALSE
      )
      
      create_band_df <- function(res_m, res_l, res_u) {
        func_l <- approxfun(res_l$traj_placebo$DisTime, res_l$traj_placebo$Pred, rule = 2)
        func_u <- approxfun(res_u$traj_placebo$DisTime, res_u$traj_placebo$Pred, rule = 2)
        data.frame(DisTime = res_m$traj_placebo$DisTime, 
                   MinPred = pmin(func_l(res_m$traj_placebo$DisTime), func_u(res_m$traj_placebo$DisTime)), 
                   MaxPred = pmax(func_l(res_m$traj_placebo$DisTime), func_u(res_m$traj_placebo$DisTime))) %>% 
          filter(DisTime <= plot_maxtau)
      }
      band_plac <- create_band_df(res_est, res_lci, res_uci)
      
      df_plot <- bind_rows(
        res_est$traj_placebo %>% mutate(Scenario = "Placebo-arm progression"),
        res_est$data_short %>% mutate(Scenario = "Enduring short-term delay"),
        res_est$data_fade %>% mutate(Scenario = "Stage-dependent fading slowing"),
        res_est$data_cont %>% mutate(Scenario = "Stage-independent continued slowing")
      ) %>% filter(DisTime <= plot_maxtau)
      
      df_plot$Scenario <- factor(df_plot$Scenario, levels = c("Placebo-arm progression", "Enduring short-term delay", "Stage-dependent fading slowing", "Stage-independent continued slowing"))
      t0_y_pos <- if(out == "MMSE") Inf else -Inf
      
      p <- ggplot() +
        geom_ribbon(data = band_plac, aes(x = DisTime, ymin = MinPred, ymax = MaxPred), fill = "gray80", alpha = 0.5) +
        geom_line(data = df_plot, aes(x = DisTime, y = Pred, color = Scenario, linetype = Scenario), linewidth = 0.9) +
        geom_vline(xintercept = res_est$t0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
        annotate("text", x = res_est$t0, y = t0_y_pos, label = "t0", vjust = -1, hjust = -0.2, color = "gray50", fontface = "italic") +
        labs(title = out_label, x = "Time from Disease Onset (Years)", y = out_label) +
        scale_color_manual(values = c("black", "#d95f02", "#7570b3", "#1b9e77")) +
        scale_linetype_manual(values = c("solid", "dashed", "dotdash", "dotted")) +
        coord_cartesian(xlim = c(0, plot_maxtau)) + theme_classic() + theme(legend.position = "bottom", legend.title = element_blank())
      
      # ★ 修正: ADAS11 の縦軸の上限を 70 に調整しました
      if (out == "MMSE") p <- p + scale_y_continuous(trans = "reverse", breaks = seq(0,30,5), limits = c(30,0))
      else if (out == "CDR") p <- p + scale_y_continuous(breaks = seq(0,18,3), limits = c(0,18))
      else if (out == "ADAS11") p <- p + scale_y_continuous(breaks = seq(0,70,10), limits = c(0,70))
      else p <- p + scale_y_continuous(breaks = seq(0,90,10), limits = c(0,90))
      
      plots_for_trial[[out]] <- p
    }
    
    if(length(plots_for_trial) > 0){
      final_plot <- wrap_plots(plots_for_trial, ncol = 2, guides = "collect") & theme(legend.position = 'bottom') & guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))
      ggsave(file.path(base_path, "Output", "Figures", paste0(current_plan$Analysis_ID, "_", tr, ".tif")), final_plot, width = 7.5, height = 6.5, units = "in", dpi = 600, bg = "white")
    }
  }
  
  if (length(results_table) > 0) {
    outcome_order <- c("MMSE", "ADAS-Cog11", "ADAS-Cog14", "CDR-SB")
    final_df <- bind_rows(results_table) %>% mutate(Outcome = factor(Outcome, levels = outcome_order)) %>% arrange(Trial, Outcome)
    write.xlsx(final_df, file = file.path(base_path, "Output", "Tables", paste0(current_plan$Analysis_ID, "_Results.xlsx")), rowNames = FALSE, overwrite = TRUE)
  }
}
cat("\nすべての解析および作図が完了しました．\n")