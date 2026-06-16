
rm(list = ls())

library(ggplot2)
library(dplyr)
library(patchwork)
library(deSolve)


path_master_gamma <- "./folder/Master_Gamma_Results_GLM.csv"
path_adni_gamma   <- "./folder/ADNI_Gamma_Results.csv"  
out_dir           <- "./folder/Output/Figures"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

plot_maxtau <- 20
outcomes <- c("MMSE", "ADAS11", "ADAS14", "CDR")
outcome_labels <- c("MMSE"="MMSE", "ADAS11"="ADAS-Cog11", "ADAS14"="ADAS-Cog14", "CDR"="CDR-SB")

ode_inits_4trials <- list(
  "LZAM" = c("MMSE"=29, "ADAS11"=3, "ADAS14"=7, "CDR"=1.0),
  "LZAN" = c("MMSE"=29, "ADAS11"=3, "ADAS14"=5, "CDR"=0.5),
  "LFAN" = c("MMSE"=28, "ADAS11"=3, "ADAS14"=5, "CDR"=0.5),
  "LFBC" = c("MMSE"=29, "ADAS11"=5, "ADAS14"=9, "CDR"=0.5)
)

prog_func_sigmoid <- function(t, y, parms, outcome, ...) {
  gam <- parms; c <- y
  r <- if (outcome == "MMSE") { gam * c * (30 - c) / 30
  } else if (outcome %in% c("CDR", "CDRSB")) { gam * c * (c - 18) / 18
  } else if (outcome == "ADAS14") { gam * c * (c - 90) / 90
  } else { gam * c * (c - 70) / 70 }
  return(list(r))
}

get_traj <- function(gamma_val, outcome, init_score) {
  time_seq <- seq(0, plot_maxtau, by = 1/12)
  ode_res <- ode(y = init_score, times = time_seq, func = prog_func_sigmoid, parms = gamma_val, outcome = outcome, method = "lsoda")
  traj <- data.frame(DisTime = ode_res[, "time"], Pred = ode_res[, 2])
  max_out <- ifelse(outcome == "MMSE", 30, 0)
  if (outcome == "MMSE") { traj$Pred[traj$Pred > max_out] <- max_out } else { traj$Pred[traj$Pred < max_out] <- max_out }
  return(traj)
}

if (!file.exists(path_master_gamma)) stop("Master_Gamma_Results_GLM.csv が見つかりません．")
if (!file.exists(path_adni_gamma)) stop("ADNI_Gamma_Results.csv が見つかりません．")

df_4trials <- read.csv(path_master_gamma) %>% filter(Analysis_Type == "Normal")
df_adni    <- read.csv(path_adni_gamma)

plot_list <- list()


for (out in outcomes) {
  plot_data_mean <- data.frame(); plot_data_band <- data.frame()
  
  for (trial in c("LZAM", "LZAN", "LFAN", "LFBC")) {
    row_data <- df_4trials %>% filter(Trial == trial, Outcome == out)
    if (nrow(row_data) > 0) {
      init_val <- ode_inits_4trials[[trial]][out]
      traj_est <- get_traj(row_data$Gamma[1], out, init_val)
      traj_lci <- get_traj(row_data$Gamma_95CI_L[1], out, init_val)
      traj_uci <- get_traj(row_data$Gamma_95CI_U[1], out, init_val)
      
      plot_data_mean <- bind_rows(plot_data_mean, traj_est %>% mutate(Cohort = trial))
      plot_data_band <- bind_rows(plot_data_band, data.frame(DisTime = traj_est$DisTime, MinPred = pmin(traj_lci$Pred, traj_uci$Pred), MaxPred = pmax(traj_lci$Pred, traj_uci$Pred), Cohort = trial))
    }
  }
  
  if (out != "ADAS14") {
    row_data <- df_adni %>% filter(Outcome == out)
    if (nrow(row_data) > 0) {
      init_val <- row_data$Init_Val[1] 
      traj_est <- get_traj(row_data$Gamma[1], out, init_val)
      traj_lci <- get_traj(row_data$Gamma_95CI_L[1], out, init_val)
      traj_uci <- get_traj(row_data$Gamma_95CI_U[1], out, init_val)
      
      plot_data_mean <- bind_rows(plot_data_mean, traj_est %>% mutate(Cohort = "ADNI"))
      plot_data_band <- bind_rows(plot_data_band, data.frame(DisTime = traj_est$DisTime, MinPred = pmin(traj_lci$Pred, traj_uci$Pred), MaxPred = pmax(traj_lci$Pred, traj_uci$Pred), Cohort = "ADNI"))
    }
  }
  
  if (nrow(plot_data_mean) > 0) {
    levels_order <- c("ADNI", "LZAM", "LZAN", "LFAN", "LFBC")
    labels_order <- c("ADNI", "EXPEDITION", "EXPEDITION2", "IDENTITY", "IDENTITY2")
    plot_data_mean$Cohort <- factor(plot_data_mean$Cohort, levels = levels_order, labels = labels_order)
    plot_data_band$Cohort <- factor(plot_data_band$Cohort, levels = levels_order, labels = labels_order)
    
    cohort_colors <- c("ADNI" = "black", "EXPEDITION" = "#E69F00", "EXPEDITION2" = "#56B4E9", "IDENTITY" = "#009E73", "IDENTITY2" = "#D55E00")
    cohort_linetypes <- c("ADNI" = "solid", "EXPEDITION" = "dashed", "EXPEDITION2" = "dotdash", "IDENTITY" = "dotted", "IDENTITY2" = "longdash")
    cohort_sizes <- c("ADNI" = 1.2, "EXPEDITION" = 0.8, "EXPEDITION2" = 0.8, "IDENTITY" = 0.8, "IDENTITY2" = 0.8)
    
    shared_guide <- guide_legend(nrow = 2, byrow = TRUE)
    
    p <- ggplot() +
      geom_ribbon(data = plot_data_band, aes(x = DisTime, ymin = MinPred, ymax = MaxPred, fill = Cohort), alpha = 0.15, show.legend = FALSE) +
      geom_line(data = plot_data_mean, aes(x = DisTime, y = Pred, color = Cohort, linetype = Cohort, linewidth = Cohort)) +
      labs(title = outcome_labels[out], x = "Time from Disease Onset (Years)", y = outcome_labels[out]) +
      scale_color_manual(values = cohort_colors, name = NULL, drop = FALSE, limits = labels_order) +
      scale_linetype_manual(values = cohort_linetypes, name = NULL, drop = FALSE, limits = labels_order) +
      scale_linewidth_manual(values = cohort_sizes, name = NULL, drop = FALSE, limits = labels_order) +
      scale_fill_manual(values = cohort_colors, guide = "none", drop = FALSE, limits = labels_order) + 
      coord_cartesian(xlim = c(0, plot_maxtau)) +
      theme_classic() +
      theme(
        legend.position = "bottom",
        legend.title = element_blank(), 
        legend.text = element_text(size = 10),
        legend.box.spacing = unit(0, "pt") 
      ) +
      guides(
        color = shared_guide,
        linetype = shared_guide,
        linewidth = shared_guide
      )
    
    if (out == "MMSE") {
      p <- p + scale_y_continuous(name = "MMSE", trans = "reverse", breaks = seq(0, 30, by = 5), limits = c(30, 0)) +
        theme(legend.position = "bottom",
              legend.title = element_blank(), 
              legend.text = element_text(size = 10),
              legend.box.spacing = unit(0, "pt") )
    } else if (out == "ADAS11") {
      p <- p + scale_y_continuous(breaks = seq(0, 70, by = 10), limits = c(0, 70)) +
        theme(legend.position = "none") +
        guides(color = "none", linetype = "none", linewidth = "none") 
    } else if (out == "ADAS14") {
      p <- p + scale_y_continuous(breaks = seq(0, 90, by = 15), limits = c(0, 90)) +
        theme(legend.position = "none") +
        guides(color = "none", linetype = "none", linewidth = "none") 
    } else if (out == "CDR") {
      p <- p + scale_y_continuous(breaks = seq(0, 18, by = 3), limits = c(0, 18)) +
        theme(legend.position = "none") +
        guides(color = "none", linetype = "none", linewidth = "none") 
    }
    
    plot_list[[out]] <- p
  } else {
    plot_list[[out]] <- ggplot() + theme_void() + ggtitle(paste(outcome_labels[out], "\n(No Data)"))
  }
}

if (length(plot_list) == 4) {
  final_plot <- wrap_plots(
    plot_list[["MMSE"]],
    plot_list[["ADAS11"]],
    plot_list[["ADAS14"]],
    plot_list[["CDR"]],
    ncol = 2
  ) + 
    plot_layout(guides = "collect") & 
    theme(legend.position = "bottom")
  
  ggsave(file.path(out_dir, "Placebo_5Cohorts_withCI.tif"), final_plot, width = 7.5, height = 6.5, units = "in", dpi = 600, bg = "white")

}