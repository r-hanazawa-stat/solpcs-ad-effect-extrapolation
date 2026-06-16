

if(TrialName == "EXP"){
  Data <- Data_Origin %>% filter(TRIAL == "LZAM"|TRIAL == "LZAN")
} else if (TrialName == "IDE"){
  Data <- Data_Origin %>% filter(TRIAL == "LFAN"|TRIAL == "LFBC")
} else if (TrialName == "ALL"){
  Data <- Data_Origin %>% filter(TRIAL != "LZAX")
} else{
  Data <- Data_Origin %>% filter(TRIAL == TrialName)
}

Data <- subset(Data, !is.na(Data$MONTH))
Data$MONTH <- as.integer(Data$MONTH)
Data <- subset(Data, !is.na(Data$MMSEBLVALTR))
Data <- Data[complete.cases(Data[,RiskFactor, drop=FALSE]),]

Data$Visit_year <- Data$MONTH/12
Data$bl_Diagnostic <- ifelse(Data$MMSEBLVALTR >= 20, "mild AD", "moderate AD")

Out <- paste0(Outcome, "RN")
DifOutcome <- paste0(Outcome, "CHGBLTR")
BLOutcome <- paste0(Outcome, "BLVALTR")
BL <- paste0("bl_", Outcome)

Data[[Outcome]] <- Data[[Out]]
Data$DifOutcome <- Data[[DifOutcome]]
Data[[BL]] <- Data[[BLOutcome]]


Data <- subset(Data, !is.na(Data[[BL]]))
# Data <- subset(Data, !is.na(Data[[Outcome]]))
Data <- subset(Data, !is.na(Data$Visit_year))
Data <- subset(Data, !is.na(Data$bl_Diagnostic))

# Data$DifOutcome[is.na(Data$DifOutcome)] <- 0

Data$ID <- Data$USUBJID
Data <- Data %>% distinct(ID, Visit_year, .keep_all = TRUE)

# No baseline data
IDs_without <- Data %>%
  group_by(ID) %>%
  filter(!any(Visit_year == 0)) %>%
  distinct(ID) %>%
  pull(ID)

Data <- Data %>% filter(!ID %in% IDs_without)
# Exclude only baseline
Data <- Data %>% 
  group_by(USUBJID) %>% 
  filter(n() > 1) %>% 
  ungroup()

Factor <- paste(RiskFactor, collapse = "_")
PredALL <- data.frame()

for (sim in 1:1) {
  
  DataAnalysis <- Data
  
  Data_Train <- Data
  Data_Test <- Data
  
  
  #-------------------------------------------------------------------
  # Calculate the initial value of the ordinary differential equation
  #-------------------------------------------------------------------
  
  Temp <- Data_Train %>%
    filter(Visit_year == 0)
  
  F_BaseOutcome <- function(Outcome) {
    
    if (Outcome == "MMSE") {
      stats <- summary(Temp[[Outcome]])
      Initial <- stats["Max."]
      # Initial <- stats["Median"]
      if (Initial == 30) {
        Initial <- 29
      }
      BaseOutcome <- Initial
    }
    
    else if (Outcome == "CDRSB") {
      stats <- summary(Temp[[Outcome]])
      Initial <- stats["Min."]
      # Initial <- stats["Median"]
      if (Initial == 0) {
        Initial <- 0.5
      }
      BaseOutcome <- Initial
    }
    
    else {
      stats <- summary(Temp[[Outcome]])
      Initial <- stats["Min."]
      # Initial <- stats["Median"]
      if (Initial == 0) {
        Initial <- 1
      }
      BaseOutcome <- Initial
    }
    
    return(BaseOutcome)
  }
  
  BaseOutcome <- F_BaseOutcome(Outcome)
  
  
  #--------#
  # Step 1 #
  #--------#
  
  # MI
  
  MI_Vars <- c("ID", "Visit_year", "bl_Diagnostic", "DifOutcome")
  Data_MI <- Data_Train[, MI_Vars]
  
  Data_MI$bl_Diagnostic <- as.factor(Data_MI$bl_Diagnostic)
  
  ini <- mice(Data_MI, maxit = 0, printFlag = FALSE)
  pred <- ini$predictorMatrix
  pred[, "ID"] <- 0
  pred["ID", ] <- 0
  
  imp_data <- mice(Data_MI, m = 100, maxit = 5, method = "pmm", printFlag = FALSE)
  tilde_beta_list <- list()
  
  list_bl_Diagnostic_df <- data.frame(bl_Diagnostic = sort(unique(DataAnalysis$bl_Diagnostic)))
  Disease_id <- Data_Train %>% 
    distinct(ID, bl_Diagnostic) %>% 
    arrange(bl_Diagnostic) %>% 
    as.data.frame()
  
  for (i in 1:100) {
    completed_data <- complete(imp_data, i)
    
    model_imp <- lmer(DifOutcome ~  0 + bl_Diagnostic:Visit_year + (0 + Visit_year|ID), 
                      data = completed_data, 
                      control = lmerControl(optim="Nelder_Mead"),
                      REML = FALSE
    )
    
    fixed_effects_imp <- data.frame(estimate = fixef(model_imp))
    fixed_effect_imp <- cbind(list_bl_Diagnostic_df, fixed_effects_imp)
    colnames(fixed_effect_imp) <- c("bl_Diagnostic", "Fixed_Effect")
    
    random_effects_imp <- ranef(model_imp)$ID
    random_effect_imp <- data.frame(ID = rownames(random_effects_imp), Random_Effect = random_effects_imp[, "Visit_year"])
    
    
    fixed_effect1_imp <- merge(Disease_id, fixed_effect_imp, by = "bl_Diagnostic")
    Est_imp <- merge(fixed_effect1_imp, random_effect_imp, by = "ID")
    
    Est_imp$Tilde_Beta_imp <- Est_imp$Fixed_Effect + Est_imp$Random_Effect
    tilde_beta_list[[i]] <- Est_imp[, c("ID", "bl_Diagnostic", "Tilde_Beta_imp")]
  }
  
  Est <- bind_rows(tilde_beta_list) %>% 
    group_by(ID, bl_Diagnostic) %>% 
    summarise(Tilde_Beta = mean(Tilde_Beta_imp, na.rm = TRUE), .group = "drop")
  
  rm(list = c("Disease_id", "fixed_effect", "fixed_effects", "fixed_effect1", 
              "list_bl_Diagnostic_df", "model", "random_effect", "random_effects", "Temp"))
  
  
  
  Mean_out <- Data_Train %>%
    group_by(ID) %>%
    summarise(Mean = mean(!!sym(Outcome), na.rm = TRUE)) %>%
    arrange(ID)
  
  Mean_out <- Mean_out[order(Mean_out$ID), ]
  Data_Train <- Data_Train[order(Data_Train$ID), ]
  Est <- Est[order(Est$ID), ]
  
  Data_Train <- merge(Data_Train, Est, by = "ID")
  Data_Train <- merge(Data_Train, Mean_out, by = "ID")
  
  
  Temp <- subset(Data_Train, Visit_year == 0)
  
  
  F_clusterdata <- function(Outcome) {
    if (Outcome == "MMSE") {
      Temp <- subset(Temp, subset = Tilde_Beta < 0)
    }
    
    else {
      Temp <- subset(Temp, subset = Tilde_Beta > 0)
    }
    
    return(Temp)
  }
  
  Temp <- F_clusterdata(Outcome)
  
  selected_vars <- c("ID", "Mean", "Tilde_Beta", RiskFactor)
  
  Temp1 <- Temp[, selected_vars]
  
  
  
  
  # clustering

  combination_map <- expand.grid(lapply(Temp1[RiskFactor], unique))
  combination_map$GMM_Cluster <- 1:nrow(combination_map)
  
  # N
  N <- Data_Train %>% 
    filter(Visit_year == 0) %>% 
    group_by(across(all_of(RiskFactor))) %>% 
    summarise(n = n()) %>% 
    ungroup() %>% 
    mutate(proportion = n / sum(n))
  

  Temp1 <- merge(Temp1, combination_map, by = RiskFactor, all.x = TRUE)
  
  Cluster <- subset(Temp1, select = c(ID, GMM_Cluster))
  
  Data_Train <- merge(Data_Train, Cluster, by = "ID")
  Data_Test <- merge(Data_Test, Cluster, by = "ID")
  
  success <- tryCatch({
    source(".\\folder\\row_plot.R", local = TRUE)
    TRUE
  }, error = function(e){
    FALSE
  })
  
  rm(list = c("Cluster", "Temp", "Temp1"))
  
  #--------#
  # Step 2 #
  #--------#
  
  F_RMean <- function(Data_Train, Outcome) {
    if (Outcome == "MMSE") {
      Data_Train$RMean <- ((30 - Data_Train$Mean) * Data_Train$Mean) / 30
    } else if (Outcome == "CDR") {
      Data_Train$RMean <- ((Data_Train$Mean - 18) * Data_Train$Mean) / 18
    } else if (Outcome == "ADAS14") {
      Data_Train$RMean <- ((Data_Train$Mean - 90) * Data_Train$Mean) / 90
    } else if (Outcome == "ADAS12") {
      Data_Train$RMean <- ((Data_Train$Mean - 80) * Data_Train$Mean) / 80
    } else {
      Data_Train$RMean <- ((Data_Train$Mean - 70) * Data_Train$Mean) / 70
    }
    return(Data_Train)
  }
  
  Data_Train <- F_RMean(Data_Train, Outcome)
  
  
  
  Temp <- Data_Test %>% filter(Visit_year == 0)
  
  Cate_summary <- Temp %>% 
    summarise(Min = min(GMM_Cluster), Max = max(GMM_Cluster))
  Min_Cate <- Cate_summary$Min
  Max_Cate <- Cate_summary$Max
  
  # Frequency table
  Visit_freq <- Data_Test %>% count(Visit_year)
  NObs_Visit <- nrow(Visit_freq)
  F_Visit_year <- Visit_freq$Visit_year
  
  # Transpose data and concatenate columns
  Visit1 <- data.frame(t(F_Visit_year))
  Visit2 <- data.frame(COL = paste(Visit1[1, ], collapse = ","))
  
  # Assign concatenated values to Visit
  Visit <- Visit2$COL
  
  
  
  Temp <- Data_Train %>% filter(Visit_year == 0)
  # Sort data by CateG
  Temp <- Temp %>% arrange(GMM_Cluster)
  
  
  
  
  ### Origin data
  
  Temp_Sample <- Temp
  
  Gamma_Est_Model <- lm(Tilde_Beta ~ 0 + RMean, data = Temp_Sample)
  
  # Convert the output of lmer to a data frame and retain necessary columns
  Gamma_Ests <- coef(Gamma_Est_Model)["RMean"]
  
  # gamma CI
  gamma_confint <- confint(Gamma_Est_Model, level = 0.95)
  Gamma_Results <- data.frame(
    Trial = TrialName, Outcome = Outcome,
    Gamma = Gamma_Ests,
    Gamma_SE = summary(Gamma_Est_Model)$coefficients["RMean", "Std. Error"],
    Gamma_95CI_L = gamma_confint[1],
    Gamma_95CI_U = gamma_confint[2],
    Gamma_P = summary(Gamma_Est_Model)$coefficients["RMean", "Pr(>|t|)"]
  )
  write.csv(Gamma_Results, paste0(folder_path, "\\Gamma_CI_", Outcome, ".csv"), row.names = FALSE)
  
  
  Gamma_Est <- data.frame(GMM_Cluster = 1, 
                          Estimate = Gamma_Ests)
  
  #--------#
  # Step 3 #
  #--------#
  
  # Function to set MaxOutcome based on Outcome
  F_MaxOutcome <- function(Outcome) {
    if (Outcome == "MMSE") {
      return(30)
    } else {
      return(0)
    }
  }
  
  MaxOutcome <- F_MaxOutcome(Outcome)
  
  # Initialize data frames
  TrajALL_origin <- data.frame()
  Data_DisTime <- data.frame()
  
  for (CateG in seq(Min_Cate, Max_Cate, 1)) {
    
    # Filter Gamma_Est based on CateG
    Gamma_Est_Temp <- Gamma_Est %>% filter(GMM_Cluster == !!CateG)
    #Gamma_Est_Temp <- Gamma_Est %>% filter(GMM_Cluster == 1)
    
    
    # Define the ODE function
    prog_func <- function(t, c, parm) {
      gam <- parm
      r <- if (Outcome == "MMSE") {
        gam*c*(30-c)/30
      } else if (Outcome == "CDR") {
        gam*c*(c-18)/18
      } else if (Outcome == "ADAS14") {
        gam*c*(c-90)/90
      } else if (Outcome == "ADAS12") {
        gam*c*(c-80)/80
      } else{
        gam*c*(c-70)/70
      }
      return(list(r))
    }
    
    
    # Initial condition
    init <- BaseOutcome
    time <- seq(0, MaxTau, by = 1/12)
    parm <- Gamma_Est_Temp$Estimate
    
    ode_res <- ode(
      y = init,
      times = time,
      func = prog_func,
      parms = parm,
      method = 'lsoda',
      rtol = 1e-4, atol=1e-4
    )
    
    Traj <- data.frame(DisTime = ode_res[, "time"], Pred = ode_res[, 2])
    
    if (Outcome == "MMSE") {
      Traj$Pred[Traj$Pred > MaxOutcome] <- MaxOutcome
    } else {
      Traj$Pred[Traj$Pred < MaxOutcome] <- MaxOutcome
    }
    
    Traj <- Traj %>% mutate(CateG = CateG)
    TrajALL_origin <- bind_rows(TrajALL_origin, Traj)
  }  
    AUC_Data_origin <- TrajALL_origin %>%
    mutate(Pred1 = lag(Pred)) %>%
    filter(DisTime != 0) %>%
    mutate(AUC = (Pred1 + Pred) * 1/12 / 2) %>%
    na.omit()
  
  tau_limits_vec <- c(2, 5, 10, 20)
  AUC_Summary_origin <- AUC_Data_origin %>%
    group_by(CateG) %>%
    summarise(AUC = sum(AUC), .groups = "drop")
  AUC_Summary_origin <- map_dfr(tau_limits_vec, function(limit) {
    AUC_Data_origin %>%
      group_by(CateG) %>%
      summarise(tau_limit = limit,
                AUC = sum(AUC[DisTime <= limit], na.rm = T), 
                .groups = "drop")
  })
  
  success <- tryCatch({
    source(".\\folder\\plot_TrialMean.R", local = TRUE)
    TRUE
  }, error = function(e){
    FALSE
  })
  
  
  file_path_Result_TrajALL <- paste0(folder_path, "\\TrajALL_origin_", ".csv")
  write.csv(TrajALL_origin, file=file_path_Result_TrajALL, row.names = F,
            fileEncoding = "UTF-8")
  file_path_Result_summary <- paste0(folder_path, "\\Summary_origin_", ".csv")
  write.csv(AUC_Summary_origin, file=file_path_Result_summary, row.names = F,
            fileEncoding = "UTF-8")
  
  # --- Standardized APE ---
  Time_Means <- Data_Test %>% group_by(Visit_year) %>% 
    summarise(T_Mean = mean(!!sym(Outcome), na.rm = TRUE), .groups = "drop")
  Data_Eval <- Data_Test %>% left_join(Time_Means, by = "Visit_year")
  
  Traj_Func <- approxfun(TrajALL_origin$DisTime, TrajALL_origin$Pred, rule = 2)
  grp_ids <- unique(Data_Eval$USUBJID)
  Person_MSE <- numeric(length(grp_ids))
  Person_Var <- numeric(length(grp_ids))
  
  for (k in seq_along(grp_ids)) {
    tid <- grp_ids[k]
    p_data <- Data_Eval %>% filter(USUBJID == tid)
    obs_bl <- p_data[[BL]][1]
    
    if (!is.na(obs_bl)) {
      tau_bl <- TrajALL_origin$DisTime[which.min(abs(TrajALL_origin$Pred - obs_bl))]
      p_data <- p_data %>% mutate(
        Pred_Val = Traj_Func(tau_bl + Visit_year),
        Sq_Err = (!!sym(Outcome) - Pred_Val)^2,
        Sq_Dev = (!!sym(Outcome) - T_Mean)^2
      )
      Person_MSE[k] <- mean(p_data$Sq_Err, na.rm = TRUE)
      Person_Var[k] <- mean(p_data$Sq_Dev, na.rm = TRUE)
    } else {
      Person_MSE[k] <- NA; Person_Var[k]<- NA
    }
  }
  
  Group_APE <- sqrt(mean(Person_MSE, na.rm = TRUE))
  Group_Std_APE <- Group_APE / sqrt(mean(Person_Var, na.rm = TRUE))
  
  APE_Results <- data.frame(Trial = TrialName, Outcome, APE = Group_APE, Std_APE = Group_Std_APE)
  write.csv(APE_Results, paste0(folder_path, "\\APE_origin_", Outcome, ".csv"), row.names = FALSE)
  
  keep_objects <- c("Result_TrajALL","Data_for_PValue","PValue_OneSided", "combination_map",
                    "MaxTau", "Data_Origin", "RiskFactor_ls", "Trial_Names",
                    "Outcomes", "tau_limits_vec", "Trial", "RiskFactor")
  all_objects <- ls()
  remove_objects <- setdiff(all_objects, keep_objects)
  rm(list = remove_objects)
  
  
  
}

