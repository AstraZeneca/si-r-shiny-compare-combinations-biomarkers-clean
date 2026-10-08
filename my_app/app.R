
# ============================================================
# Biomarker Cutoff Comparison App
# Complete runnable script
# Current Date: 27 Jul 2026
# ============================================================

required_pkgs <- c(
  "shiny",
  "shinyjs",
  "DT",
  "dplyr",
  "cutpointr",
  "boot",
  "ggplot2",
  "pROC"
)

installed <- rownames(installed.packages())
to_install <- setdiff(required_pkgs, installed)

if (length(to_install) > 0) {
  install.packages(to_install)
}

library(shiny)
library(shinyjs)
library(DT)
library(dplyr)
library(cutpointr)
library(boot)
library(ggplot2)
library(pROC)

# ------------------------------------------------------------
# Utility helpers
# ------------------------------------------------------------

round_numeric_df <- function(df, digits = 4) {
  out <- df
  num_cols <- vapply(out, is.numeric, logical(1))
  out[num_cols] <- lapply(out[num_cols], round, digits = digits)
  out
}

pretty_method_name <- function(x) {
  dplyr::case_when(
    x == "emp_youden" ~ "Empirical Youden",
    x == "normal_youden" ~ "Normal Youden",
    x == "emp_concord" ~ "Empirical Concord",
    x == "emp_er" ~ "Empirical ER",
    x == "gam_youden" ~ "GAM Youden",
    x == "gam_concord" ~ "GAM Concord",
    x == "gam_er" ~ "GAM ER",
    x == "boot_youden" ~ "Bootstrap Youden",
    x == "boot_concord" ~ "Bootstrap Concord",
    x == "boot_er" ~ "Bootstrap ER",
    TRUE ~ x
  )
}

safe_div <- function(num, den) {
  ifelse(is.na(den) || den == 0, NA_real_, num / den)
}

make_binary_test <- function(x, cutpoint, direction) {
  out <- rep(NA_real_, length(x))
  if (direction == ">=") {
    out[!is.na(x)] <- as.numeric(x[!is.na(x)] >= cutpoint)
  } else if (direction == "<=") {
    out[!is.na(x)] <- as.numeric(x[!is.na(x)] <= cutpoint)
  } else {
    stop("Direction must be '>=' or '<='.")
  }
  out
}

extract_direction <- function(cp, manual_direction = NULL, use_manual = FALSE) {
  if (isTRUE(use_manual)) return(manual_direction)
  
  if (!is.null(cp$direction) && length(cp$direction) > 0) {
    dir <- cp$direction[[1]]
    if (dir %in% c(">=", "<=")) return(dir)
  }
  
  if (!is.null(cp$direction) && is.character(cp$direction) && length(cp$direction) == 1) {
    if (cp$direction %in% c(">=", "<=")) return(cp$direction)
  }
  
  stop("Could not determine cutpoint direction from cutpointr result.")
}

roc_direction_from_cutoff <- function(cut_direction) {
  if (cut_direction == ">=") {
    "<"
  } else if (cut_direction == "<=") {
    ">"
  } else {
    stop("Cutoff direction must be '>=' or '<='.")
  }
}

build_marker_roc <- function(y, x, cut_direction, smooth = FALSE) {
  keep <- complete.cases(y, x)
  y2 <- y[keep]
  x2 <- x[keep]
  
  if (length(y2) == 0 || length(unique(y2)) < 2) {
    stop("ROC requires non-missing marker values and both outcome classes.")
  }
  
  roc_dir <- roc_direction_from_cutoff(cut_direction)
  
  if (isTRUE(smooth)) {
    pROC::roc(y2, x2, quiet = TRUE, direction = roc_dir, smooth = TRUE)
  } else {
    pROC::roc(y2, x2, quiet = TRUE, direction = roc_dir)
  }
}

safe_auc <- function(y, x, cut_direction) {
  keep <- complete.cases(y, x)
  y2 <- y[keep]
  x2 <- x[keep]
  
  if (length(y2) == 0 || length(unique(y2)) < 2) return(NA_real_)
  
  roc_obj <- pROC::roc(
    y2, x2,
    quiet = TRUE,
    direction = roc_direction_from_cutoff(cut_direction)
  )
  as.numeric(pROC::auc(roc_obj))
}

# ------------------------------------------------------------
# Missing-data handling
# ------------------------------------------------------------

apply_missing_rule_marker <- function(dat, outcome, marker) {
  keep <- !is.na(dat[[outcome]]) & !is.na(dat[[marker]])
  dat[keep, , drop = FALSE]
}

apply_missing_rule_main <- function(dat, outcome, marker1, marker2, missing_mode) {
  out_ok <- !is.na(dat[[outcome]])
  m1_ok <- !is.na(dat[[marker1]])
  m2_ok <- !is.na(dat[[marker2]])
  
  keep <- if (missing_mode == "either_biomarker") {
    out_ok & (m1_ok | m2_ok)
  } else if (missing_mode == "both_biomarkers") {
    out_ok & m1_ok & m2_ok
  } else {
    stop("Unknown missing_mode.")
  }
  
  dat[keep, , drop = FALSE]
}

combine_tests_with_missing <- function(t1, t2raw, compare_mode) {
  if (compare_mode == "m2") {
    return(t2raw)
  }
  
  if (compare_mode == "or") {
    out <- ifelse(
      (!is.na(t1) & t1 == 1) | (!is.na(t2raw) & t2raw == 1),
      1,
      0
    )
    out[is.na(t1) & is.na(t2raw)] <- NA_real_
    return(as.numeric(out))
  }
  
  if (compare_mode == "and") {
    out <- ifelse(
      !is.na(t1) & !is.na(t2raw) & t1 == 1 & t2raw == 1,
      1,
      0
    )
    out[is.na(t1) & is.na(t2raw)] <- NA_real_
    return(as.numeric(out))
  }
  
  stop("Unknown compare_mode.")
}

# ------------------------------------------------------------
# Tables and metrics
# ------------------------------------------------------------

confusion_table_wide <- function(y, test, test_name) {
  keep <- complete.cases(y, test)
  y2 <- y[keep]
  test2 <- test[keep]
  
  tp <- sum(test2 == 1 & y2 == 1, na.rm = TRUE)
  fp <- sum(test2 == 1 & y2 == 0, na.rm = TRUE)
  fn <- sum(test2 == 0 & y2 == 1, na.rm = TRUE)
  tn <- sum(test2 == 0 & y2 == 0, na.rm = TRUE)
  
  data.frame(
    Test = test_name,
    `Outcome Positive / Test Positive` = tp,
    `Outcome Negative / Test Positive` = fp,
    `Outcome Positive / Test Negative` = fn,
    `Outcome Negative / Test Negative` = tn,
    `Rows Used` = length(y2),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

single_metrics <- function(y, test) {
  keep <- complete.cases(y, test)
  y2 <- y[keep]
  test2 <- test[keep]
  
  tp <- sum(test2 == 1 & y2 == 1, na.rm = TRUE)
  fn <- sum(test2 == 0 & y2 == 1, na.rm = TRUE)
  fp <- sum(test2 == 1 & y2 == 0, na.rm = TRUE)
  tn <- sum(test2 == 0 & y2 == 0, na.rm = TRUE)
  
  sens <- ifelse((tp + fn) > 0, tp / (tp + fn), NA_real_)
  spec <- ifelse((tn + fp) > 0, tn / (tn + fp), NA_real_)
  youden <- sens + spec - 1
  er <- sqrt((1 - sens)^2 + (1 - spec)^2)
  concord <- sens * spec
  
  data.frame(
    RowsUsed = length(y2),
    TP = tp,
    FP = fp,
    FN = fn,
    TN = tn,
    Sens = sens,
    Spec = spec,
    Youden = youden,
    ER = er,
    Concord = concord,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

freq_table_for_paired <- function(y, t1, t2) {
  keep <- complete.cases(y, t1, t2)
  y2 <- y[keep]
  t1_2 <- t1[keep]
  t2_2 <- t2[keep]
  
  a_dis <- sum(t1_2 == 1 & t2_2 == 1 & y2 == 1, na.rm = TRUE)
  b_dis <- sum(t1_2 == 0 & t2_2 == 1 & y2 == 1, na.rm = TRUE)
  c_dis <- sum(t1_2 == 1 & t2_2 == 0 & y2 == 1, na.rm = TRUE)
  d_dis <- sum(t1_2 == 0 & t2_2 == 0 & y2 == 1, na.rm = TRUE)
  
  a_con <- sum(t1_2 == 1 & t2_2 == 1 & y2 == 0, na.rm = TRUE)
  b_con <- sum(t1_2 == 0 & t2_2 == 1 & y2 == 0, na.rm = TRUE)
  c_con <- sum(t1_2 == 1 & t2_2 == 0 & y2 == 0, na.rm = TRUE)
  d_con <- sum(t1_2 == 0 & t2_2 == 0 & y2 == 0, na.rm = TRUE)
  
  data.frame(
    TS = c("+", "+", "+", "+", "-", "-", "-", "-"),
    T1 = c("+", "+", "-", "-", "+", "+", "-", "-"),
    T2 = c("+", "-", "+", "-", "+", "-", "+", "-"),
    FRQ = c(a_dis, c_dis, b_dis, d_dis, a_con, c_con, b_con, d_con),
    stringsAsFactors = FALSE
  )
}

paireJ <- function(dt) {
  frq <- dt$FRQ
  if (length(frq) != 8) stop("Paired frequency table must have 8 rows.")
  
  a1 <- frq[1]; b1 <- frq[2]; c1 <- frq[3]; d1 <- frq[4]
  a2 <- frq[5]; b2 <- frq[6]; c2 <- frq[7]; d2 <- frq[8]
  
  tp1 <- a1 + b1
  fn1 <- c1 + d1
  fp1 <- a2 + b2
  tn1 <- c2 + d2
  
  tp2 <- a1 + c1
  fn2 <- b1 + d1
  fp2 <- a2 + c2
  tn2 <- b2 + d2
  
  sens1 <- safe_div(tp1, tp1 + fn1)
  spec1 <- safe_div(tn1, tn1 + fp1)
  youden1 <- sens1 + spec1 - 1
  
  var_sens1 <- ifelse((tp1 + fn1) > 0, (tp1 * fn1) / ((tp1 + fn1)^3), NA_real_)
  var_spec1 <- ifelse((fp1 + tn1) > 0, (fp1 * tn1) / ((fp1 + tn1)^3), NA_real_)
  
  sens2 <- safe_div(tp2, tp2 + fn2)
  spec2 <- safe_div(tn2, tn2 + fp2)
  youden2 <- sens2 + spec2 - 1
  
  var_sens2 <- ifelse((tp2 + fn2) > 0, (tp2 * fn2) / ((tp2 + fn2)^3), NA_real_)
  var_spec2 <- ifelse((fp2 + tn2) > 0, (fp2 * tn2) / ((fp2 + tn2)^3), NA_real_)
  
  n_sens <- a1 + b1 + c1 + d1
  p_a_sens <- safe_div(a1 + d1, n_sens)
  p_e_sens <- ifelse(
    n_sens > 0,
    ((a1 + b1) * (a1 + c1) + (c1 + d1) * (b1 + d1)) / (n_sens^2),
    NA_real_
  )
  k_sens <- ifelse(!is.na(p_e_sens) && (1 - p_e_sens) != 0, (p_a_sens - p_e_sens) / (1 - p_e_sens), NA_real_)
  
  n_spec <- a2 + b2 + c2 + d2
  p_a_spec <- safe_div(a2 + d2, n_spec)
  p_e_spec <- ifelse(
    n_spec > 0,
    ((a2 + b2) * (a2 + c2) + (c2 + d2) * (b2 + d2)) / (n_spec^2),
    NA_real_
  )
  k_spec <- ifelse(!is.na(p_e_spec) && (1 - p_e_spec) != 0, (p_a_spec - p_e_spec) / (1 - p_e_spec), NA_real_)
  
  cov_sens <- ifelse(!is.na(k_sens) && !is.na(var_sens1) && !is.na(var_sens2), k_sens * sqrt(var_sens1 * var_sens2), NA_real_)
  cov_spec <- ifelse(!is.na(k_spec) && !is.na(var_spec1) && !is.na(var_spec2), k_spec * sqrt(var_spec1 * var_spec2), NA_real_)
  
  var_youden_d <- var_sens1 + var_sens2 + var_spec1 + var_spec2 - 2 * (cov_sens + cov_spec)
  common_se <- ifelse(!is.na(var_youden_d) && var_youden_d >= 0, sqrt(var_youden_d), NA_real_)
  
  youden_d <- youden1 - youden2
  #z <- safe_div(youden_d, common_se)
  #p_value <- ifelse(!is.na(z), 2 * (1 - pnorm(abs(z))), NA_real_)
  
  #lower_ci <- ifelse(!is.na(common_se), youden_d - qnorm(0.975) * common_se, NA_real_)
  #upper_ci <- ifelse(!is.na(common_se), youden_d + qnorm(0.975) * common_se, NA_real_)
  
  er1 <- sqrt((1 - sens1)^2 + (1 - spec1)^2)
  er2 <- sqrt((1 - sens2)^2 + (1 - spec2)^2)
  er_d <- er1 - er2
  
  concord1 <- sens1 * spec1
  concord2 <- sens2 * spec2
  concord_d <- concord1 - concord2
  
  data.frame(
    Parameter = c(
      "Sensitivity 1 (Reference Marker)",
      "Specificity 1 (Reference Marker)",
      "Sensitivity 2 (Comparison Marker)",
      "Specificity 2 (Comparison Marker)",
      "Youden 1 (Reference Marker)",
      "Youden 2 (Comparison Marker)",
      "Youden D (Reference Marker - Comparison Marker)",
      "ER 1 (Reference Marker)",
      "ER 2 (Comparison Marker)",
      "ER D (Reference Marker - Comparison Marker)",
      "Concord 1 (Reference Marker)",
      "Concord 2 (Comparison Marker)",
      "Concord D (Reference Marker - Comparison Marker)"
    ),
    Value = c(
      sens1, spec1, 
      sens2, spec2,youden1, youden2,
      youden_d, 
      er1, er2, er_d,
      concord1, concord2, concord_d
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

# ------------------------------------------------------------
# Cutpoint functions
# ------------------------------------------------------------

get_cutpoint_simple <- function(dat, marker, outcome, method_name,
                                manual_cut = NULL, boot_runs = 100,
                                use_manual = FALSE,
                                manual_direction = NULL) {
  dat2 <- data.frame(
    x = dat[[marker]],
    y = dat[[outcome]]
  )
  dat2 <- dat2[complete.cases(dat2), , drop = FALSE]
  
  if (nrow(dat2) == 0) stop(paste("No complete cases for", marker))
  if (!all(na.omit(dat2$y) %in% c(0, 1))) stop("Outcome variable must be coded 0/1.")
  if (length(unique(dat2$y)) < 2) stop(paste("Both outcome classes must be present for", marker))
  
  if (isTRUE(use_manual)) {
    res <- cutpointr(
      dat2,
      x = x,
      class = y,
      pos_class = 1,
      direction = manual_direction,
      method = oc_manual,
      cutpoint = manual_cut,
      silent = TRUE,
      na.rm = TRUE
    )
  } else {
    res <- switch(
      method_name,
      "emp_youden" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = maximize_metric, metric = youden,
        silent = TRUE, na.rm = TRUE
      ),
      "normal_youden" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = oc_youden_normal,
        silent = TRUE, na.rm = TRUE
      ),
      "emp_concord" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = maximize_metric, metric = prod_sens_spec,
        silent = TRUE, na.rm = TRUE
      ),
      "emp_er" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = minimize_metric, metric = roc01,
        silent = TRUE, na.rm = TRUE
      ),
      "gam_youden" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = maximize_gam_metric, metric = sum_sens_spec,
        silent = TRUE, na.rm = TRUE
      ),
      "gam_concord" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = maximize_gam_metric, metric = prod_sens_spec,
        silent = TRUE, na.rm = TRUE
      ),
      "gam_er" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = minimize_gam_metric, metric = roc01,
        silent = TRUE, na.rm = TRUE
      ),
      "boot_youden" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = maximize_boot_metric, metric = sum_sens_spec,
        boot_runs = boot_runs, silent = TRUE, na.rm = TRUE
      ),
      "boot_concord" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = maximize_boot_metric, metric = prod_sens_spec,
        boot_runs = boot_runs, silent = TRUE, na.rm = TRUE
      ),
      "boot_er" = cutpointr(
        dat2, x = x, class = y, pos_class = 1,
        method = minimize_boot_metric, metric = roc01,
        boot_runs = boot_runs, silent = TRUE, na.rm = TRUE
      ),
      stop("Unknown method")
    )
  }
  
  if (is.null(res) || length(res$optimal_cutpoint) == 0) {
    stop(paste("Cutpoint estimation failed for", marker))
  }
  
  res
}

cut_tbl_row <- function(cp, marker, method_name, use_manual, direction_used, rows_used = NA) {
  data.frame(
    Marker = marker,
    Method = ifelse(use_manual, "Manual", method_name),
    Direction = direction_used,
    `Rows Used for Cutpoint` = rows_used,
    Cutpoint = cp$optimal_cutpoint[[1]],
    Sens = cp$sensitivity[[1]],
    Spec = cp$specificity[[1]],
    Youden = cp$sensitivity[[1]] + cp$specificity[[1]] - 1,
    ER = sqrt((1 - cp$sensitivity[[1]])^2 + (1 - cp$specificity[[1]])^2),
    Concord = cp$sensitivity[[1]] * cp$specificity[[1]],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

make_auc_table <- function(dat, outcome, marker1_name, marker2_name, dir1_cut, dir2_cut) {
  data.frame(
    Marker = c(marker1_name, marker2_name),
    Direction = c(dir1_cut, dir2_cut),
    AUC = c(
      safe_auc(dat[[outcome]], dat[[marker1_name]], dir1_cut),
      safe_auc(dat[[outcome]], dat[[marker2_name]], dir2_cut)
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

# ------------------------------------------------------------
# Bootstrap comparison
# ------------------------------------------------------------

boot_compare <- function(dat, outcome, marker1, marker2, cut1, cut2,
                         dir1, dir2, compare_mode, R, missing_mode) {
  dsub <- apply_missing_rule_main(dat, outcome, marker1, marker2, missing_mode)
  
  if (nrow(dsub) == 0) stop("No rows available for bootstrap comparison after missing-data filtering.")
  if (nrow(dsub) < 5) stop("Too few rows for bootstrap comparison.")
  
  stat_fun <- function(d, ind) {
    d1 <- d[ind, , drop = FALSE]
    
    t1 <- make_binary_test(d1[[marker1]], cut1, dir1)
    t2raw <- make_binary_test(d1[[marker2]], cut2, dir2)
    t2 <- combine_tests_with_missing(t1, t2raw, compare_mode)
    
    ft <- freq_table_for_paired(d1[[outcome]], t1, t2)
    jj <- paireJ(ft)
    
    c(
      jj$Value[jj$Parameter == "Youden D (Reference Marker - Comparison Marker)"],
      jj$Value[jj$Parameter == "ER D (Reference Marker - Comparison Marker)"],
      jj$Value[jj$Parameter == "Concord D (Reference Marker - Comparison Marker)"]
    )
  }
  
  bt <- boot(data = dsub, statistic = stat_fun, R = R)
  sdb <- apply(bt$t, 2, sd, na.rm = TRUE)
  
  zvals <- ifelse(is.na(sdb) | sdb == 0, NA_real_, bt$t0 / sdb)
  pvals <- ifelse(is.na(zvals), NA_real_, 2 * (1 - pnorm(abs(zvals))))
  lowci <- ifelse(is.na(sdb), NA_real_, bt$t0 - 1.96 * sdb)
  upci  <- ifelse(is.na(sdb), NA_real_, bt$t0 + 1.96 * sdb)
  
  out <- data.frame(
    Metric = c(
      "Youden D (Reference Marker - Comparison Marker)",
      "ER D (Reference Marker - Comparison Marker)",
      "Concord D (Reference Marker - Comparison Marker)"
    ),
    Estimate = bt$t0,
    `Bootstrap SE` = sdb,
    Z = zvals,
    `P Value` = pvals,
    `Lower CI` = lowci,
    `Upper CI` = upci,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  out$Decision <- mapply(function(metric, est, low, high) {
    if (is.na(low) || is.na(high) || (low <= 0 && high >= 0)) {
      return("No clear selection")
    }
    
    if (grepl("^Youden D", metric)) {
      if (est > 0) return("Select Reference Marker")
      if (est < 0) return("Select Comparison Marker")
    }
    
    if (grepl("^Concord D", metric)) {
      if (est > 0) return("Select Reference Marker")
      if (est < 0) return("Select Comparison Marker")
    }
    
    if (grepl("^ER D", metric)) {
      if (est < 0) return("Select Reference Marker")
      if (est > 0) return("Select Comparison Marker")
    }
    
    "No clear selection"
  }, out$Metric, out$Estimate, out$`Lower CI`, out$`Upper CI`)
  
  out
}

# ------------------------------------------------------------
# Ordering and validation
# ------------------------------------------------------------

process_data <- function(dat, use_ordering, id_var, order_var) {
  if (isTRUE(use_ordering)) {
    dat <- dat %>%
      group_by(.data[[id_var]]) %>%
      slice_max(order_by = .data[[order_var]], n = 1, with_ties = FALSE) %>%
      ungroup()
  }
  dat
}

train_test_validation <- function(dat, outcome_var, marker1, marker2,
                                  method1, method2, manual1, manual2,
                                  direction1, direction2,
                                  use_manual1, use_manual2,
                                  use_ordering, id_var, order_var,
                                  train_prop, seed, boot_runs_cp,
                                  missing_mode, compare_mode) {
  dat <- process_data(dat, use_ordering, id_var, order_var)
  
  dsub_main <- apply_missing_rule_main(dat, outcome_var, marker1, marker2, missing_mode)
  
  if (nrow(dsub_main) < 10) stop("Not enough rows for train/test validation after missing-data filtering.")
  if (nrow(dsub_main) < 2) stop("Too few rows for train/test validation.")
  
  set.seed(seed)
  n <- nrow(dsub_main)
  train_idx <- sample(seq_len(n), size = floor(train_prop * n))
  
  if (length(train_idx) == 0 || length(train_idx) == n) {
    stop("Training proportion produced an empty train or test set.")
  }
  
  train_main <- dsub_main[train_idx, , drop = FALSE]
  test_main  <- dsub_main[-train_idx, , drop = FALSE]
  
  train_m1 <- apply_missing_rule_marker(train_main, outcome_var, marker1)
  train_m2 <- apply_missing_rule_marker(train_main, outcome_var, marker2)
  
  if (nrow(train_m1) == 0) stop("No training rows available for Marker 1 cutpoint estimation.")
  if (nrow(train_m2) == 0) stop("No training rows available for Marker 2 cutpoint estimation.")
  
  cp1 <- get_cutpoint_simple(
    train_m1, marker1, outcome_var, method1, manual1, boot_runs_cp, use_manual1, direction1
  )
  cp2 <- get_cutpoint_simple(
    train_m2, marker2, outcome_var, method2, manual2, boot_runs_cp, use_manual2, direction2
  )
  
  cut1 <- cp1$optimal_cutpoint[[1]]
  cut2 <- cp2$optimal_cutpoint[[1]]
  
  dir1_used <- extract_direction(cp1, direction1, use_manual1)
  dir2_used <- extract_direction(cp2, direction2, use_manual2)
  
  train_t1 <- make_binary_test(train_main[[marker1]], cut1, dir1_used)
  test_t1  <- make_binary_test(test_main[[marker1]], cut1, dir1_used)
  
  train_t2raw <- make_binary_test(train_main[[marker2]], cut2, dir2_used)
  test_t2raw  <- make_binary_test(test_main[[marker2]], cut2, dir2_used)
  
  train_t2 <- combine_tests_with_missing(train_t1, train_t2raw, compare_mode)
  test_t2  <- combine_tests_with_missing(test_t1, test_t2raw, compare_mode)
  
  label2 <- switch(
    compare_mode,
    "m2" = marker2,
    "or" = paste(marker1, "OR", marker2),
    "and" = paste(marker1, "AND", marker2)
  )
  
  train_perf <- rbind(
    cbind(Dataset = "Train", Test = marker1, single_metrics(train_main[[outcome_var]], train_t1), stringsAsFactors = FALSE),
    cbind(Dataset = "Train", Test = label2, single_metrics(train_main[[outcome_var]], train_t2), stringsAsFactors = FALSE)
  )
  
  test_perf <- rbind(
    cbind(Dataset = "Test", Test = marker1, single_metrics(test_main[[outcome_var]], test_t1), stringsAsFactors = FALSE),
    cbind(Dataset = "Test", Test = label2, single_metrics(test_main[[outcome_var]], test_t2), stringsAsFactors = FALSE)
  )
  
  cut_tbl <- rbind(
    data.frame(
      Marker = marker1,
      Method = ifelse(use_manual1, "Manual", pretty_method_name(method1)),
      Direction = dir1_used,
      `Train Rows Used for Cutpoint` = nrow(train_m1),
      `Train Cutpoint` = cut1,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    data.frame(
      Marker = marker2,
      Method = ifelse(use_manual2, "Manual", pretty_method_name(method2)),
      Direction = dir2_used,
      `Train Rows Used for Cutpoint` = nrow(train_m2),
      `Train Cutpoint` = cut2,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  )
  
  list(
    cut_tbl = cut_tbl,
    perf_tbl = rbind(train_perf, test_perf)
  )
}

# ------------------------------------------------------------
# UI
# ------------------------------------------------------------

ui <- fluidPage(
  useShinyjs(),
  titlePanel("Biomarker Cutoff Comparison App"),
  
  sidebarLayout(
    sidebarPanel(
      radioButtons(
        "data_source",
        "Data source",
        choices = c(
          "Example dataset: exampjul2026.csv" = "example1",
          "Example dataset: psa2b.csv" = "example2",
          "Upload a CSV file" = "upload"
        ),
        selected = "example1"
      ),
      
      conditionalPanel(
        condition = "input.data_source == 'upload'",
        fileInput(
          "file",
          "Upload CSV",
          accept = c(".csv", "text/csv")
        )
      ),
      
      conditionalPanel(
        condition = "input.data_source != 'upload'",
        downloadButton(
          "download_selected_example",
          "Download selected example dataset"
        )
      ),
      
      tags$hr(),
      
      tags$h4("Reference guide"),
      
      tags$a(
        href = "Biomarker_Cutoff_Comparison_App_Guide_Final.pdf",
        target = "_blank",
        class = "btn btn-default",
        "Open application guide"
      ),
      
      tags$br(),
      tags$br(),
      
      downloadButton(
        "download_reference_pdf",
        "Download application guide"
      ),
      
      selectInput(
        "missing_mode",
        "Biomarker missing-data handling",
        choices = c(
          "Outcome required; exclude only if both biomarkers are missing" = "either_biomarker",
          "Outcome and both biomarkers must all be available" = "both_biomarkers"
        ),
        selected = "either_biomarker"
      ),
      
      checkboxInput("use_ordering", "Keep one row per ID using maximum order variable", value = FALSE),
      
      conditionalPanel(
        condition = "input.use_ordering == true",
        uiOutput("id_ui"),
        uiOutput("order_ui")
      ),
      
      uiOutput("outcome_ui"),
      uiOutput("marker1_ui"),
      uiOutput("marker2_ui"),
      
      checkboxInput("use_manual1", "Use manual cutoff for Marker 1", value = FALSE),
      conditionalPanel(
        condition = "input.use_manual1 == true",
        numericInput("manual1", "Manual cutoff for Marker 1", value = 0.5, step = 0.1),
        selectInput("direction1", "Marker 1 positive direction", choices = c(">=", "<="), selected = ">=")
      ),
      conditionalPanel(
        condition = "input.use_manual1 == false",
        selectInput(
          "method1", "Automatic cutoff method for Marker 1",
          choices = c(
            "Empirical Youden" = "emp_youden",
            "Normal Youden" = "normal_youden",
            "Empirical Concord" = "emp_concord",
            "Empirical ER" = "emp_er",
            "GAM Youden" = "gam_youden",
            "GAM Concord" = "gam_concord",
            "GAM ER" = "gam_er",
            "Bootstrap Youden" = "boot_youden",
            "Bootstrap Concord" = "boot_concord",
            "Bootstrap ER" = "boot_er"
          ),
          selected = "emp_youden"
        )
      ),
      
      checkboxInput("use_manual2", "Use manual cutoff for Marker 2", value = FALSE),
      conditionalPanel(
        condition = "input.use_manual2 == true",
        numericInput("manual2", "Manual cutoff for Marker 2", value = 3.3, step = 0.1),
        selectInput("direction2", "Marker 2 positive direction", choices = c(">=", "<="), selected = ">=")
      ),
      conditionalPanel(
        condition = "input.use_manual2 == false",
        selectInput(
          "method2", "Automatic cutoff method for Marker 2",
          choices = c(
            "Empirical Youden" = "emp_youden",
            "Normal Youden" = "normal_youden",
            "Empirical Concord" = "emp_concord",
            "Empirical ER" = "emp_er",
            "GAM Youden" = "gam_youden",
            "GAM Concord" = "gam_concord",
            "GAM ER" = "gam_er",
            "Bootstrap Youden" = "boot_youden",
            "Bootstrap Concord" = "boot_concord",
            "Bootstrap ER" = "boot_er"
          ),
          selected = "emp_youden"
        )
      ),
      
      selectInput(
        "roc_type", "ROC Type",
        choices = c("Empirical" = "empirical", "Smoothed" = "smoothed"),
        selected = "smoothed"
      ),
      
      radioButtons(
        "compare_mode", "Compare",
        choices = c(
          "Marker 1 vs Marker 2" = "m2",
          "Marker 1 vs Marker 1 OR Marker 2" = "or",
          "Marker 1 vs Marker 1 AND Marker 2" = "and"
        ),
        selected = "m2"
      ),
      
      numericInput("boot_runs", "Bootstrap Runs", value = 100, min = 20, step = 20),
      
      tags$hr(),
      
      numericInput("train_prop", "Training Proportion", value = 0.7, min = 0.5, max = 0.95, step = 0.05),
      numericInput("seed", "Train/Test Random Seed", value = 1950, step = 1),
      
      actionButton("run", "Run Comparison")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel(
          "Results",
          h4("Status"),
          verbatimTextOutput("status"),
          p("Notes: p = Sensitivity. q = Specificity. Youden = p(c) + q(c) - 1. Concord = p(c) × q(c). ER(c) = √((1 - p(c))^2 + (1 - q(c))^2)."),
          p("Biomarker positive group is determined using the cutpoint direction returned by cutpointr for automatic methods, or the user-selected direction for manual methods."),
          p("Missing-data option applies to the paired biomarker analysis. Under the lenient option, outcome must be available and a row is retained if at least one biomarker is present."),
          p("For the OR combination under the lenient option, a row is positive if either available biomarker is positive; otherwise negative. For the AND combination, a row is positive only if both biomarkers are observed and both are positive; otherwise negative."),
          p("Paired difference notation: 1 = Reference Marker (Marker 1). 2 = Comparison Marker (Marker 2 or OR/AND combination)."),
          p("Bootstrap CI decision rule: If 0 is not contained in the CI, select the better marker. Larger values are better for Youden and Concord; smaller values are better for ER."),
          h3("Summary"),
          downloadButton("download_summary", "Download Summary"),
          tableOutput("summary_tbl"),
          h3("Cutoffs"),
          downloadButton("download_cut", "Download Cutoffs"),
          DTOutput("cut_tbl"),
          h3("Performance"),
          downloadButton("download_perf", "Download Performance"),
          DTOutput("perf_tbl"),
          h3("2 × 2 Tables"),
          downloadButton("download_confusion", "Download 2x2 Tables"),
          DTOutput("confusion_tbl"),
          h3("Paired Difference"),
          downloadButton("download_paired", "Download Paired Difference"),
          DTOutput("paired_tbl"),
          h3("Bootstrap CI"),
          downloadButton("download_boot", "Download Bootstrap CI"),
          DTOutput("boot_tbl")
        ),
        tabPanel(
          "ROC Plots",
          p("ROC curves are drawn for the raw marker values using all rows with non-missing outcome and marker value for that marker."),
          h4("ROC Curves for Raw Marker Values"),
          downloadButton("download_roc_plot", "Download ROC Plot"),
          plotOutput("roc_plot", height = 500),
          h4("AUC Table"),
          downloadButton("download_auc", "Download AUC Table"),
          DTOutput("auc_tbl")
        ),
        tabPanel(
          "Train/Test Validation",
          h4("Train/Test validation using cutpoints estimated on training set"),
          downloadButton("download_validation_cut", "Download Validation Cutpoints"),
          DTOutput("validation_cut_tbl"),
          h3("Validation Performance"),
          downloadButton("download_validation_perf", "Download Validation Performance"),
          DTOutput("validation_perf_tbl")
        )
      )
    )
  )
)

# ------------------------------------------------------------
# Server
# ------------------------------------------------------------

server <- function(input, output, session) {
  status_text <- reactiveVal("Upload a CSV.")
  
  dat_raw <- reactive({
    source <- input$data_source
    
    if (identical(source, "upload")) {
      req(input$file)
      
      read.csv(
        input$file$datapath,
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      
    } else if (identical(source, "example1")) {
      validate(
        need(
          file.exists("data/exampjul2026.csv"),
          "The example file data/exampjul2026.csv was not included in the deployment."
        )
      )
      
      read.csv(
        "data/exampjul2026.csv",
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      
    } else if (identical(source, "example2")) {
      validate(
        need(
          file.exists("data/psa2b.csv"),
          "The example file data/psa2b.csv was not included in the deployment."
        )
      )
      
      read.csv(
        "data/psa2b.csv",
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      
    } else {
      stop("Please select a data source.")
    }
  })
  
  observeEvent(dat_raw(), {
    dat <- dat_raw()
    nm <- names(dat)
    num_nm <- nm[sapply(dat, is.numeric)]
    
    output$id_ui <- renderUI({
      selectInput("id_var", "ID Variable", choices = nm, selected = if ("id" %in% nm) "id" else nm[1])
    })
    
    output$order_ui <- renderUI({
      selectInput("order_var", "Order Variable", choices = num_nm, selected = if ("age" %in% num_nm) "age" else num_nm[1])
    })
    
    output$outcome_ui <- renderUI({
      selectInput("outcome_var", "Outcome Variable", choices = nm, selected = if ("d" %in% nm) "d" else nm[1])
    })
    
    output$marker1_ui <- renderUI({
      choices <- setdiff(num_nm, c(input$outcome_var))
      if (length(choices) == 0) choices <- num_nm
      selectInput("marker1", "Marker 1", choices = choices, selected = if ("fpsa" %in% choices) "fpsa" else choices[1])
    })
    
    output$marker2_ui <- renderUI({
      choices <- setdiff(num_nm, c(input$outcome_var))
      if (length(choices) == 0) choices <- num_nm
      selectInput("marker2", "Marker 2", choices = choices, selected = if ("tpsa" %in% choices) "tpsa" else choices[min(2, length(choices))])
    })
    
    status_text("File uploaded. Choose variables and click Run Comparison.")
  })
  
  result <- eventReactive(input$run, {
    status_text("Running analysis...")
    
    tryCatch({
      req(dat_raw())
      req(input$outcome_var, input$marker1, input$marker2)
      
      dat <- dat_raw()
      dat <- process_data(dat, input$use_ordering, input$id_var, input$order_var)
      
      if (!all(na.omit(dat[[input$outcome_var]]) %in% c(0, 1))) {
        stop("Outcome variable must be coded 0/1.")
      }
      
      if (input$marker1 == input$marker2) {
        stop("Marker 1 and Marker 2 must be different variables.")
      }
      
      # Marker-specific data for cutpoints
      dat_m1 <- apply_missing_rule_marker(dat, input$outcome_var, input$marker1)
      dat_m2 <- apply_missing_rule_marker(dat, input$outcome_var, input$marker2)
      
      if (nrow(dat_m1) == 0) stop("No rows available for Marker 1 cutpoint estimation.")
      if (nrow(dat_m2) == 0) stop("No rows available for Marker 2 cutpoint estimation.")
      
      cp1 <- get_cutpoint_simple(
        dat = dat_m1,
        marker = input$marker1,
        outcome = input$outcome_var,
        method_name = input$method1,
        manual_cut = if (!is.null(input$manual1)) input$manual1 else 0.5,
        boot_runs = input$boot_runs,
        use_manual = input$use_manual1,
        manual_direction = if (!is.null(input$direction1)) input$direction1 else ">="
      )
      
      cp2 <- get_cutpoint_simple(
        dat = dat_m2,
        marker = input$marker2,
        outcome = input$outcome_var,
        method_name = input$method2,
        manual_cut = if (!is.null(input$manual2)) input$manual2 else 3.3,
        boot_runs = input$boot_runs,
        use_manual = input$use_manual2,
        manual_direction = if (!is.null(input$direction2)) input$direction2 else ">="
      )
      
      cut1 <- cp1$optimal_cutpoint[[1]]
      cut2 <- cp2$optimal_cutpoint[[1]]
      
      dir1 <- extract_direction(cp1, input$direction1, input$use_manual1)
      dir2 <- extract_direction(cp2, input$direction2, input$use_manual2)
      
      # Main analysis dataset for paired comparison
      dsub_main <- apply_missing_rule_main(
        dat,
        input$outcome_var,
        input$marker1,
        input$marker2,
        input$missing_mode
      )
      
      if (nrow(dsub_main) == 0) stop("No rows available after missing-data filtering.")
      
      y_main <- dsub_main[[input$outcome_var]]
      t1_main <- make_binary_test(dsub_main[[input$marker1]], cut1, dir1)
      t2raw_main <- make_binary_test(dsub_main[[input$marker2]], cut2, dir2)
      t2_main <- combine_tests_with_missing(t1_main, t2raw_main, input$compare_mode)
      
      label2 <- switch(
        input$compare_mode,
        "m2" = input$marker2,
        "or" = paste(input$marker1, "OR", input$marker2),
        "and" = paste(input$marker1, "AND", input$marker2)
      )
      
      summary_tbl <- data.frame(
        `Rows After Ordering` = nrow(dat),
        `Rows Used for Marker 1 Cutpoint` = nrow(dat_m1),
        `Rows Used for Marker 2 Cutpoint` = nrow(dat_m2),
        `Rows Used for Main Comparison` = nrow(dsub_main),
        Controls = sum(y_main == 0, na.rm = TRUE),
        Cases = sum(y_main == 1, na.rm = TRUE),
        `Used Ordering` = input$use_ordering,
        `Missing Data Mode` = ifelse(
          input$missing_mode == "either_biomarker",
          "Outcome required; exclude only if both biomarkers are missing",
          "Outcome and both biomarkers must all be available"
        ),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      
      cut_tbl <- rbind(
        cut_tbl_row(cp1, input$marker1, pretty_method_name(input$method1), input$use_manual1, dir1, nrow(dat_m1)),
        cut_tbl_row(cp2, input$marker2, pretty_method_name(input$method2), input$use_manual2, dir2, nrow(dat_m2))
      )
      
      perf_tbl <- rbind(
        cbind(Test = input$marker1, single_metrics(y_main, t1_main), stringsAsFactors = FALSE),
        cbind(Test = label2, single_metrics(y_main, t2_main), stringsAsFactors = FALSE)
      )
      
      confusion_tbl <- rbind(
        confusion_table_wide(y_main, t1_main, input$marker1),
        confusion_table_wide(y_main, t2_main, label2)
      )
      
     
paired_tbl <- tryCatch({
  ft <- freq_table_for_paired(y_main, t1_main, t2_main)
  paireJ(ft)
}, error = function(e) {data.frame(
  Parameter = "Paired comparison unavailable",
  Value = NA_real_,
  Message = e$message,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
})

boot_tbl <- tryCatch({
  boot_compare(
    dat = dat,
    outcome = input$outcome_var,
    marker1 = input$marker1,
    marker2 = input$marker2,
    cut1 = cut1,
    cut2 = cut2,
    dir1 = dir1,
    dir2 = dir2,
    compare_mode = input$compare_mode,
    R = input$boot_runs,
    missing_mode = input$missing_mode
  )
}, error = function(e) {
  data.frame(
    Metric = c(
      "Youden D (Reference Marker - Comparison Marker)",
      "ER D (Reference Marker - Comparison Marker)",
      "Concord D (Reference Marker - Comparison Marker)"
    ),
    Estimate = NA_real_,
    `Bootstrap SE` = NA_real_,
    Z = NA_real_,
    `P Value` = NA_real_,
    `Lower CI` = NA_real_,
    `Upper CI` = NA_real_,
    Decision = paste("Bootstrap unavailable:", e$message),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
})

validation <- tryCatch({
  train_test_validation(
    dat = dat_raw(),
    outcome_var = input$outcome_var,
    marker1 = input$marker1,
    marker2 = input$marker2,
    method1 = input$method1,
    method2 = input$method2,
    manual1 = if (!is.null(input$manual1)) input$manual1 else 0.5,
    manual2 = if (!is.null(input$manual2)) input$manual2 else 3.3,
    direction1 = if (!is.null(input$direction1)) input$direction1 else ">=",
    direction2 = if (!is.null(input$direction2)) input$direction2 else ">=",
    use_manual1 = input$use_manual1,
    use_manual2 = input$use_manual2,
    use_ordering = input$use_ordering,
    id_var = input$id_var,
    order_var = input$order_var,
    train_prop = input$train_prop,
    seed = input$seed,
    boot_runs_cp = input$boot_runs,
    missing_mode = input$missing_mode,
    compare_mode = input$compare_mode
  )
}, error = function(e) {
  list(
    cut_tbl = data.frame(
      Marker = c(input$marker1, input$marker2),
      Method = c(
        ifelse(input$use_manual1, "Manual", pretty_method_name(input$method1)),
        ifelse(input$use_manual2, "Manual", pretty_method_name(input$method2))
      ),
      Direction = c(NA_character_, NA_character_),
      `Train Rows Used for Cutpoint` = c(NA_real_, NA_real_),
      `Train Cutpoint` = c(NA_real_, NA_real_),
      Message = e$message,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    perf_tbl = data.frame(
      Dataset = NA_character_,
      Test = NA_character_,
      RowsUsed = NA_real_,
      TP = NA_real_,
      FP = NA_real_,
      FN = NA_real_,
      TN = NA_real_,
      Sens = NA_real_,
      Spec = NA_real_,
      Youden = NA_real_,
      ER = NA_real_,
      Concord = NA_real_,
      Message = e$message,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  )
})

auc_tbl <- tryCatch({
  make_auc_table(dat, input$outcome_var, input$marker1, input$marker2, dir1, dir2)
}, error = function(e) {
  data.frame(
    Marker = c(input$marker1, input$marker2),
    Direction = c(dir1, dir2),
    AUC = c(NA_real_, NA_real_),
    Message = e$message,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
})

status_text("Analysis completed successfully.")

list(
  summary_tbl = summary_tbl,
  cut_tbl = cut_tbl,
  perf_tbl = perf_tbl,
  confusion_tbl = confusion_tbl,
  paired_tbl = paired_tbl,
  boot_tbl = boot_tbl,
  validation_cut_tbl = validation$cut_tbl,
  validation_perf_tbl = validation$perf_tbl,
  auc_tbl = auc_tbl,
  dir1 = dir1,
  dir2 = dir2,
  cut1 = cut1,
  cut2 = cut2
)
}, error = function(e) {
  status_text(paste("Error:", e$message))
  NULL
})
})

make_roc_plot <- reactive({
  req(result())
  
  dat <- dat_raw()
  dat <- process_data(dat, input$use_ordering, input$id_var, input$order_var)
  
  dir1_cut <- result()$dir1
  dir2_cut <- result()$dir2
  
  roc1 <- if (input$roc_type == "empirical") {
    build_marker_roc(dat[[input$outcome_var]], dat[[input$marker1]], dir1_cut, smooth = FALSE)
  } else {
    build_marker_roc(dat[[input$outcome_var]], dat[[input$marker1]], dir1_cut, smooth = TRUE)
  }
  
  roc2 <- if (input$roc_type == "empirical") {
    build_marker_roc(dat[[input$outcome_var]], dat[[input$marker2]], dir2_cut, smooth = FALSE)
  } else {
    build_marker_roc(dat[[input$outcome_var]], dat[[input$marker2]], dir2_cut, smooth = TRUE)
  }
  
  df1 <- data.frame(
    FPR = 1 - roc1$specificities,
    TPR = roc1$sensitivities,
    Marker = paste0(input$marker1, " (", dir1_cut, ")")
  )
  
  df2 <- data.frame(
    FPR = 1 - roc2$specificities,
    TPR = roc2$sensitivities,
    Marker = paste0(input$marker2, " (", dir2_cut, ")")
  )
  
  auc1 <- safe_auc(dat[[input$outcome_var]], dat[[input$marker1]], dir1_cut)
  auc2 <- safe_auc(dat[[input$outcome_var]], dat[[input$marker2]], dir2_cut)
  
  plot_df <- rbind(df1, df2)
  
  ggplot(plot_df, aes(x = FPR, y = TPR, color = Marker)) +
    geom_line(linewidth = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    labs(
      x = "1 - Specificity",
      y = "Sensitivity",
      color = "Marker",
      title = paste(ifelse(input$roc_type == "empirical", "Empirical", "Smoothed"), "ROC Curves"),
      subtitle = paste0(
        input$marker1, " AUC = ", ifelse(is.na(auc1), "NA", round(auc1, 3)),
        " | ",
        input$marker2, " AUC = ", ifelse(is.na(auc2), "NA", round(auc2, 3))
      )
    ) +
    theme_minimal()
})

output$status <- renderText(status_text())

output$summary_tbl <- renderTable({
  req(result())
  round_numeric_df(result()$summary_tbl, 4)
})

output$cut_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$cut_tbl, 4), options = list(pageLength = 10))
})

output$perf_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$perf_tbl, 4), options = list(pageLength = 10))
})

output$confusion_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$confusion_tbl, 4), options = list(pageLength = 10))
})

output$paired_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$paired_tbl, 4), options = list(pageLength = 20))
})

output$boot_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$boot_tbl, 4), options = list(pageLength = 10))
})

output$validation_cut_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$validation_cut_tbl, 4), options = list(pageLength = 10))
})

output$validation_perf_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$validation_perf_tbl, 4), options = list(pageLength = 20))
})

output$auc_tbl <- renderDT({
  req(result())
  datatable(round_numeric_df(result()$auc_tbl, 4), options = list(pageLength = 10))
})

output$roc_plot <- renderPlot({
  req(make_roc_plot())
  make_roc_plot()
})

output$download_summary <- downloadHandler(
  filename = function() "summary_table.csv",
  content = function(file) write.csv(result()$summary_tbl, file, row.names = FALSE)
)

output$download_cut <- downloadHandler(
  filename = function() "cutoff_table.csv",
  content = function(file) write.csv(result()$cut_tbl, file, row.names = FALSE)
)

output$download_perf <- downloadHandler(
  filename = function() "performance_table.csv",
  content = function(file) write.csv(result()$perf_tbl, file, row.names = FALSE)
)

output$download_confusion <- downloadHandler(
  filename = function() "confusion_tables.csv",
  content = function(file) write.csv(result()$confusion_tbl, file, row.names = FALSE)
)

output$download_paired <- downloadHandler(
  filename = function() "paired_difference_table.csv",
  content = function(file) write.csv(result()$paired_tbl, file, row.names = FALSE)
)

output$download_boot <- downloadHandler(
  filename = function() "bootstrap_ci_table.csv",
  content = function(file) write.csv(result()$boot_tbl, file, row.names = FALSE)
)

output$download_validation_cut <- downloadHandler(
  filename = function() "validation_cutpoints.csv",
  content = function(file) write.csv(result()$validation_cut_tbl, file, row.names = FALSE)
)

output$download_validation_perf <- downloadHandler(
  filename = function() "validation_performance.csv",
  content = function(file) write.csv(result()$validation_perf_tbl, file, row.names = FALSE)
)

output$download_auc <- downloadHandler(
  filename = function() "auc_table.csv",
  content = function(file) write.csv(result()$auc_tbl, file, row.names = FALSE)
)

output$download_roc_plot <- downloadHandler(
  filename = function() "roc_plot.png",
  content = function(file) {
    png(file, width = 1200, height = 900, res = 150)
    print(make_roc_plot())
    dev.off()
  }
)

output$download_selected_example <- downloadHandler(
  filename = function() {
    if (identical(input$data_source, "example1")) {
      "exampjul2026.csv"
    } else {
      "psa2b.csv"
    }
  },
  
  content = function(file) {
    source_file <- if (identical(input$data_source, "example1")) {
      "data/exampjul2026.csv"
    } else {
      "data/psa2b.csv"
    }
    
    validate(
      need(
        file.exists(source_file),
        paste("File not found:", source_file)
      )
    )
    
    file.copy(
      from = source_file,
      to = file,
      overwrite = TRUE
    )
  },
  
  contentType = "text/csv"
)

output$download_reference_pdf <- downloadHandler(
  filename = function() {
    "Biomarker_Cutoff_Comparison_App_Guide_Final.pdf"
  },
  
  content = function(file) {
    source_file <- "www/Biomarker_Cutoff_Comparison_App_Guide_Final.pdf"
    
    validate(
      need(
        file.exists(source_file),
        "The reference PDF was not included in the deployment."
      )
    )
    
    file.copy(
      from = source_file,
      to = file,
      overwrite = TRUE
    )
  },
  
  contentType = "application/pdf"
)
}

shinyApp(ui, server)