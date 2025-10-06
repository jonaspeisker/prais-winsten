#### felm with Prais-Winsten ####
felm_pw <- function(formula, time, unit, data, max_iter = 50L, tol = 1e-04) {
  require(lfe)
  require(data.table)
  data <- data.table(data)
  setnames(data,
    old = c(time, unit),
    new = c("time", "unit")
    )
  time <- unit <- NULL
  data <- data[order(unit, time),]
  
  # regression to project out FE and get initial residuals 
  felm_res <- felm(formula = formula, data = data, keepCX = TRUE, keepX = TRUE)
  
  x_cols <- rownames(felm_res$coefficients)
  yx_cols <- c(felm_res$lhs, x_cols)
  # has clustered SE?
  cluster_se <- !is.null(felm_res$clustervar)
  
  # store centered data in c_data
  c_data <- data.table(
    unit = data[, unit],
    time = data[, time], 
    felm_res$cY,
    felm_res$cX,
    res = felm_res$residuals[,1]
  )
  if (cluster_se) {
    c_data <- cbind(c_data, cluster = as.matrix(data)[ , names(felm_res$clustervar)])
  } 
  
  # get lagged residuals for initial estimation of rho
  res_data <- c_data[
    order(unit, time), 
    .(res, res_l1 = shift(res, 1)),
    by = .(unit)
  ]
  rho_last <- 1000
  rho <- 0
  rho_stats <- c(rho)
  i <- 1
  cat("Iteration 0: rho = ", round(rho, 4), "\n", sep = "")
  
  # iterate until max is reached or rho converges
  while (i <= max_iter & abs(rho - rho_last) > tol) {
    rho_lm <- felm(formula = res ~ res_l1, data = res_data)
    rho_last <- rho
    rho <- rho_lm$coefficients ["res_l1",]
    rho_stats <- append(rho_stats, rho)
    pw_data <- copy(c_data)
    # Prais-Winsten transformation
    pw_data[
      order(unit, time),
      index := 1:.N,
      by = .(unit)
    ][
      order(unit, time),
      c(yx_cols) := lapply(.SD, function(x){
        fifelse(
          index == 1,
          sqrt(1 - rho^2) * x, # first observation in each panel unit
          x - (rho * shift(x, 1)) # others
        )
      }),
      .SDcols = c(yx_cols),
      by = .(unit)
    ]
    
    # estimate new rho with data transformed with previous rho
    felm_pw <- felm( 
      formula = as.formula(
        paste0(
          felm_res$lhs, "~",
                 paste0("0 + `", paste0(x_cols, collapse = "` + `"), "`"),
          "|", 0, "|", 0, "|", # fe already projected out
          ifelse(cluster_se, "cluster", 0)
        )), 
      data = pw_data, 
      exactDOF = felm_res$N - felm_res$p, # degrees of freedom of full model
      keepCX = TRUE, keepX = TRUE
      )
    
    # post-dict values with original data and PW coefficients
    fit <- as.matrix(c_data[, ..x_cols]) %*% as.vector(felm_pw$coefficients)
    res_temp <- data.frame(c_data[ , felm_res$lhs, with = FALSE] - fit)
    res_data <- data.table(
      unit = c_data[, unit],
      time = c_data[, time], 
      res = res_temp[,1]
    )
    
    # residuals for next iteration
    res_data <- res_data[
      order(unit, time), 
      .(res, res_l1 = shift(res, 1)),
      by = .(unit)
    ]
    cat("Iteration ", i, ": rho = ", round(rho, 4), "\n", sep = "")
    if (i == max_iter) {
      message("Estimation was stopped, because the maximum number of iterations was reached.")
    }
    i <- i + 1
  }
  felm_pw$rho <- rho
  return(felm_pw)
}
