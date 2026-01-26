library(meta)
library(grid)

#===============================================================================
# APACHE II AUROC Meta-Analysis
# 
# WORKFLOW GUIDELINES IMPLEMENTED:
# 1. Transform AUROC → logit
# 2. Pool using random-effects (REML)
# 3. Back-transform pooled estimates
# 4. Display forest plot on AUROC scale
#===============================================================================

# ---- managing commas/spaces) ----
to_num <- function(x) {
  x <- as.character(x)
  x <- gsub("\\s+", "", x)
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
}

# ---- reading CSV file ----
path <- "APACHE_II_ESKD.csv"
d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
names(d) <- tolower(gsub("\\s+", "_", trimws(names(d))))

# ---- mapping columns ----
auc_col <- intersect(c("auc","auroc","c","c_stat","cstat"), names(d))[1]
stopifnot(!is.na(auc_col))

cil_col <- intersect(c("ci_l","lcl","lower","lower_ci","ci_lower"), names(d))[1]
ciu_col <- intersect(c("ci_u","ucl","upper","upper_ci","ci_upper"), names(d))[1]

# store the reported AUROC from CSV
d$auc_orig <- to_num(d[[auc_col]])

# ---- adding study labels ----
if ("study" %in% names(d) && "year" %in% names(d)) {
  d$studylab <- paste(d$study, d$year, sep = ", ")
} else if ("study" %in% names(d)) {
  d$studylab <- d$study
} else {
  d$studylab <- paste("Study", seq_len(nrow(d)))
}

d$ci_auc <- sprintf("[%.2f; %.2f]", d$ci_l, d$ci_u)

# create additional columns to forest plot
if (!("n" %in% names(d))) d$n <- NA_real_
if (!("population" %in% names(d))) d$population <- ""
if (!("score" %in% names(d))) d$score <- ""

#===============================================================================
# STEP 1: TRANSFORM AUROC → LOGIT
#===============================================================================
# Transforming individual study AUROC values to logit scale for pooling 
eps <- 1e-6
z <- qnorm(0.975)

# reported AUROC as the point estimate
d$AUC <- d$auc_orig

# clamp AUROC and CI bounds
clamp01 <- function(x, eps=1e-6) pmin(pmax(x, eps), 1 - eps)

d$AUC_adj  <- clamp01(d$AUC, eps)

if (!is.na(cil_col) && !is.na(ciu_col)) {
  # when CI available → compute SE on LOGIT scale from CI bounds
  d$ci_l <- clamp01(to_num(d[[cil_col]]), eps)
  d$ci_u <- clamp01(to_num(d[[ciu_col]]), eps)
  
  d$TE_logit   <- qlogis(d$AUC_adj)
  d$seTE_logit <- (qlogis(d$ci_u) - qlogis(d$ci_l)) / (2 * z)
  
} else {
  # when CI not available → back to AUROC + SE, then delta method to logit SE
  se_col  <- intersect(c("se","se_auc","se_auroc","stderr","std_error"), names(d))[1]
  stopifnot(!is.na(se_col))
  
  d$SE <- to_num(d[[se_col]])
  d$ci_l <- d$AUC - z * d$SE
  d$ci_u <- d$AUC + z * d$SE
  
  d$TE_logit   <- qlogis(d$AUC_adj)
  d$seTE_logit <- d$SE / (d$AUC_adj * (1 - d$AUC_adj))
}

# updating CI label string to fit AUROC scale
d$ci_auc <- sprintf("[%.2f; %.2f]", d$ci_l, d$ci_u)

#===============================================================================
# STEP 2: POOL USING RANDOM-EFFECTS (REML)
#===============================================================================
# Pool the logit-transformed AUROC values using random-effects model with REML estimator for heterogeneity

meta::settings.meta(hakn = FALSE, method.random.ci = "classic")

m <- metagen(
  TE         = d$TE_logit,
  seTE       = d$seTE_logit,
  studlab    = d$studylab,
  sm         = "PLOGIT",    
  method.tau = "REML",
  comb.fixed = FALSE,
  comb.random = TRUE,
  data       = d
)

m$data$ci_auc <- d$ci_auc

#===============================================================================
# STEP 3: BACK-TRANSFORM POOLED ESTIMATES TO AUROC SCALE
#===============================================================================
# Extract pooled estimates from logit scale and back-transform to AUROC scale using inverse logit function (plogis)

z <- qnorm(0.975)

# extractinig pooled estimates on logit scale
TE_logit   <- m$TE.random
se_logit   <- m$seTE.random
tau2 <- (m$tau)^2

# confidence interval on logit scale
ci_l_logit <- TE_logit - z * se_logit
ci_u_logit <- TE_logit + z * se_logit

# back-transform pooled estimate to AUROC scale using inverse logit (plogis)
pooled_auroc <- plogis(m$TE.random)
pooled_ci_l <- plogis(m$lower.random) #Ensures CI uses t-distribution with k-1df
pooled_ci_u <- plogis(m$upper.random)

pooled_auroc <- plogis(TE_logit)
pooled_ci_l <- plogis(ci_l_logit)
pooled_ci_u <- plogis(ci_u_logit)

# --- Prediction interval computed on logit scale ---
pi_l_logit <- TE_logit - z * sqrt(se_logit^2 + tau2)
pi_u_logit <- TE_logit + z * sqrt(se_logit^2 + tau2)


# back-transform individual study estimates and PI to AUROC scale
d$TE_auc <- plogis(d$TE_logit)
d$seTE_auc <- d$seTE_logit * d$TE_auc * (1 - d$TE_auc)
pi_l_auc <- plogis(pi_l_logit)
pi_u_auc <- plogis(pi_u_logit)

# Print summary of back-transformed pooled estimates
cat("\n")
cat("================================================================================\n")
cat("POOLED ESTIMATES (Back-transformed from Logit to AUROC Scale)\n")
cat("================================================================================\n")
cat(sprintf("Pooled AUROC:                    %.4f\n", pooled_auroc))
cat(sprintf("95%% Confidence Interval:         [%.4f; %.4f]\n", pooled_ci_l, pooled_ci_u))
cat(sprintf("Prediction Interval:             [%.4f; %.4f]\n", 
            pi_l_auc, pi_u_auc))
cat(sprintf("Tau-squared (τ²):               %.6f\n", tau2))
cat(sprintf("I-squared (I²):                 %.1f%%\n", m$I2 * 100))
cat("================================================================================\n")
cat("\n")

#===============================================================================
# STEP 4: DISPLAY FOREST PLOT
#===============================================================================
# Let's create forest plot showing:
# - Individual study estimates on AUROC scale (back-transformed from logit)
# - Pooled random-effects estimate
# - Heterogeneity stats

tiff("APACHE_II_ESKD_forest_AUROCscale.tiff", width=2300, height=750, res=300)

auc_ticks <- seq(0.50, 0.90, by= 0.1)

forest(
  m,
  backtransf = TRUE,       # show AUROC on x-axis (not logits)
  xlab       = "AUROC",
  xlim       = c(0.50, 0.99),
  at         = auc_ticks,  
  at.lab     = sprintf("%.1f", auc_ticks),
  
  leftcols   = c("studylab", "n", "population", "score"),
  leftlabs   = c("Study", "N", "Population", "Scoring System"),
  
  rightcols  = c("auc_orig", "ci_auc"),
  rightlabs  = c("AUROC", "95% CI"),
  
  comb.random = TRUE,
  print.tau2  = TRUE,
  print.I2    = TRUE,
  print.pval.Q = TRUE,
  print.tau   = TRUE,
  
  prediction  = TRUE,
  text.predict = "Prediction Interval",
  ref      = NA,
  fontsize = 8,
  smlab= "",
  col.diamond       = "black",
  col.square        = "black",
  col.square.lines  = "black",
  weight            = "same",
  squaresize        = 0.3
)

# ---- Add pooled AUROC/CI and PI values manually under AUROC and 95% CI columns ----
# requires the following from STEP 3: pooled_auroc, pooled_ci_l, pooled_ci_u, pi_l_auc, pi_u_auc

pooled_txt    <- sprintf("%.2f", pooled_auroc)
pooled_ci_txt <- sprintf("[%.2f; %.2f]", pooled_ci_l, pooled_ci_u)
pi_txt        <- sprintf("[%.2f; %.2f]", pi_l_auc, pi_u_auc)

# y positions: tweaking y_pooled and y_pi slightly
y_pooled <- 0.300   # same row as "Random effects model"
y_pi     <- 0.225   # same row as "Prediction Interval"

# x positions: AUROC value column and CI column
x_auc <- 0.855
x_ci  <- 0.950

grid.text(pooled_txt,    x = unit(x_auc, "npc"), y = unit(y_pooled, "npc"),
          just = "right", gp = gpar(fontsize = 8, fontface = "bold"))
grid.text(pooled_ci_txt, x = unit(x_ci,  "npc"), y = unit(y_pooled, "npc"),
          just = "right", gp = gpar(fontsize = 8, fontface = "bold"))
grid.text(pi_txt,        x = unit(x_ci,  "npc"), y = unit(y_pi, "npc"),
          just = "right", gp = gpar(fontsize = 8, fontface = "bold"))

dev.off()
