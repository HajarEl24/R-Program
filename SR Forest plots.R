library(meta)

# ---- ----
to_num <- function(x) {
  x <- as.character(x)
  x <- gsub("\\s+", "", x)
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
}

# ---- Creating forest-plot  ----
make_auc_forest <- function(path, main_title, outfile, xlim_vec) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  names(d) <- tolower(gsub("\\s+", "_", trimws(names(d))))
  
  # Defining columns
  auc_col <- intersect(c("auc","auroc","c","c_stat","cstat"), names(d))[1]
  stopifnot(!is.na(auc_col))
  d$auc_orig <- to_num(d[[auc_col]])   # Report AUROC
  
  # Defining CI columns in .csv
  cil_col <- intersect(c("ci_l","lcl","lower","lower_ci","ci_lower"), names(d))[1]
  ciu_col <- intersect(c("ci_u","ucl","upper","upper_ci","ci_upper"), names(d))[1]
  
  z <- qnorm(0.975)
  # Tell R to use the CI provided in the .csv 
  if (!is.na(cil_col) && !is.na(ciu_col)) {
    d$ci_l <- to_num(d[[cil_col]])
    d$ci_u <- to_num(d[[ciu_col]])
    d$AUC  <- (d$ci_l + d$ci_u) / 2
    d$SE   <- (d$ci_u - d$ci_l) / (2 * z)
  } else {
    se_col <- intersect(c("se","se_auc","se_auroc","stderr","std_error"), names(d))[1]
    stopifnot(!is.na(se_col))
    d$AUC  <- to_num(d[[auc_col]])
    d$SE   <- to_num(d[[se_col]])
    d$ci_l <- d$AUC - z * d$SE
    d$ci_u <- d$AUC + z * d$SE
  }
  
  # labeling columns
  if ("study" %in% names(d) && "year" %in% names(d)) {
    d$studylab <- paste(d$study, d$year, sep = ", ")
  } else if ("study" %in% names(d)) {
    d$studylab <- d$study
  } else {
    d$studylab <- paste("Study", seq_len(nrow(d)))
  }
  
  if (!("n" %in% names(d)))          d$n <- NA_real_
  if (!("population" %in% names(d))) d$population <- ""
  if (!("score" %in% names(d)))      d$score <- ""
  d$blank <- ""
  
  meta::settings.meta(hakn = FALSE, method.random.ci = "classic")
  
  m <- metagen(
    TE         = d$AUC,
    seTE       = d$SE,
    studlab    = d$studylab,
    sm         = "AUC",
    method.tau = "REML",
    hakn       = FALSE,
    data       = d,
    comb.fixed = FALSE
  )
  
  #Set teh size of the forest plot
  png(outfile, width = 2300, height = 650, res = 220)
  par(mar = c(5,5,2,2), oma = c(3,0,0,0))
  
  forest(
    m,
    main        = main_title,
    xlab        = "AUROC",
    xlim        = xlim_vec,
    digits      = 2,
    digits.weight = 1,
    leftcols    = c("studylab", "n", "blank", "population", "score"),
    leftlabs    = c("Study", "N", "", "Population", "Scoring System"),
    rightcols   = c("auc_orig", "ci"),
    rightlabs   = c("AUC (reported)", "95% CI"),
    comb.random = FALSE,
    random      = FALSE,
    print.tau2  = FALSE,
    print.I2    = FALSE,
    print.pval.Q= FALSE,
    test.overall= FALSE,
    col.diamond = "black",
    col.square  = "black",
    col.square.lines = "black",
    smlab       = "",
    weight      = "same",
    squaresize  = 0.3
  )
  
  dev.off()
}

# ---- My datasets ----
# For KTx
make_auc_forest(
  path      = "SAPS_III_KTx.csv",
  main_title= "SAPS III: AUROC Meta-analysis",
  outfile   = "SAPS_III_KTx_forest_clean.png",
  xlim_vec  = c(0.20, 1.00)
)
make_auc_forest(
  path      = "SOFA_KTx.csv",
  main_title= "SOFA KTx: AUROC Meta-analysis",
  outfile   = "SOFA_KTx_forest_clean.png",
  xlim_vec  = c(0.40, 0.80)
)

# For ESKD

make_auc_forest(
  path      = "APACHE_II_ESKD.csv",
  main_title= "APACHE II: AUROC Meta-analysis",
  outfile   = "APACHE_II_ESKD_forest_clean.png",
  xlim_vec  = c(0.50, 1.00)
)

make_auc_forest(
  path      = "SAPS_II_ESKD.csv",
  main_title= "SAPS II: AUROC Meta-analysis",
  outfile   = "SAPS_II_ESKD_forest_clean.png",
  xlim_vec  = c(0.50, 1.00)
)

make_auc_forest(
  path      = "APACHE_III_ESKD.csv",
  main_title= "APACHE III: AUROC Meta-analysis",
  outfile   = "APACHE_III_ESKD_forest_clean.png",
  xlim_vec  = c(0.50, 1.00)
)

make_auc_forest(
  path      = "SOFA_ESKD.csv",
  main_title= "SOFA ESKD: AUROC Meta-analysis",
  outfile   = "SOFA_ESKD_forest_clean.png",
  xlim_vec  = c(0.40, 1.00)
)


