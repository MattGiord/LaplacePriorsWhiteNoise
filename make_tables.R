# Prints Tables 1 and 2 of the article from the results saved by
# Study1/run_study1.R and Study2/run_study2.R (in Study1/Results and Study2/Results).
# In RStudio: open this file and click "Source" (or press Cmd+Shift+S). From a
# terminal: run Rscript --vanilla make_tables.R from the main folder of the repository.
local({
  this_folder <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
  if (!length(this_folder)) this_folder <- getwd()
  if (!file.exists(file.path(this_folder, "Core", "posterior.R"))) {
    stop("Please source this file, or set the working directory to the main folder of the repository.",
         call. = FALSE)
  }
  old <- setwd(this_folder)
  on.exit(setwd(old))
  exponent <- function(x) sprintf("%.4f", x)
  span <- function(x) {
    ends <- exponent(range(x))
    if (ends[1L] == ends[2L]) ends[1L] else paste0(ends[1L], "--", ends[2L])
  }

  # Table 1: fitted exponents of the L2- and H1-RMSEs (Monte Carlo averages),
  # ranges over the three ground truths, and the exponents predicted by Theorem 2.
  slopes <- read.csv("Study1/Results/baseline_rate_slopes.csv")
  if (anyNA(slopes$monte_carlo_fitted_slope)) {
    stop("Study1/Results contains no Monte Carlo errors: run Study1/run_study1.R ",
         "with replications > 0.", call. = FALSE)
  }
  priors1 <- unique(slopes[c("alpha", "kappa")])
  priors1 <- priors1[order(priors1$alpha, priors1$kappa), ]
  table1 <- do.call(rbind, lapply(seq_len(nrow(priors1)), function(i) {
    rows <- slopes[slopes$alpha == priors1$alpha[i] & slopes$kappa == priors1$kappa[i], ]
    l2 <- rows[rows$norm == "L2", ]
    h1 <- rows[rows$norm == "H1", ]
    data.frame(alpha = priors1$alpha[i], kappa = priors1$kappa[i],
               L2_fitted = span(-l2$monte_carlo_fitted_slope),
               L2_predicted = exponent(-l2$theoretical_slope[1L]),
               H1_fitted = span(-h1$monte_carlo_fitted_slope),
               H1_predicted = exponent(-h1$theoretical_slope[1L]))
  }))
  cat("\nTable 1: fitted and predicted exponents of the L2- and H1-RMSEs, n from ",
      format(slopes$fit_min_n[1L]), " to ", format(slopes$fit_max_n[1L]), ".\n\n", sep = "")
  print(table1, row.names = FALSE)

  # Table 2: fitted exponents of the worst-case L2- and H1-RMSEs (Monte Carlo
  # averages), exponents predicted by Theorem 2, and the ground truth attaining
  # the worst case (Flat when within 1% of the flat truth's squared risk) for
  # all n in the range of the fits.
  exponents <- read.csv("Study2/Results/exponents.csv")
  exponents <- exponents[exponents$truths == "All", ]
  if (!"monte_carlo" %in% names(exponents) || anyNA(exponents$monte_carlo)) {
    stop("Study2/Results contains no Monte Carlo errors: run Study2/run_study2.R ",
         "with replications > 0.", call. = FALSE)
  }
  risks <- read.csv("Study2/Results/risks.csv")
  fit_from <- min(risks$n[risks$n >= 1e12])  # fit_from in Study2/run_study2.R
  worst <- risks[risks$max_posterior_rms & risks$n >= fit_from, ]
  worst_case <- function(prior, loss) {
    paste(unique(worst$maximising_truth[worst$prior == prior & worst$loss == loss]),
          collapse = "/")
  }
  priors2 <- read.csv("Study2/Results/priors.csv")
  table2 <- do.call(rbind, lapply(seq_len(nrow(priors2)), function(i) {
    prior <- priors2$prior[i]
    cell <- function(loss) {
      row <- exponents[exponents$prior == prior & exponents$loss == loss, ]
      c(exponent(row$monte_carlo), exponent(row$predicted), worst_case(prior, loss))
    }
    l2 <- cell("L2")
    h1 <- cell("H1")
    data.frame(prior = prior, alpha = priors2$alpha[i], kappa = priors2$kappa[i],
               L2_fitted = l2[1L], L2_predicted = l2[2L], L2_worst_case = l2[3L],
               H1_fitted = h1[1L], H1_predicted = h1[2L], H1_worst_case = h1[3L])
  }))
  cat("\nTable 2: fitted and predicted exponents of the worst-case L2- and H1-RMSEs, ",
      "n from ", format(fit_from), " to ", format(max(risks$n)), ".\n\n", sep = "")
  print(table2, row.names = FALSE)
})
