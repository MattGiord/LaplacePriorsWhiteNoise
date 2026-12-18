# Runs Study 2 (Section 4.2): largest L2- and H1-RMSEs over the flat, dense and
# sparse ground truths, fitted exponents, and figures.
# In RStudio: open this file and click "Source" (or press Cmd+Shift+S).
# Settings of Study 2.
figures_only <- FALSE                # TRUE: only redraw the figures from the saved results
beta <- 4.5                           # regularity of the ground truths' class B^beta_1
radius <- 10                          # Besov radius: sum_l l^(beta - 1/2) |f_{0,l}| = radius
# Optimal scaling exponent for a prior of regularity alpha, cf. Corollary 6 of the article.
optimal_kappa <- function(alpha) (beta - alpha) / (2 * beta + 1)
# Priors compared: labels (no commas; a leading H1 or L2 is typeset as H^1 or
# L^2), regularities alpha (> 1) and scaling exponents kappa, delta_n = n^(-kappa).
priors <- data.frame(
  label = c("H1-tuned",               "Smoothness matching", "Unscaled undersmoothing", "L2-tuned"),
  alpha = c(beta - 3,                 beta,                  beta - 3,                  beta - 1),
  kappa = c(optimal_kappa(beta - 3),  0,                     0,                         optimal_kappa(beta - 1))
)
losses <- c("L2", "H1")               # losses: L2 and/or H1
n_from <- 3                           # RMSE curves: n from 10^n_from ...
n_to <- 15                            # ... to 10^n_to ...
n_step <- 0.25                        # ... in steps of n_step on the log10 scale
replications <- 100                   # simulated datasets per n for the reported (Monte Carlo)
                                      # RMSEs; 0: quadrature only
mc_n_step <- 0.5                      # Monte Carlo every mc_n_step decades of n
fit_from <- 1e12                      # exponents fitted for n >= fit_from (on the grid)
rebase_at <- 1e12                     # start of the rebased panel (on the grid)
coefficient_n <- c(1e5, 1e6, 1e7)     # n in the coefficient figures (on the grid)
spike_of <- "Smoothness matching"     # prior whose worst sparse truth is shown in the coefficient figures
block_of <- "L2-tuned"                # prior whose worst dense truth is shown in the coefficient figures

local({
  # Work from the main folder of the repository, i.e. the parent of this file's folder.
  this_folder <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
  candidates <- c(dirname(this_folder), this_folder)
  found <- file.exists(file.path(candidates, "Core", "posterior.R"))
  if (!any(found)) {
    stop("Please source this file, or set the working directory to the main folder of the repository.",
         call. = FALSE)
  }
  here <- candidates[which(found)[1L]]
  old <- setwd(here)
  on.exit(setwd(old))
  # Each step runs as a separate R process (as Rscript from a terminal),
  # starting from a clean session; the script stops at the first failure.
  run_steps <- function(steps) {
    rscript <- file.path(R.home("bin"), "Rscript")  # system2 quotes it itself
    for (step in steps) {
      message("\n=== Running ", paste(step, collapse = " "), " ===")
      started <- Sys.time()
      if (system2(rscript, c("--vanilla", shQuote(step))) != 0L) {
        stop("Step failed: ", paste(step, collapse = " "), call. = FALSE)
      }
      message("=== Done in ", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1),
              " min ===")
    }
  }
  setting <- function(name, value) paste0("--", name, "=", paste(as.character(value), collapse = ","))
  computations <- list(
    c("Study2/risks.R", setting("beta", beta), setting("radius", radius),
      setting("prior-labels", priors$label), setting("prior-alpha", priors$alpha),
      setting("prior-kappa", priors$kappa), setting("losses", losses),
      setting("n-from", n_from), setting("n-to", n_to), setting("n-step", n_step),
      setting("fit-from", fit_from), setting("replications", replications),
      setting("mc-n-step", mc_n_step)))
  figures <- list(
    c("Study2/figures.R", setting("coefficient-n", coefficient_n),
      setting("spike-of", spike_of), setting("block-of", block_of),
      setting("rebase-at", rebase_at)))
  # With figures_only, the results saved in Study2/Results by the last full run
  # are used (their settings, e.g. beta and the priors, are those of that run).
  run_steps(if (figures_only) figures else c(computations, figures))
  if (!figures_only) {
    message("Fitted and predicted exponents saved in Study2/Results/exponents.csv.")
  }
  # Display the figures (also saved in the Figures folder) in the Plots panel.
  source("Study2/figures.R", local = TRUE)
  show_study2_figures(rebase_at = rebase_at)
  message("The figures are shown in the Plots panel (use the arrows to browse them).")
})
