# Runs Study 1 (Section 4.1): reconstructions, error rates and figures.
# In RStudio: open this file and click "Source" (or press Cmd+Shift+S).
# Settings of Study 1.
figures_only <- FALSE                 # TRUE: only redraw the figures from the saved results
amplitude <- 1                        # common L2 norm of the three ground truths
# Priors: all combinations of these regularities alpha (> 1) and scaling exponents
# kappa (< 1/2), with delta_n = n^(-kappa).
alpha_grid <- c(1.5, 3)
kappa_grid <- c(0, 0.1)
# Prior of the figures (reconstructions and error decay): one of the priors above.
figure_prior <- c(alpha = 1.5, kappa = 0.1)
reconstruction_n <- c(1e3, 1e4, 1e5)  # n in the reconstruction figures
n_from <- 3                           # error curves: n from 10^n_from ...
n_to <- 15                            # ... to 10^n_to ...
n_step <- 0.25                        # ... in steps of n_step on the log10 scale
replications <- 100                   # simulated datasets per truth, prior and n for the
                                      # reported (Monte Carlo) errors; 0: quadrature only
mc_n_step <- 0.5                      # Monte Carlo every mc_n_step decades of n
fit_from <- 1e12                      # slopes fitted for n >= fit_from
legend_last_only <- TRUE              # legend only in the last reconstruction figure
anchor <- 1e7                         # predicted-rate lines anchored at this n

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
  if (!any(abs(figure_prior[["alpha"]] - alpha_grid) < 1e-9) ||
      !any(abs(figure_prior[["kappa"]] - kappa_grid) < 1e-9)) {
    stop("figure_prior must be one of the priors of alpha_grid and kappa_grid.", call. = FALSE)
  }
  prior <- c(setting("alpha", figure_prior[["alpha"]]), setting("kappa", figure_prior[["kappa"]]))
  truths <- setting("amplitude", amplitude)
  computations <- list(
    c("Study1/reconstructions.R", truths, prior,
      setting("reconstruction-n", reconstruction_n)),
    c("Study1/error_rates.R", truths, prior,
      setting("alpha-grid", alpha_grid), setting("kappa-grid", kappa_grid),
      setting("n-from", n_from), setting("n-to", n_to), setting("n-step", n_step),
      setting("fit-from", fit_from), setting("replications", replications),
      setting("mc-n-step", mc_n_step)))
  figures <- list(
    c("Study1/figures.R", prior, setting("anchor", anchor),
      setting("legend-last-only", as.integer(legend_last_only))))
  # With figures_only, the results saved in Study1/Results by the last full run
  # are used (their settings, e.g. amplitude and priors, are those of that run).
  run_steps(if (figures_only) figures else c(computations, figures))
  # Display the figures (also saved in the Figures folder) in the Plots panel.
  source("Study1/figures.R", local = TRUE)
  show_study1_figures(anchor = anchor, alpha = figure_prior[["alpha"]],
                      kappa = figure_prior[["kappa"]])
  message("The figures are shown in the Plots panel (use the arrows to browse them).")
})
