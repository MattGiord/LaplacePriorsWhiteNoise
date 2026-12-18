# Runs the checks of the shared code (posterior and wavelet basis).
# In RStudio: open this file and click "Source" (or press Cmd+Shift+S).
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
  run_steps(list(
  "Core/validate.R"
  ))
})

