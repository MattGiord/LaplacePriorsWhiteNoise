# Shared code: settings passed from the run_*.R scripts to the individual steps
# as command-line arguments of the form --name=value (vectors comma-separated).

study_setting <- function(name, default) {
  prefix <- paste0("--", name, "=")
  given <- grep(prefix, commandArgs(trailingOnly = TRUE), value = TRUE, fixed = TRUE)
  given <- given[startsWith(given, prefix)]
  if (!length(given)) return(default)
  value <- suppressWarnings(as.numeric(strsplit(substring(given[1L], nchar(prefix) + 1L), ",",
                                                fixed = TRUE)[[1L]]))
  if (!length(value) || anyNA(value)) stop("Invalid value in ", given[1L], call. = FALSE)
  value
}

# Text settings (e.g. prior labels), comma-separated; labels cannot contain commas.
study_setting_text <- function(name, default) {
  prefix <- paste0("--", name, "=")
  given <- commandArgs(trailingOnly = TRUE)
  given <- given[startsWith(given, prefix)]
  if (!length(given)) return(default)
  strsplit(substring(given[1L], nchar(prefix) + 1L), ",", fixed = TRUE)[[1L]]
}

# Grid of noise precisions n = 10^from, ..., 10^to, equispaced on the log scale.
log_grid <- function(from, to, step) {
  if (!(is.finite(from) && is.finite(to) && is.finite(step) && from < to && step > 0)) {
    stop("Invalid grid of n: from 10^", from, " to 10^", to, " in steps of ", step, call. = FALSE)
  }
  round(10^seq(from, to, by = step))
}

# Matches each value in x to a point of grid (up to rounding), with a clear error
# message if a value does not lie on the grid.
snap_to_grid <- function(x, grid, label) {
  at <- vapply(x, function(v) {
    hit <- which(abs(grid / v - 1) < 1e-6)
    if (length(hit) != 1L) {
      stop(label, " = ", format(v), " is not one of the values of n in the grid (",
           format(min(grid)), " to ", format(max(grid)), ").", call. = FALSE)
    }
    hit
  }, integer(1L))
  grid[at]
}
