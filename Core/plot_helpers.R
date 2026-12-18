# Shared plotting helpers.

precision_label <- function(n) {
  power <- floor(log10(n))
  mantissa <- signif(n / 10^power, 10L)
  if (mantissa == 1) bquote(n == 10^.(power)) else bquote(n == .(mantissa) %*% 10^.(power))
}

# Prior labels for plots: a leading "H1" or "L2" is typeset as H^1 or L^2.
pretty_prior_label <- function(labels) {
  as.expression(lapply(labels, function(label) {
    parts <- regmatches(label, regexec("^([HL])([0-9])(.*)$", label))[[1L]]
    if (length(parts) == 4L) {
      bquote(.(as.name(parts[2L]))^.(as.numeric(parts[3L])) * .(parts[4L]))
    } else label
  }))
}
