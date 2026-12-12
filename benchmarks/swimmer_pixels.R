# Rebuild the Swimmer comparison in the README. Run from the repository root.
source("benchmarks/parts.R")

swimmer_example <- function(flip = 1, seed = 1, file = "inputs/swimmer.tsv.gz") {
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  a <- swimmer(file)
  noise <- flip / 100
  set.seed(890000 + 101 * (100 + seed) + round(flip))
  y <- matrix(rbinom(length(a$y), 1, noise + (1 - 2*noise) * a$y), nrow(a$y))
  set.seed(120000 + seed)
  fit <- bestrankGMF(y, binomial(), nonnegative = TRUE, sparse = "both",
                    dispersion = 1, max_rank = 22L, sweeps = 5L, cycles = 3L)
  # Everything below is for display and assessment, after the fit.
  masks <- fit$V > 0
  masks[a$trunk, ] <- FALSE
  quality <- match_masks(a$truth, masks)
  errors <- rowSums((predict(fit) >= 0.5) != a$y)
  summary <- data.frame(flip, seed, k = fit$k, masks = unname(quality[1]),
                        perfect = sum(errors == 0), errors = sum(errors),
                        changed = sum(y != a$y))
  list(observed = y, probabilities = predict(fit), masks = masks,
       torso = a$trunk, fit = fit, quality = quality, summary = summary)
}

check_swimmer <- function() {
  grid <- expand.grid(seed = 1:4, flip = c(0.5, 1:5))
  results <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
    swimmer_example(grid$flip[i], grid$seed[i])$summary
  }))
  write.csv(results, "benchmarks/results/swimmer_pixels.csv", row.names = FALSE)
  results
}
