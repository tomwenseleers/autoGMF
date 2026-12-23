# Revisit the one near tie in the archived effective-dimension experiment.
# Run from the repository root. This is a retrospective numerical check.
source("benchmarks/ablation.R")
d <- simulate_panel("scRNA", seed = 105L, n = 240L, p = 180L, amplitude = .55)
run_case <- function(sweeps, cpp, threads) {
    set.seed(193105L)
    fit <- gmf(d$train, d$family, X = d$X, Z = d$Z, offset = d$offset,
               max_rank = 7L, ic = "prediction", compiled = cpp,
               ncores = threads, sweeps = sweeps)
    path <- fit$trace
    at_rank <- function(k) {
        i <- which(path$k == k)
        if (length(i)) path$Q[i[1L]] else NA_real_
    }
    data.frame(sweeps = sweeps, compiled = cpp, threads = threads,
               rank = fit$k, target = 3L, objective = fit$gic,
               change_1_to_2 = at_rank(2L) - at_rank(1L),
               risk = twice_kl(d, predict(fit)))
}
grid <- expand.grid(sweeps = c(6L, 12L, 24L), compiled = c(TRUE, FALSE))
fits <- lapply(seq_len(nrow(grid)), function(i)
    run_case(grid$sweeps[i], grid$compiled[i], 1L))
for (cores in c(2L, 4L)) fits[[length(fits)+1L]] <- run_case(6L, TRUE, cores)
report <- do.call(rbind, fits)
print(report, digits = 9)
stopifnot(all(is.finite(report$objective)), all(is.finite(report$risk)),
          all(report$rank >= 0L), all(report$rank <= 7L))
dir.create("runs/results", recursive = TRUE, showWarnings = FALSE)
write.csv(report, "runs/results/ablation_sensitivity.csv", row.names = FALSE)
