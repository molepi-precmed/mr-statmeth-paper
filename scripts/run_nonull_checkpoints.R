## Run non-null simulations in batches, saving batch results.
## To run on macOS disable mclapply outer parallelisation by setting
## mc.cores.outer to 1; mclapply produces a fork-safety crash.
## Run from the repository root: Rscript scripts/run_nonull_checkpoints.R
## For a quick test set MR_NBATCH and MR_NBATCHES, e.g. MR_NBATCH=2 MR_NBATCHES=1
## On Linux set MR_CORES to run simulated datasets in parallel (leave at 1 on macOS)

.sourced_by_run_null <- TRUE
source("scripts/mrdebunk.R")

mc.cores.outer <- as.integer(Sys.getenv("MR_CORES", "1"))
N.batch <- as.integer(Sys.getenv("MR_NBATCH", "50"))
N.batches <- as.integer(Sys.getenv("MR_NBATCHES", "10"))
J <- 20L
theta.effect <- 0.25
summary.file <- sprintf("MRteststats_nonull_J%d_N%d.RDS", J, N.batch * N.batches)

batch.results <- vector("list", N.batches)

for (batch in seq_len(N.batches)) {
  checkpoint.file <- sprintf("MRteststats_nonull_J%d_batch%02d.RDS", J, batch)

  if (file.exists(checkpoint.file)) {
    checkpoint <- readRDS(checkpoint.file)
    if (checkpoint$N.batch != N.batch) {
      stop("Checkpoint '", checkpoint.file, "' was created with N.batch = ", checkpoint$N.batch,
           " but current N.batch = ", N.batch, ". Delete stale checkpoint files or restore ",
           "the original N.batch before resuming.")
    }
    if (!is.null(checkpoint$J) && checkpoint$J != J) {
      stop("Checkpoint '", checkpoint.file, "' was created with J = ", checkpoint$J,
           " but current J = ", J, ". Delete stale checkpoint files or restore the original J before resuming.")
    }
    if (!is.null(checkpoint$theta.effect) && checkpoint$theta.effect != theta.effect) {
      stop("Checkpoint '", checkpoint.file, "' was created with theta.effect = ", checkpoint$theta.effect,
           " but current theta.effect = ", theta.effect, ". Delete stale checkpoint files or restore ",
           "the original theta.effect before resuming.")
    }
    cat("\n===== Batch", batch, "of", N.batches, "already complete; loading", checkpoint.file, "=====\n")
    batch.results[[batch]] <- checkpoint$teststats
    next
  }

  cat("\n===== Batch", batch, "of", N.batches, "=====\n")
  set.seed(batch * 100L)
  teststats.batch <- run_mr_tests(theta.effect * sample(c(-1, 1), size = N.batch, replace = TRUE),
    use_delta = use.delta, fraction_pleio = fraction_pleio,
    slab_scale = slab_scale, slab_df = slab_df, priorsd_theta = priorsd_theta,
    J = J, mc.cores.outer = mc.cores.outer)
  ## Re-number sim index to be unique across batches
  offset <- (batch - 1L) * N.batch
  teststats.batch[, sim := sim + offset]
  saveRDS(list(N.batch = N.batch, J = J, theta.effect = theta.effect, teststats = teststats.batch), checkpoint.file)
  batch.results[[batch]] <- teststats.batch
  cat("Batch", batch, "complete; checkpoint saved to", checkpoint.file, "\n")
}

teststats.dt <- rbindlist(batch.results, fill = TRUE)
N.total <- length(unique(teststats.dt$sim))
cat("Total simulations:", N.total, "\n")

## Summarise by test (mirrors run_mr_simulation logic for non-null)
teststats.summary <- teststats.dt[, .(
  N = length(which(!is.na(z))),
  var.z = var(z, na.rm = TRUE),
  num.pos = sum(as.integer(pvalue < 0.001), na.rm = TRUE),
  type1.error = mean(pvalue < 0.001 & theta.sim == 0, na.rm = TRUE),
  power = mean(pvalue < 0.001 & sign(theta) == sign(theta.sim), na.rm = TRUE)
), by = test]

teststats.summary <- teststats.summary[
  test %in% c("Random effects IVW", "MR-Egger",
              "MendelianRandomization random-effects IVW (normal)",
              "MendelianRandomization random-effects IVW (t-dist)",
              "Marginal likelihood (regularized horseshoe)", "Marginal likelihood (unregularized horseshoe)")]
teststats.summary[, mse := teststats.dt[
  test %in% teststats.summary$test, round(mean((theta - theta.sim)^2), 4), by = test]$V1]
teststats.summary[, mean.var := teststats.dt[
  test %in% teststats.summary$test, round(mean(se^2), 4), by = test]$V1]

saveRDS(teststats.summary, summary.file)
print(teststats.summary[, .(test, mse, mean.var, power)])
