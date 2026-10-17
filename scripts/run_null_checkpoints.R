## Run null simulations in batches, saving batch results.
## To run on macOS disable mclapply outer parallelisation by setting
## mc.cores.outer to 1; mclapply produces a fork-safety crash.
## Run from the repository root: Rscript scripts/run_null_checkpoints.R
## For a quick test set MR_NBATCH and MR_NBATCHES, e.g. MR_NBATCH=2 MR_NBATCHES=1
## On Linux set MR_CORES to run simulated datasets in parallel (leave at 1 on macOS)

.sourced_by_run_null <- TRUE
source("scripts/mrdebunk.R")

mc.cores.outer <- as.integer(Sys.getenv("MR_CORES", "1"))
N.batch <- as.integer(Sys.getenv("MR_NBATCH", "100"))
N.batches <- as.integer(Sys.getenv("MR_NBATCHES", "10"))
J <- 20L
summary.file <- sprintf("MRteststats_null_J%d_N%d.RDS", J, N.batch * N.batches)

batch.results <- vector("list", N.batches)

for (batch in seq_len(N.batches)) {
  checkpoint.file <- sprintf("MRteststats_null_J%d_batch%02d.RDS", J, batch)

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
    cat("\n===== Batch", batch, "of", N.batches, "already complete; loading", checkpoint.file, "=====\n")
    batch.results[[batch]] <- checkpoint$teststats
    next
  }

  cat("\n===== Batch", batch, "of", N.batches, "=====\n")
  set.seed(batch * 100L)
  teststats.batch <- run_mr_tests(rep(0, N.batch),
    use_delta = use.delta, fraction_pleio = fraction_pleio,
    slab_scale = slab_scale, slab_df = slab_df, priorsd_theta = priorsd_theta,
    J = J, mc.cores.outer = mc.cores.outer)
  ## Re-number sim index to be unique across batches
  offset <- (batch - 1L) * N.batch
  teststats.batch[, sim := sim + offset]
  saveRDS(list(N.batch = N.batch, J = J, teststats = teststats.batch), checkpoint.file)
  batch.results[[batch]] <- teststats.batch
  cat("Batch", batch, "complete; checkpoint saved to", checkpoint.file, "\n")
}

teststats.dt <- rbindlist(batch.results, fill = TRUE)
N.total <- length(unique(teststats.dt$sim))
cat("Total simulations:", N.total, "\n")

## Summarise by test (mirrors run_mr_simulation logic for null)
teststats.summary <- teststats.dt[, .(
  N = length(which(!is.na(z))),
  var.z = var(z, na.rm = TRUE),
  num.pos = sum(as.integer(pvalue < 0.001), na.rm = TRUE),
  type1.error = mean(pvalue < 0.001 & theta.sim == 0, na.rm = TRUE),
  power = mean(pvalue < 0.001 & sign(theta) == sign(theta.sim), na.rm = TRUE)
), by = test]

outlier_summary <- teststats.dt[, .(mean.outliers = mean(numoutliers, na.rm = TRUE)), by = test]
teststats.summary[outlier_summary, on = "test", mean.outliers := i.mean.outliers]
teststats.summary[, ratio.obsexp.pos := round(num.pos / (N.total * 0.001), 1)]

saveRDS(teststats.summary, summary.file)
print(teststats.summary[, !c("power")])
