## Dispatcher called by mrstatmeth_tools.py. Every operation uses the
## repository's own code: chunks of MRstatmeth.Rmd, or functions in
## scripts/mrdebunk.R. Results are written as JSON to a file, because R
## packages and user profiles may print to stdout.
##
## Usage (from the repository root): Rscript mrstatmeth_tools.R <input.json> <output.json>

suppressMessages({
    library(jsonlite)
    library(data.table)
})

#' Extract the code of a named chunk from the manuscript source.
#' @param label Chunk label.
#' @returns Expression vector.
rmd_chunk <- function(label) {
    rmd <- readLines("MRstatmeth.Rmd", warn = FALSE)
    start <- grep(paste0("^```\\{r ", label, "[ ,}]"), rmd)
    stopifnot(length(start) == 1)
    end <- grep("^```[[:space:]]*$", rmd)
    end <- min(end[end > start])
    parse(text = rmd[(start + 1):(end - 1)])
}

#' Evaluate manuscript chunks up to, but not including, the kable() call.
#' @param labels Chunk labels, evaluated in order.
#' @returns Environment holding the objects created by the chunks.
eval_chunks <- function(labels) {
    env <- new.env(parent = globalenv())
    for (label in labels) {
        for (expr in as.list(rmd_chunk(label))) {
            if ("kable" %in% all.names(expr)) break
            suppressWarnings(suppressMessages(eval(expr, env)))
        }
    }
    env
}

#' Load the simulation code without triggering its demonstration run.
source_mrdebunk <- function() {
    ## checked here because mrdebunk.R would otherwise install mrhevo itself
    pkgs <- c("mrhevo", "MRPRESSO", "MendelianRandomization", "mr.raps",
              "matrixStats", "ggrepel", "reticulate")
    missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing) > 0) {
        stop("R packages not installed: ", paste(missing, collapse = ", "),
             ". Run 'make deps-sim' in the repository root.")
    }
    assign(".sourced_by_run_null", TRUE, envir = globalenv())
    suppressWarnings(suppressMessages(
        source("scripts/mrdebunk.R", local = globalenv())))
}

op_sampled_papers <- function(input) {
    env <- eval_chunks(c("setup", "publications"))
    counts <- mget(grep("^num\\.", ls(env), value = TRUE), envir = env)
    cols <- c("PMID", "review1_Title", "Publication.Year", "N_Unlinked_Inst",
              "p_Threshold", "Supports_Causality", "IVW_Fixed", "IVW_Rand",
              "Weighted_Med", "Mode_Based", "MR-PRESSO_OutliersCorrected",
              "MR-PRESSO_Raw", "MR-PRESSO_Global", "MR-RAPS", "MR_Egger_slope",
              "MR_Egger_intercept")
    rows <- env$papers[, ..cols]
    setnames(rows, "review1_Title", "Title")
    if (!is.null(input$pmid)) rows <- rows[PMID == input$pmid]
    if (!is.null(input$method)) rows <- rows[!is.na(get(input$method))]
    if (!is.null(input$pmid) && nrow(rows) == 0) {
        stop("No paper in Table 1 matches PubMed ID ", input$pmid,
             if (!is.null(input$method)) paste(" and method", input$method))
    }
    list(n = nrow(rows), rows = rows, manuscript_counts = counts)
}

op_simulation_results <- function(input) {
    if (input$all_tests) {
        f <- c(null = "MRteststats_null_J20_N1000.RDS",
               non_null = "MRteststats_nonull_J20_N500.RDS")[[input$effect]]
        rows <- as.data.table(readRDS(f))
        ## zero by construction: power under the null, Type 1 error under the alternative
        rows[, (if (input$effect == "null") "power" else "type1.error") := NULL]
        return(list(rows = rows))
    }
    if (input$effect == "null") {
        env <- eval_chunks(c("setup", "simulations_null"))
        rows <- env$teststats_null[, .(test, N, var.z, num.pos, ratio.obsexp.pos)]
    } else {
        env <- eval_chunks(c("setup", "simulations_nonnull"))
        rows <- env$teststats_nonnull[, .(test, N, mse, mean.var, power)]
    }
    list(rows = rows)
}

op_protein_standard_errors <- function(input) {
    rows <- fread("t1d_standarderrorsMR.csv")
    ## minus signs in the estimates are stored as "+AC0-" (UTF-7 encoding)
    est <- c("Estimate.Scot", "Estimate.UKBB")
    rows[, (est) := lapply(.SD, function(x) as.numeric(sub("+AC0-", "-", x, fixed = TRUE))),
         .SDcols = est]
    if (!is.null(input$gene)) rows <- rows[Gene == input$gene]
    list(n = nrow(rows), rows = rows)
}

op_run_mr_tests <- function(input) {
    source_mrdebunk()
    alpha_hat <- as.numeric(input$alpha_hat)
    gamma_hat <- as.numeric(input$gamma_hat)
    se.alpha_hat <- as.numeric(input$se_alpha_hat)
    se.gamma_hat <- as.numeric(input$se_gamma_hat)
    J <- length(alpha_hat)
    failed <- list()
    ## orient instruments so that alpha_hat > 0, as in simulate_mr_datasets()
    alphahat_sign <- sign(alpha_hat)
    alpha_hat <- alphahat_sign * alpha_hat
    gamma_hat <- alphahat_sign * gamma_hat

    if (input$include_marginal_likelihood) {
        ## Run run_mr_tests() unmodified on one dataset, substituting the user's
        ## data for the output of simulate_mr_datasets(). theta.sim = 0 selects
        ## the full set of tests; it is not used in any estimate.
        assign("simulate_mr_datasets", function(...) {
            list(alpha_hat = matrix(alpha_hat, nrow = 1),
                 gamma_hat = matrix(gamma_hat, nrow = 1),
                 se.alpha_hat = matrix(se.alpha_hat, nrow = 1),
                 se.gamma_hat = matrix(se.gamma_hat, nrow = 1))
        }, envir = globalenv())
        stats <- run_mr_tests(0, use_delta = use.delta,
                              fraction_pleio = input$fraction_pleio,
                              slab_scale = input$slab_scale, slab_df = input$slab_df,
                              priorsd_theta = priorsd_theta, J = J, mc.cores.outer = 1L)
    } else {
        ## The same test functions in the same order and with the same seed as
        ## run_one_sim() in run_mr_tests(), omitting those that need MCMC.
        theta_IV <- gamma_hat / alpha_hat +
            mean.ratio.delta(alpha_hat, se.alpha_hat, gamma_hat)
        se.theta_IV <- sqrt((se.gamma_hat / alpha_hat)^2 +
                            var.ratio.delta(alpha_hat, se.alpha_hat, gamma_hat))
        mr.df <- data.frame(beta.exposure = alpha_hat, beta.outcome = gamma_hat,
                            se.exposure = se.alpha_hat, se.outcome = se.gamma_hat)
        ## report a test that fails on unusual data without losing the others
        try_test <- function(name, expr) {
            tryCatch(expr, error = function(e) {
                failed[[name]] <<- conditionMessage(e)
                NULL
            })
        }
        set.seed(1001L)
        presso <- try_test("MR-PRESSO", MRPRESSO::mr_presso(
            BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
            SdOutcome = "se.outcome", SdExposure = "se.exposure",
            OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
            data = mr.df, NbDistribution = 2000, SignifThreshold = 1E-3))
        args <- list(1L, alpha_hat, gamma_hat, se.alpha_hat, se.gamma_hat, 0)
        stats <- rbind(
            test_ivw(1L, theta_IV, se.theta_IV, 0, J),
            try_test("MendelianRandomization IVW", do.call(test_ivw_mendelianrandomization, args)),
            try_test("MR-Egger", do.call(test_mr_egger, args)),
            if (!is.null(presso)) {
                try_test("MR-PRESSO", extract_mrpresso(1L, presso, 0, null = TRUE))
            },
            try_test("Weighted median Bowden (2016)",
                     test_wm_bowden(1L, theta_IV, se.theta_IV, alpha_hat, gamma_hat,
                                    se.alpha_hat, se.gamma_hat, 0, use_delta = TRUE)),
            try_test("MendelianRandomization weighted median",
                     do.call(test_wm_mendelianrandomization, args)),
            try_test("Weighted mode Hartwig (2017)", do.call(test_mbe, args)),
            try_test("MendelianRandomization weighted mode",
                     do.call(test_mbe_mendelianrandomization, args)),
            try_test("MR-RAPS", do.call(test_mr_raps, args)),
            fill = TRUE)
        if (!"pvalue" %in% names(stats)) stats[, pvalue := NA_real_]
        stats[, z := theta / se]
        stats[is.na(pvalue), pvalue := 2 * pnorm(-abs(z))]
        stats[test == "Random effects IVW (t)", pvalue := 2 * pt(-abs(z), df = J - 1L)]
    }
    result <- list(n_instruments = J, rows = stats[, .(test, theta, se, z, pvalue)])
    if (length(failed) > 0) result$failed_tests <- failed
    result
}

op_run_simulation <- function(input) {
    source_mrdebunk()
    N <- input$n_datasets
    set.seed(input$seed)
    theta.sim <- if (input$effect == "null") {
        rep(0, N)
    } else {
        0.25 * sample(c(-1, 1), size = N, replace = TRUE)
    }
    stats <- run_mr_tests(theta.sim, use_delta = use.delta,
                          fraction_pleio = input$fraction_pleio,
                          slab_scale = input$slab_scale, slab_df = input$slab_df,
                          priorsd_theta = priorsd_theta, J = input$n_instruments,
                          mc.cores.outer = input$cores)
    list(rows = stats[, .(sim, test, theta.sim, theta, se, z, pvalue)])
}

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
input <- fromJSON(args[1])
result <- switch(input$operation,
                 sampled_papers = op_sampled_papers(input),
                 simulation_results = op_simulation_results(input),
                 protein_standard_errors = op_protein_standard_errors(input),
                 run_mr_tests = op_run_mr_tests(input),
                 run_simulation = op_run_simulation(input),
                 stop("Unknown operation: ", input$operation))
write_json(result, args[2], dataframe = "rows", auto_unbox = TRUE,
           na = "null", digits = NA)
