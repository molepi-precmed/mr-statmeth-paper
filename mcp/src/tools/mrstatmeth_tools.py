"""MCP tools bound to the code and data of the mr-statmeth-paper repository.

The statistical work is done by the repository's own R code, called through
mrstatmeth_tools.R. Nothing is written to the repository checkout.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Literal

from fastmcp import FastMCP
from fastmcp.exceptions import ToolError

# <repository>/mcp/src/tools/mrstatmeth_tools.py
REPO_DIR = Path(__file__).resolve().parents[3]
R_DISPATCHER = Path(__file__).resolve().with_suffix(".R")
RSCRIPT = os.environ.get("MR_RSCRIPT", "Rscript")

# Files read when the manuscript is rendered
RENDER_FILES = (
    "MRstatmeth.Rmd",
    "template.tex",
    "mr.bib",
    "ajhg.csl",
    "mrfigure.R",
    "20241018_citations_sample_40_review2.csv",
    "MRteststats_null_J20_N1000.RDS",
    "MRteststats_nonull_J20_N500.RDS",
    "t1d_standarderrorsMR.csv",
)

Method = Literal[
    "IVW_Fixed",
    "IVW_Rand",
    "Weighted_Med",
    "Mode_Based",
    "MR-PRESSO_OutliersCorrected",
    "MR-PRESSO_Raw",
    "MR-PRESSO_Global",
    "MR-RAPS",
    "MR_Egger_slope",
    "MR_Egger_intercept",
]
Effect = Literal["null", "non_null"]

mcp = FastMCP("mr-statmeth-paper")


def _rscript(args: list[str], cwd: Path, timeout: int) -> None:
    """Run Rscript, raising ToolError with the end of its output on failure."""
    try:
        proc = subprocess.run(
            [RSCRIPT, *args],
            cwd=cwd,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
            timeout=timeout,
        )
    except FileNotFoundError as exc:
        raise ToolError(f"Rscript not found: {RSCRIPT}") from exc
    except subprocess.TimeoutExpired as exc:
        raise ToolError(f"R did not finish within {timeout} seconds") from exc
    if proc.returncode != 0:
        raise ToolError("R failed:\n" + "\n".join(proc.stdout.splitlines()[-30:]))


def _call_r(operation: str, timeout: int = 120, **params: Any) -> dict[str, Any]:
    params = {k: v for k, v in params.items() if v is not None}
    with tempfile.TemporaryDirectory(prefix="mrstatmeth_") as tmp:
        infile, outfile = Path(tmp, "input.json"), Path(tmp, "output.json")
        infile.write_text(json.dumps({"operation": operation, **params}))
        _rscript([str(R_DISPATCHER), str(infile), str(outfile)], REPO_DIR, timeout)
        return json.loads(outfile.read_text())


def _check_priors(fraction_pleio: float, slab_scale: float, slab_df: float) -> None:
    if not 0.01 <= fraction_pleio <= 0.99:
        raise ToolError("fraction_pleio must be between 0.01 and 0.99")
    if not (slab_scale > 0 and slab_df > 0):
        raise ToolError("slab_scale and slab_df must be positive")


@mcp.tool()
def query_sampled_papers(
    pmid: int | None = None, method: Method | None = None
) -> dict[str, Any]:
    """Look up the sampled published 2-sample MR papers classified in Table 1.

    Returns the 38 papers in Table 1, or only the one with this PubMed ID, or only
    those that used the given method. For each method, true means it was used and
    gave at least one positive result, false that it was used and gave null results,
    and null that it was not used. MR-PRESSO_Global and MR_Egger_intercept are tests
    for pleiotropy, not causality, and are not shown in Table 1: for these, true
    means evidence of pleiotropy. `manuscript_counts` holds the counts calculated for
    the manuscript text, which cover only papers reporting support for causality:
    num.used.<method> is the number that used a method, and num.true.<method> the
    number in which it gave a positive result.
    """
    return _call_r("sampled_papers", pmid=pmid, method=method)


@mcp.tool()
def get_simulation_results(effect: Effect, all_tests: bool = False) -> dict[str, Any]:
    """Get the manuscript's simulation results: "null" for Table 2, "non_null" for Table 3.

    By default returns the tests in the table. With all_tests=true returns every test
    in the stored summaries: for "null" this adds MendelianRandomization package
    implementations and the weighted median and mode with standard errors from the
    posterior predictive distribution, and for "non_null" the package's random-effects
    IVW tests. num.pos is the number of tests with p < 0.001, power the proportion with
    p < 0.001 and the correct sign, var.z the variance of the test statistic,
    ratio.obsexp.pos the ratio of observed to nominal Type 1 error rate, mse the mean
    squared error, and mean.var the mean squared standard error.
    """
    return _call_r("simulation_results", effect=effect, all_tests=all_tests)


@mcp.tool()
def get_protein_standard_errors(gene: str | None = None) -> dict[str, Any]:
    """Get the data plotted in Figure 2, optionally for one gene symbol.

    Number of instruments, causal effect estimate and standard error for 27
    circulating proteins on type 1 diabetes, in a Scottish case-control study
    (.Scot) and UK Biobank (.UKBB).
    """
    result = _call_r("protein_standard_errors", gene=gene)
    if gene is not None and result["n"] == 0:
        raise ToolError(f"{gene} is not one of the 27 proteins in Figure 2")
    return result


@mcp.tool()
def run_mr_tests(
    alpha_hat: list[float],
    se_alpha_hat: list[float],
    gamma_hat: list[float],
    se_gamma_hat: list[float],
    include_marginal_likelihood: bool = False,
    fraction_pleio: float = 0.4,
    slab_scale: float = 0.05,
    slab_df: float = 4,
) -> dict[str, Any]:
    """Apply the MR tests compared in the paper to your own summary statistics.

    alpha_hat and gamma_hat are the estimated effects of each unlinked instrument on
    the exposure and the outcome. The estimator-based tests (IVW, MR-Egger,
    weighted median and mode, MR-PRESSO, MR-RAPS) take about a minute for 10
    instruments and 4 minutes for 60. include_marginal_likelihood=true adds, by MCMC, a
    few minutes for the two marginal likelihood tests and for the weighted median and
    mode with standard errors from the posterior predictive distribution. Of the
    marginal likelihood tests, only the regularized horseshoe uses fraction_pleio (prior
    guess of the fraction of instruments with direct effects), slab_scale and slab_df
    (prior on the size of direct effects). "MR-PRESSO outlier-corrected" is null if no
    outliers were found. Tests that could not be calculated are listed in
    `failed_tests`. The paper shows that several of these tests do not
    control the Type 1 error rate: see get_simulation_results("null").
    """
    vectors = (alpha_hat, se_alpha_hat, gamma_hat, se_gamma_hat)
    if len({len(v) for v in vectors}) != 1:
        raise ToolError("The four coefficient vectors must have the same length")
    if len(alpha_hat) < 4:
        raise ToolError("At least 4 instruments are required (by MR-PRESSO)")
    if not all(math.isfinite(x) for v in vectors for x in v):
        raise ToolError("Coefficients and standard errors must be finite")
    if min(se_alpha_hat) <= 0 or min(se_gamma_hat) <= 0:
        raise ToolError("Standard errors must be positive")
    if 0 in alpha_hat:
        raise ToolError("alpha_hat must be nonzero: ratio estimates divide by it")
    _check_priors(fraction_pleio, slab_scale, slab_df)
    return _call_r(
        "run_mr_tests",
        timeout=1200 + 20 * len(alpha_hat),
        alpha_hat=alpha_hat,
        se_alpha_hat=se_alpha_hat,
        gamma_hat=gamma_hat,
        se_gamma_hat=se_gamma_hat,
        include_marginal_likelihood=include_marginal_likelihood,
        fraction_pleio=fraction_pleio,
        slab_scale=slab_scale,
        slab_df=slab_df,
    )


@mcp.tool()
def run_simulation(
    effect: Effect,
    n_datasets: int = 2,
    seed: int = 100,
    n_instruments: int = 20,
    fraction_pleio: float = 0.4,
    slab_scale: float = 0.05,
    slab_df: float = 4,
) -> dict[str, Any]:
    """Simulate a few datasets as in the paper and run the tests on each.

    "null" sets the causal effect to 0 and runs all the tests; "non_null" sets it to
    +/-0.25 and runs the IVW, MR-Egger and marginal likelihood tests. The defaults are
    the paper's settings. fraction_pleio, slab_scale and slab_df set both the simulated
    distribution of direct effects and the prior of the regularized horseshoe.
    Returns one row per dataset and test. Takes up to a few minutes per dataset, so
    n_datasets is limited to 20: too few to estimate error rates, for which use
    get_simulation_results or `make simulations`. Datasets run one at a time unless
    the server's environment sets MR_CORES.
    """
    if not 1 <= n_datasets <= 20:
        raise ToolError("n_datasets must be between 1 and 20")
    if not 4 <= n_instruments <= 200:
        raise ToolError("n_instruments must be between 4 and 200")
    _check_priors(fraction_pleio, slab_scale, slab_df)
    return _call_r(
        "run_simulation",
        timeout=(1200 + 20 * n_instruments) * n_datasets,
        effect=effect,
        n_datasets=n_datasets,
        seed=seed,
        n_instruments=n_instruments,
        fraction_pleio=fraction_pleio,
        slab_scale=slab_scale,
        slab_df=slab_df,
        cores=int(os.environ.get("MR_CORES", "1")),
    )


@mcp.tool()
def render_manuscript() -> dict[str, Any]:
    """Render the manuscript PDF from source in a temporary directory.

    Takes about a minute and needs LaTeX with xelatex. Returns the path of the new
    PDF; the copy in the repository is not changed.
    """
    workdir = Path(tempfile.mkdtemp(prefix="mrstatmeth_render_"))
    for name in RENDER_FILES:
        shutil.copy2(REPO_DIR / name, workdir / name)
    _rscript(["-e", 'rmarkdown::render("MRstatmeth.Rmd")'], workdir, 600)
    pdf = workdir / "MRstatmeth.pdf"
    if not pdf.exists():
        raise ToolError("R finished but did not produce MRstatmeth.pdf")
    return {"pdf_path": str(pdf), "artifacts": [{"path": str(pdf)}]}
