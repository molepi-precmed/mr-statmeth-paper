# MCP server for mr-statmeth-paper

A [Model Context Protocol](https://modelcontextprotocol.io) server that lets an LLM agent query the data behind the manuscript and run its code. It was built with the [Paper2Agent](https://github.com/jmiao24/Paper2Agent) skill and works directly on this repository checkout. It never writes to the checkout.

For questions about the text, figures and tables, use the paper skill in `skill/`.

## Tools

| Tool | What it does | Time |
| --- | --- | --- |
| `query_sampled_papers(pmid, method)` | Classification of the sampled published papers (Table 1), and the counts calculated for the text | seconds |
| `get_simulation_results(effect, all_tests)` | Simulation results: `"null"` for Table 2, `"non_null"` for Table 3. `all_tests=true` adds tests not shown in the tables | seconds |
| `get_protein_standard_errors(gene)` | Data plotted in Figure 2 | seconds |
| `run_mr_tests(alpha_hat, se_alpha_hat, gamma_hat, se_gamma_hat, ...)` | Applies the tests compared in the paper to your own summary statistics | about a minute for 10 instruments and 4 minutes for 60; a few minutes more with `include_marginal_likelihood=true` |
| `run_simulation(effect, n_datasets, seed, ...)` | Simulates up to 20 datasets as in the paper and runs the tests on each | several minutes per dataset |
| `render_manuscript()` | Renders the PDF from source in a temporary directory | about a minute |

Every tool runs the repository's own code: chunks of `MRstatmeth.Rmd`, or functions in `scripts/mrdebunk.R`.

The server does not rerun the full simulation study, which takes days on one core. Use `make simulations` for that.

## Prerequisites

- Python 3.11 or later.
- R, with `Rscript` on the PATH. To use another R installation, set `MR_RSCRIPT` to its `Rscript`.
- For the first three tools and `render_manuscript`: `make deps`, and the R package `jsonlite`. `render_manuscript` also needs LaTeX with `xelatex`, and `pandoc`.
- For `run_mr_tests` and `run_simulation`: `make deps-sim`.

## Installation

From the repository root:

```bash
python3.11 -m venv mcp/.venv
mcp/.venv/bin/pip install -r mcp/src/requirements.txt
```

Then register the server with your agent. For Claude Code, from the repository root:

```bash
claude mcp add mr-statmeth-paper -- "$PWD/mcp/.venv/bin/python" "$PWD/mcp/src/mrstatmeth_mcp.py"
```

For other clients, configure a stdio server with the same command and argument, as absolute paths.

`run_simulation` runs one dataset at a time. On Linux, set the environment variable `MR_CORES` for the server to run several at once. Leave it unset on macOS, where forked parallelism crashes. Some clients limit how long a tool call may take; raise the limit for the slow tools.

## Reading the results

- Tests are named as in the code. "Weighted median Bowden (2016)" and similar names are the implementations reported in the paper, with delta-method correction; names starting "MendelianRandomization" are that package's own implementations. "MR-Egger" also uses that package, without delta-method correction.
- In `query_sampled_papers`, `true` means a method was used and gave at least one positive result, `false` that it was used and gave null results, and `null` that it was not used. `MR-PRESSO_Global` and `MR_Egger_intercept` test for pleiotropy, not causality, and are not shown in Table 1.
- `run_mr_tests` and `run_simulation` use fixed random seeds. MCMC results vary by Monte Carlo error between platforms, package versions and even rounding of the inputs.
- "Weighted mode with SE from posterior predictive distribution" has a very unstable standard error: in two runs on the same dataset it was 288 and 33. Do not rely on it.
- A few simulated datasets are too few to estimate error rates. Use `get_simulation_results` for those.
