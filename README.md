# mr-statmeth-paper

Data and code for:

> **Contribution of incorrect statistical methods to the excess of false-positive results in Mendelian randomization analyses**
> Paul M McKeigue, Tim Old, Andrii Iakovliev, Buddhiprabha Erabadda, Helen M Colhoun, Athina Spiliopoulou

Use this repository to read or re-render the manuscript, re-run the
simulations it reports, and query the paper with an LLM agent.

## Scope of this repository

**Included:**
- The rendered manuscript (`MRstatmeth.pdf`), ready to read.
- The manuscript source (`MRstatmeth.Rmd`) and the LaTeX/bibliography
  support files it needs (`template.tex`, `mr.bib`, `ajhg.csl`).
- Every data object the manuscript reads at render time:
  - `20241018_citations_sample_40_review2.csv`: the classification of the
    40 randomly sampled published MR papers (identified by PMID) by the
    methods they used and whether they reported support for causality.
  - `MRteststats_null_J20_N1000.RDS`, `MRteststats_nonull_J20_N500.RDS`:
    summaries of the simulation study (1000 null and 500 non-null
    simulated datasets, each with 20 instruments).
  - `t1d_standarderrorsMR.csv`: standard errors of causal effect
    estimates for 27 circulating proteins on type 1 diabetes (Figure 2).
- `mrfigure.R`: the script that simulates the illustrative dataset in
  Figure 1 at render time.
- `scripts/`: the R scripts that generate the simulation summaries. Unlike
  many companion repositories, these **are re-runnable here**: the
  simulations use no restricted data, and all the packages they need are
  publicly available (see "Re-running the simulations" below).
- `review/`: notes documenting how the sampled-paper classifications for
  the random-effects IVW and MR-Egger slope tests were checked against the
  original papers.
- `skill/` and `mcp/`: a paper skill and an MCP server for querying the
  paper with an LLM agent (see "Querying the paper with an LLM agent"
  below).

**What's not included, and why:**
- The full texts and supplementary files of the sampled published papers
  are not redistributed, because they are copyrighted by their
  publishers. Each paper can be retrieved from PubMed by the PMID given in
  the CSV file.

## How to render the manuscript

Prerequisites: R (tested with R 4.1.2; see `sessionInfo.txt`), a LaTeX
distribution with `xelatex`, and `pandoc` (tested with 2.9.2.1, which
uses `pandoc-citeproc` for the bibliography).

```bash
git clone https://github.com/molepi-precmed/mr-statmeth-paper.git
cd mr-statmeth-paper
make            # installs required R packages, then renders the PDF
# or directly:
Rscript -e 'rmarkdown::render("MRstatmeth.Rmd")'
```

This regenerates `MRstatmeth.pdf` (a rendered copy is already committed,
so this step is only needed to confirm that the manuscript builds from
source). Rendering takes under a minute. It reads
the precomputed simulation summaries and does no simulation beyond the
small illustrative dataset for Figure 1.

## Re-running the simulations

```bash
make simulations
```

This installs the extra dependencies, reruns both simulation scripts and
re-renders the manuscript. The extra dependencies are:

- R packages `rstan`, `reticulate` and `MendelianRandomization` (from
  CRAN; `MendelianRandomization` needs the system library `libgmp-dev`),
  and `mrhevo` (https://github.com/molepi-precmed/mrhevo), `MRPRESSO` and
  `mr.raps` (from GitHub).
- A Python 3 virtual environment with NumPyro, created by
  `mrhevo::install_mrhevo_python()`, for the MR-Horse comparison model.
  Python must be built with `--enable-shared` (the system
  `/usr/bin/python3` on Linux usually is).

A full rerun fits several MCMC models per simulated dataset, which takes
about 2--3 minutes per dataset on one core, so the 1500 datasets take
several days unless run in parallel. On Linux, set `MR_CORES` to the
number of datasets to run in parallel (e.g. `MR_CORES=16 make
simulations`); leave it at 1 on macOS, where forked parallelism crashes.
The scripts save a checkpoint after each batch and resume from existing
checkpoints if they are interrupted. To check that the pipeline works
without doing a full rerun, run a few datasets in one batch (about 5
minutes):

```bash
MR_NBATCH=2 MR_NBATCHES=1 Rscript scripts/run_null_checkpoints.R
```

This writes `MRteststats_null_J20_N2.RDS` and leaves the shipped summary
files untouched. Each batch sets a fixed R random seed, so the simulated
datasets are reproducible; MCMC-based estimates may differ slightly
between platforms and package versions.

## Repository structure

```
MRstatmeth.pdf                   rendered manuscript
MRstatmeth.Rmd                   manuscript source
template.tex, mr.bib, ajhg.csl   LaTeX/bibliography support files
20241018_citations_sample_40_review2.csv
                                 classification of the 40 sampled papers
MRteststats_null_J20_N1000.RDS,
  MRteststats_nonull_J20_N500.RDS
                                 simulation summaries read by the Rmd
t1d_standarderrorsMR.csv         data for Figure 2
mrfigure.R                       simulates and plots the data for Figure 1
scripts/mrdebunk.R               data-generating model and all tests compared
scripts/run_null_checkpoints.R   null simulations -> MRteststats_null_J20_N1000.RDS
scripts/run_nonull_checkpoints.R non-null simulations -> MRteststats_nonull_J20_N500.RDS
review/                          checks of the sampled-paper classifications
skill/                           paper skill: text, figures and tables for LLM agents
mcp/                             MCP server bound to the data and code (mcp/USAGE.md)
Makefile                         deps / build / simulations / clean
sessionInfo.txt                  R package versions used to render
```

## Data and code availability

All the data in this repository are either simulated or extracted from
published papers. The simulations are fully reproducible from the scripts
in `scripts/`. The R package `mrhevo`, which computes the marginal
likelihood of the causal effect parameter, is available at
https://github.com/molepi-precmed/mrhevo.

## Querying the paper with an LLM agent

This repository is self-contained and small (about 1MB), so a coding
agent (e.g. Claude Code, Codex, opencode, or an AI assistant in an IDE
such as VS Code) can clone it in full and inspect the manuscript, code
and data directly -- simply clone it and point your agent at the
checkout.

Two packages for LLM agents are included, so no conversion is needed:

- `skill/`: a *paper skill* holding the full text, figures and tables of
  the manuscript. For Claude Code, install it from the repository root
  with `mkdir -p .claude/skills && cp -R skill .claude/skills/mrstatmeth-paper`.
  For other agents, point the agent at `skill/SKILL.md`.
- `mcp/`: an MCP server with tools to query the data behind the tables and
  figures, apply the tests compared in the paper to new summary
  statistics, run small simulations and render the manuscript. See
  [`mcp/USAGE.md`](mcp/USAGE.md) for installation.

They were made using the **Paper2Agent** framework, described in:

> Miao, J., Davis, J. R., Zhang, Y., Pritchard, J. K. & Zou, J. (2026).
> Reimagining research papers as interactive and reliable AI agents.
> *Nature*. https://doi.org/10.1038/s41586-026-11044-y

Paper2Agent (https://github.com/jmiao24/Paper2Agent) has two components:

- **Paper2Skill** converts the paper PDF into a *paper skill*: a folder
  containing the full text (with mathematics as LaTeX), the figures as
  images, the tables as CSV files, and a section index, which an agent
  loads to answer questions about the paper.
- **Paper2MCP** converts research code into an MCP server whose tools
  rerun the code.

To build the paper skill yourself, rather than rely on the authors' copy,
follow the steps below. This needs only the committed `MRstatmeth.pdf`;
no R or LaTeX installation is required.

### Creating the paper skill with Paper2Skill

These steps were tested with Claude Code on Linux. Paper2Agent runs as a
*skill* inside a coding-agent host that supports skills and spawning
subagents; consult Paper2Agent's README for other hosts and for anything
that has changed since this was written.

**Prerequisites:** Git, Python 3, and [`uv`](https://docs.astral.sh/uv/)
(e.g. `pip install --user uv`), which Paper2Skill's scripts use to fetch
their own Python 3.11 and PDF libraries.

**1. Clone this repository** into a new working directory:

```bash
mkdir ~/mr-statmeth && cd ~/mr-statmeth
git clone https://github.com/molepi-precmed/mr-statmeth-paper.git
```

**2. Install the Paper2Agent skill.** Either ask your agent to "install
the paper2agent skill from https://github.com/jmiao24/Paper2Agent", or
install it manually:

```bash
git clone https://github.com/jmiao24/Paper2Agent.git
mkdir -p ~/.claude/skills/paper2agent
cp -R Paper2Agent/skills/paper2agent/. ~/.claude/skills/paper2agent/
```

(For Codex, use `~/.agents/skills/paper2agent` instead.) Restart your
agent if the skill does not appear.

**3. Convert the paper.** Start your agent in `~/mr-statmeth` and
ask, for example:

> Use the paper2agent skill (Paper2Skill only) to convert
> `mr-statmeth-paper/MRstatmeth.pdf` into a paper skill named
> `mrstatmeth-paper`. Use `paper-review/` as the review directory and
> `out/mrstatmeth-paper/` as the output.

The skill extracts the 20 pages, has the agent (and parallel subagents)
review every page against the page images -- repairing mathematics,
headings and tables -- then has a fresh subagent verify the assembled
package against the PDF before a strict final check. Expect this to take
roughly 15--30 minutes. A successful run ends with verification status
`reviewed` or `reviewed_with_limitations` (the latter records
parser-only differences, such as Greek letters transcribed as LaTeX, that
were checked by eye).

**4. Make the paper skill available to your agent.** For Claude Code,
copy it into the working directory's project skills, so that it is
available only to sessions started there:

```bash
mkdir -p .claude/skills && cp -R out/mrstatmeth-paper .claude/skills/
```

**5. Ask questions.** Start a new agent session in `~/mr-statmeth`
(in Claude Code, `/skills` should list `mrstatmeth-paper`) and ask
questions, e.g. "What data-generating model was used in the
simulation study?", "How many of the sampled papers relied on the
weighted median test?", or "Under the null, how many positives at
p < 0.001 did the random-effects IVW test give?". The agent answers from
the paper skill and can also open the code and data in the
`mr-statmeth-paper/` checkout to check or extend the analyses, for
example by running a small simulation batch (see "Re-running the
simulations").

## License

The manuscript text, figures, and data objects in this repository are
licensed under CC BY 4.0; the R code in `scripts/` and `mrfigure.R` is
licensed under the MIT License -- see `LICENSE`.
