# Makefile for mr-statmeth-paper
# Usage:
#   make              -> deps + build
#   make deps         -> install the R packages needed to render
#   make build        -> render MRstatmeth.Rmd to PDF from the precomputed results
#   make deps-sim     -> install the additional R/Python packages needed to rerun simulations
#   make simulations  -> rerun the null and non-null simulations, then re-render
#   make clean        -> remove intermediate LaTeX output and simulation checkpoints
#                        (keeps the committed MRstatmeth.pdf)

RSCRIPT    := Rscript --vanilla
MANUSCRIPT := MRstatmeth.Rmd
OUTPUT_PDF := MRstatmeth.pdf
REPOS      := https://cloud.r-project.org

.PHONY: all deps build deps-sim simulations clean

all: deps build

deps:
	@echo ">>> Installing R packages needed to render..."
	$(RSCRIPT) -e "pkgs <- c('rmarkdown','rticles','knitr','kableExtra','data.table','ggplot2','car','matrixStats','ggrepel'); to_install <- setdiff(pkgs, rownames(installed.packages())); if (length(to_install)) install.packages(to_install, repos = '$(REPOS)')"

build:
	@echo ">>> Rendering manuscript..."
	$(RSCRIPT) -e "rmarkdown::render('$(MANUSCRIPT)')"
	@echo ">>> Output: $(OUTPUT_PDF)"

deps-sim: deps
	@echo ">>> Installing R packages needed to rerun simulations..."
	$(RSCRIPT) -e "pkgs <- c('remotes','rstan','reticulate','MendelianRandomization'); to_install <- setdiff(pkgs, rownames(installed.packages())); if (length(to_install)) install.packages(to_install, repos = '$(REPOS)')"
	$(RSCRIPT) -e "gh <- c(mrhevo = 'molepi-precmed/mrhevo', MRPRESSO = 'rondolab/MR-PRESSO', mr.raps = 'qingyuanzhao/mr.raps'); for (p in names(gh)) if (!requireNamespace(p, quietly = TRUE)) remotes::install_github(gh[[p]])"
	@echo ">>> Setting up the NumPyro virtual environment used by mrhevo..."
	$(RSCRIPT) -e "mrhevo::install_mrhevo_python()"

simulations: deps-sim
	@echo ">>> Running null simulations (resumes from checkpoints if present)..."
	$(RSCRIPT) scripts/run_null_checkpoints.R
	@echo ">>> Running non-null simulations (resumes from checkpoints if present)..."
	$(RSCRIPT) scripts/run_nonull_checkpoints.R
	$(MAKE) build

clean:
	@echo ">>> Cleaning rendered output and simulation checkpoints..."
	rm -f MRstatmeth.tex MRstatmeth.log MRstatmeth.aux \
	      MRstatmeth.out MRstatmeth.knit.md MRstatmeth.loc MRstatmeth.soc
	rm -rf MRstatmeth_files
	rm -f MRteststats_*_batch*.RDS
