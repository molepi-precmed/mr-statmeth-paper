# Paper navigation

Use exact headings to locate current line numbers. Read relevant passages, not both complete documents. This index locates evidence; it does not summarize findings.

## Main paper — [paper.md](paper.md)

| Exact heading | Look here for |
| --- | --- |
| Abstract | Summary of aims, methods, sample of published papers and simulation findings |
| Querying the paper and data files with an LLM agent | Repository location and the MCP server in the mcp folder |
| Introduction | Background on 2-sample MR, the excess of positive findings, and the questions addressed |
| Statistical model for 2-sample Mendelian randomization | Notation and model for instrument-exposure, direct and instrument-outcome effects |
| Inference of the causal effect | Marginal likelihood approach with a horseshoe prior on direct effects |
| Statistical power of a 2SMR study design | Number of instruments required; sign-test argument |
| Sampling of methods used in published papers | How the random sample of published MR papers was drawn and coded |
| Statistical properties of widely-used methods. | Critique of IVW (fixed/random), weighted median/mode, MR-Egger, MR-PRESSO, MR-RAPS |
| Simulation study | Simulation design, data-generating model and results for type 1 error, power and MSE |
| Discussion | Interpretation of the review and simulation results |
| Why causal inference should be based on the likelihood function | Argument for likelihood-based inference over estimators |
| Other explanations for coupling of instrument-exposure and instrument-outcome effects | Alternative explanations for apparent causal signals |
| Revised guidelines for MR analysis | Recommended practice for MR analyses |
| Data and code availability | Where the code, simulations and mrhevo package are available |
| Acknowledgements | Funding and support |
| References | Numbered reference list (1-48) |
| Figures | Figure 1 (simulated coefficient scatter plot) and Figure 2 (standard errors vs number of pQTLs) with captions |
| Tables | Table 1 (methods and results in 38 sampled papers), Table 2 (null simulations), Table 3 (non-null simulations), with footnotes |
| Conversion notes | How the PDF was converted, including table header flattening |

For long sections, search a narrower subsection or prompt. Headings inside fenced quotations are source content, not document section boundaries.

## Supplementary information — [supplement.md](supplement.md)

| Exact heading | Look here for |
| --- | --- |
| Document beginning | Source text or supplied-material notes |

For long sections, search a narrower subsection or prompt. Headings inside fenced quotations are source content, not document section boundaries.

## Assets

Figure and table captions in the documents link to the files below. Open only the needed image; for a table, read its header and relevant rows first.

- `assets/figure/`: main figures (JPEG).
- `assets/supp_figs/`: supplementary and extended-data figures (JPEG).
- `assets/table/`: main tables (CSV, or JPEG when transcription is unreliable).
- `assets/supp_table/`: supplementary tables (CSV, or JPEG fallback).

Asset paths are relative to the skill root. CSVs retain internal blank rows; captions and merged headers may also occupy rows. Consult the document notes before treating every row as data.
