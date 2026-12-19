# Classification, Capability, and Schur Multipliers of a Class of Nilpotent Lie Algebras

Computational companion to the paper by **Farangis Johari and Peyman Niroomand**. This repository contains the GAP code, Jupyter notebooks, exact finite-field computations, quotient witnesses, and data underlying Section 6 and Appendix A.

## Repository layout

| Path | Contents |
|---|---|
| [notebooks/](notebooks/) | Runnable notebook and recorded executed notebook |
| [src/gap_library.g](src/gap_library.g) | Shared GAP routines used by every job |
| [results/latest/](results/latest/) | CSV tables, comparison results, and run summary |
| [results/LieClass_runs_results.zip](results/LieClass_runs_results.zip) | Public copy of the complete scientific run archive |
| [docs/PAPER_MAPPING.md](docs/PAPER_MAPPING.md) | Mapping from paper tables to data and jobs |
| [docs/ARCHIVE_VERIFICATION.md](docs/ARCHIVE_VERIFICATION.md) | Provenance, archival changes, and verification |
| [scripts/verify_results.py](scripts/verify_results.py) | Offline checks of the archived results and explicit isomorphism matrices |

## Requirements

The recorded environment used GAP **4.16.1**, LieAlgDB **2.3.1**, Sophus **1.27**, and Python **3.12.12**. The GAP packages must be installed in the same GAP distribution. In GAP, verify that `LoadPackage("liealgdb");` and `LoadPackage("sophus");` each return `true`.

Install the notebook interface with:

```sh
python -m pip install -r requirements.txt
jupyter lab
```

## Reproduction

1. Open [the runnable notebook](notebooks/LieClass_Unified_Sophus69_EN.ipynb). The GAP executable is detected automatically, or can be specified in the settings cell.
2. Run the default `smoke` profile first; use `DRY_RUN = True` to inspect the job plan without GAP.
3. Set `RUN = "paper"` for the full computation and restart the kernel before running all cells. The full recorded run took approximately 33.4 hours with one worker. Results are written to `LieClass_runs/` relative to the notebook working directory.
4. The final cell checks the computed tables against the paper. Jobs can be resumed when the command, package versions, configuration and source hashes match.

The notebook writes the common GAP library and job-specific headers; the standalone source is supplied for inspection. Job signatures in the archived run refer to the original execution environment, so a fresh installation may generate different signatures and rerun jobs.

## Recorded results

| Stage | Validated jobs | Records |
|---|---:|---:|
| Constructed models | 40 | 2,260 |
| Quotient witnesses | 65 | 1,390 |
| Catalogue | 29 | 177 |
| Higher epicenters (two methods) | 58 | 561 |
| Total jobs | 192 | |

All 561 paired higher epicenter records agree, and all 108 dimension-eight matches have explicit bracket-preserving isomorphism matrices. The catalogue census covers dimensions four through six over the prime fields of orders 2, 3, 5 and 7, and dimension eight over the field of order 2, subject to the paper's class and derived-dimension conditions. The 23 additional Sophus catalogue identifications are separate from the higher epicenter comparisons. Selected constructed examples in larger dimensions do not constitute an exhaustive census.

To validate the supplied archive and results without running GAP:

```sh
python scripts/verify_results.py
```

Finite computations support the mathematical results within the tested scope; they do not replace arbitrary-field proofs.

## Citation and access

Please cite the accompanying paper and the authors listed in [CITATION.cff](CITATION.cff) when referring to this computational material.

No reuse license has been specified for this repository.
