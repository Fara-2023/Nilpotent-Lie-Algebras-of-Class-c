# Mapping to the current manuscript

All tables use the recorded unified **paper** run (the union of smoke, standard, large and dimension8 profiles, with duplicate jobs removed). Source: `src/gap_library.g` (SHA-256 `20ef9c8323beda1b47a43c7998395f4522b51ba9e809d5641e3501711fb2ee60`). Driver: `notebooks/LieClass_Unified_Sophus69_EN.ipynb`; the executed copy is in the same directory. The versioned environment is GAP 4.16.1, LieAlgDB 2.3.1, Sophus 1.27. Recorded settings: `results/run_settings.json`; environment: `results/environment.json`.

| Paper | Stage / scope | Records in results/latest |
|---|---|---|
| Table 1; Theorems 1.1, 1.2, 1.8 | models, selected standard and nonstandard factors | models.csv, series.csv, factors.csv, counts.csv |
| Table 2 | census, 29 field/dimension/class combinations | catalogue.csv, catalogue_invariants.csv, catalogue_scan.csv |
| Table 3 | census, dimensions 4–6, primes 2, 3, 5, 7; higher levels 1–5 | catalogue_matches.csv, catalogue_invariants.csv, catalogue_factors.csv, higher_epicenters.csv, isomorphism_methods.csv |
| Table 4 | census, dimension 8 over F2, class 3–7; higher levels 1–2 | catalogue_matches.csv, catalogue_invariants.csv, catalogue_factors.csv, MAP8.csv, visit_p2_n8.csv, higher_epicenters.csv |
| Table 5 | higher, sparse and direct Sophus covers | higher_epicenters.csv, higher_direct_sophus.csv, higher_direct_vs_sparse.csv, ordinary_higher_crosscheck.csv |
| Table 6 | all four stages, 192 validated jobs | status.csv, summary.json |
| Theorem 1.6 (selected constructed witnesses) | witness | witnesses.csv |

The public copy of the recorded `results/LieClass_runs_results.zip` contains `LieClass_runs/units/<source_unit>/configuration.json`, `program.g`, `result.log`, and `validated.json` for each exact job. Most CSV rows contain `source_unit`; join aggregate rows to the corresponding field, class and dimension or use `status.csv` to locate the units. `results/SHA256SUMS.txt` records the public archive checksums. The two higher-cover methods and the explicit dimension-eight matrix certificates have separate records.

The current census uses LieAlgDB names through dimension six; 23 matched members were additionally checked by Sophus (F2 through dimension six and F3 through dimension five). The executed notebook retains the recorded measurements and identifies historical reference counts. The runnable notebook and paper use the current unified run totals. No exhaustive dimension-seven or dimension-nine target census is claimed. Finite checks do not prove the arbitrary-field theorems.
