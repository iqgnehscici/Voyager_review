# Reproducing Voyager

**Scope.** The signed PDFs are research drafts about a class of exchange dynamics. The time and rate units in the computations refer to the chosen kinetic arms. The plasma, colloid and pedestrian records supply geometric and readout checks. They are not paired realizations of those arms.

Use `Voyager_Reproduce.zip` for computations. The smaller reader omits most code. For a complete historical audit, extract the Evidence volumes into the same parent as the reproduction archive, merging their `Voyager` directories. All commands below run inside `Voyager`. Choose new output directories. The software does not require an account with either AI system. There is no need to run the historical communication tools.

## 1. Fastest independent check

Python 3.11 or later suffices for these two calculations. They use the standard library. They do not depend on archived experimental records or saved spectra.

```sh
python3 reproduce/count_certificate.py > my_intervals.csv
python3 reproduce/six_sites.py
python3 reproduce/six_sites.py --grid > my_grid.csv
```

The first script counts event sequences on the full permutation group with integers and bounds the omitted tail. All four planning ceilings and the twelve excesses have [reference intervals](verification/count_certificate.csv). The second uses floating-point Poisson and geometric sums. Open [the interactive experiment](guide/six_sites.html) in a browser. Optionally use `node reproduce/verify_demo.cjs my_grid.csv`. It checks the page calculations against the second program, including the added-edge and zero-substitution controls. On the reference system the largest discrepancy in 300 readings was \(1.16\times10^{-14}\) or smaller. [The browser checks](verification/demo_browser.log) used desktop and narrow viewports.

The small review copy includes a summary check of selected numbers from 34 register entries. In that copy, or after merging the reproduction and evidence packages, run `python reproduce/readings.py` and compare it with the [expected reading report](verification/readings.txt). To read a complete new calculation instead, run `python reproduce/readings.py --tables RUN/results` with your own run path. It always uses the frozen teaching and cross-installation checks in `guide` and `verification`. The script recomputes descriptive quantities, counts and comparisons from specified rows. It does not re-prove the underlying theorems. The [review map](AUDIT.md) lists exact pages to inspect.

## 2. Sources and software

The reference machine ran macOS on Apple Silicon, CPython 3.11.15, conda-forge NumPy and SciPy linked to OpenBLAS 0.3.30, one BLAS worker per process, Apple clang 17 with C++17, ngspice 47 and TeX Live 2026. The latter three are only needed for the respective compiled routines, circuit control and document builds. Installations differ in native linked libraries even at equal package versions. See [native versions](verification/conda_versions.csv), [Python requirements](requirements.txt) and [tested wheel installation](verification/reviewer_env.txt). The reference installation supplied python-flint 0.9.0 separately. PDF raster comparison used pypdfium2 5.13.0 in a separate interpreter. Compiled programs and third-party Python packages are excluded from the release.

A clean secondary installation on the same hardware was made as follows. On another OS use equivalent virtual-environment commands. Keep Python assertions enabled.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install --only-binary=:all: -r requirements.txt
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
export VOY_CORES=3
python reproduce/quick.py --dest run_quick
```

The quick suite runs eight programs on synthetic networks. Its output states both a scientific comparison and a file-hash comparison. Add `--strict-hashes` to fail the command on byte changes as well. [The portability record](verification/PORTABILITY.md) explains all important differences we found. No promise of cross-platform bitwise reproducibility is made. When a hash fails, compare the reported decision, the analytic bound, the witness indices and the printed values separately.

## 3. Public numerical inputs

Consult [the eight-file manifest](reproduce/inputs.csv) for source links, exact archive names, file sizes, download endpoints and SHA-256. Review the archive terms before downloading. The source study and archive remain the authorities on credit and reuse. No raw study files or videos are included in the shared packages.

| Group | Source | Role |
|---|---|---|
| `plasma` | [Author repository](https://github.com/mmitu-ml/Repository-MLST-103847) | Two position workbooks, six specified outer-ring records and earlier controls. No physical two-arm intervention. |
| `optical` | [Cereceda-López et al., source data](https://doi.org/10.1038/s41467-023-41989-x) | Figure 1d position arrays. Frame timing and endpoint comparison in the aperture example. |
| `oval` | [2021 archive](https://doi.org/10.34735/ped.2021.5) | Metadata and two coordinate archives for walking direction. |
| `basigo` | [2013 archive](https://doi.org/10.34735/ped.2013.7) | Metadata and HDF5 trajectories. |

```sh
python reproduce/inputs.py --fetch --group plasma
python reproduce/inputs.py --group plasma
```

Omit `--group plasma` to retrieve or verify the complete set. Without `--fetch` the command checks local files only. Already-present differences cause a failure. Avoid substituting changed remote versions under the old file names. [Local checks](verification/local_inputs.txt) and [repeat retrieval](verification/inputs_download.txt) agreed on all eight hashes. Downloads were checked against the archived versions, including both metadata files. The data owners' executable scripts were not used by the download tool.

## 4. Primary paper only

For a check of Fig. 3(b) that does not require numerical libraries, first retrieve the two plasma files as in section 3. The direct [worksheet calculation](reproduce/dust.py) uses only the Python standard library. It verifies both input digests, reads the worksheet XML, recomputes the eligibility rules, re-sorts the endpoint labels for every sector of the shared reference ray, and evaluates the three principal minors directly. It does not import the production analysis. In the reader or merged archive use

```sh
python reproduce/dust.py --compare results/slot_planned.csv > fixed_lags.csv
```

For a clean calculation omit `--compare results/slot_planned.csv`. In a new replay replace that argument with `--compare RUN/results/slot_planned.csv`. The [24 rows](verification/dust_alternate.csv) cover all six records, including C and F, at four lags. Each contains the two laboratory, two co-rotating and two dimer-referenced readings, and two anonymous rotation predictions. The [comparison](verification/dust_alternate.log) checks these 192 values and the discrete labels. This is a reanalysis of existing inputs. To check the separate fixed-ray sensitivity test use `python reproduce/rays.py --compare results > my_rays.csv` in the reader or merged distribution. Without saved results omit `--compare results`. See [the angular integration and integer test](verification/READOUT.md). These two small programs do not recompute the conditioned bands.

The following 31-program subset regenerates the three figures in the Letter and the control figure in the spatial supplement. It also produces additional diagnostic tables. The complete supplemental suite needs the longer run below. A C++17 compiler is needed for a companion panel.

```sh
python reproduce/spatial.py --dest run_spatial
python reproduce/stable_order.py --compare run_spatial/results/rg_merges.csv > my_order.csv
```

The first command deliberately returns a nonzero status when the original numerical criterion fails, even if the follow-up is successful. Read `run_spatial/spatial_report.json` and `run_spatial/stable.csv`. The new wheel installation showed precisely this behavior. [The comparison](verification/spatial_pip.json) retains the six identity-control misses. The second command uses a separate, post hoc, stable calculation. Run it without `--compare` for a computation independent of saved numerical files. The original order tolerance has not changed.

| Figure or claim | Reproduction entry points | Output or diagnostic |
|---|---|---|
| Spatial Fig. 1 | `twin_checks`, `twin_power`, `flow_plots` | `twin_exact.csv`, `twin_design.csv`, `flow_twins.pdf` |
| Spatial Fig. 2 | `clock_orders`, `clock_sparse`, `clock_profile`, `rg_panels` | `rg_equal.csv`, `rg_sparse.csv`, `rg_profile_chain.csv`, `rg_joint.pdf` |
| Spatial Fig. 3 | `slot_rank`, `rank_score`, `slot_run`, `slot_ray`, `slot_plots` | `slot_planned.csv`, `slot_pool.csv`, `ray_main.csv`, `slot_signs.pdf` |
| Common null critical value | `decimate` | `rg_paired.csv`. The earlier `twin_power` study uses different standardizations. |
| Projection and later grid | `decimate`, `decimate_limits`, `decimate_follow` | `rg_merges.csv`, `rg_limits.csv`, `rg_extend.csv` |
| Closure and four-site test | `closure`, `ports_census`, `ports_box`, `ports_trial` | `closure_connected.csv`, `ports_hosts.csv`, `ports_box.csv`, `ports_power.csv` |
| Three-color alternative | `area`, `area_trials`, `selfcal` stages of the full replay | Forecast files are locked by digest. Use the error-specific assumptions in the area supplement. |

The full set of figure recipes is listed in [the figure index](verification/figure_index.csv). A plot may depend on several earlier scripts. Use the complete run for every companion figure.

## 5. Full computation from a new directory

Install the native prerequisites first. Inspect the numerical sources before compiling them. If `ngspice` is outside the search path, export `NGSPICE` as its absolute path. Only `ladder_spice.py` requires it. Retrieving input files and computing with them are separate steps.

```sh
python reproduce/inputs.py --fetch
python reproduce/inputs.py
python replay.py --dest run_full --keep-going
python reproduce/compare.py run_full
```

The driver copies code and selected inputs and invokes 268 commands, including separate calibration, preparation and validation arguments. No archived answer tables are copied by default. The final display uses the 695-file [reference receipt](verification/reference.csv), so the reproduction archive works without the large table volumes. The original reporter, used with all saved tables available, is preserved in [the earlier driver](verification/replay_origin.py). Only the hash-reporting function changed. The computation commands did not.

- `run_full/timing.csv` contains program, exit status and elapsed seconds. Each program has its own log. `run_full/comparison.csv` is a byte comparison. A nonzero program status, changed file and changed scientific answer are different findings.
- For a strict subset use `python replay.py --help`. Later stages can consume earlier results. `--resume` allows an existing output directory. `--from-saved` is for targeted debugging with archived results and cannot be counted as a fresh replay. Never use either option to label a seeded output as a clean reproduction.
- Some three-color simulations check exact digests of the previous forecast. If that lock fails, keep the failed output. Check the versions and the corresponding `protocol/AREA*` receipt. Do not rewrite a frozen digest to accept a new forecast.
- When the original outputs have been unpacked, `python reproduce/difference.py run_full > differences.csv` reports field-level differences. The scaled difference divides by the larger of 1 and the absolute magnitudes, so it is not a relative error for tiny values. The script compares rows in file order. It reports missing local references and does not declare scientific agreement by itself.

Regenerate the teaching illustrations inside the replay. They use fixed measured examples selected for explanation after analysis. The lecture tables are additional to the 695 saved results.

```sh
cp guide/illustrate.py guide/shift.py run_full/guide/
python run_full/guide/illustrate.py
python run_full/guide/shift.py
cmp run_full/guide/cluster_rows.csv guide/cluster_rows.csv
cmp run_full/guide/shift_rows.csv guide/shift_rows.csv
cmp run_full/sm/cohorts.inc sm/cohorts.inc
python reproduce/render.py --figures --dest run_full > figure_render.csv
```

The original sources and saved inputs remain unchanged. See [the verification log](verification/STATUS.md) for failures and completed checks.

## 6. Documents

Use `latexmk` with pdfLaTeX, REVTeX 4.2, BibTeX and an up-to-date LaTeX installation. The Chinese lecture uses XeLaTeX, CTeX and Fandol. The build works on copies. The full bibliography added entries after some pairs were finalized, and changed the capitalization of a workbook title. The build selects `references_early.bib` for temporary copies of flow, active and channels to reproduce the approved pages exactly.

```sh
python reproduce/build.py --dest typeset
python reproduce/render.py --dest typeset > visible_pages.csv
```

For the primary pair and lecture append `--only flow guide` to both commands. Page-by-page rendering at scale 1.5 (108 dpi) detects visible changes under the same renderer. PDF metadata, created dates, internal links and native font differences can yield different byte hashes. A raster match is distinct from SHA-256 identity of the actual PDFs reviewed.

## 7. Independent inspection of the research record

The following checks need the merged distribution. They are all offline.

```sh
python reproduce/documents.py > current_documents.csv
python reproduce/exchanges.py > handoffs.csv
python reproduce/audit_history.py --release > historic_checks.csv
```

Use the [claim register](claims.csv) and the [review reports](review/stages/82_Selection.md) to locate evidence. The history checker identifies four earlier copies and two exact prefixes rather than silently reversing later edits. The release omits nine historical web captures that include site pages, metadata responses or transport headers. These rows are labelled separately. If numerical inputs have not yet been retrieved, seven digest entries will also show `download_needed`. The full local check, including these captures, is [preserved](verification/history.csv).

The [exchange inventory](verification/exchanges.csv) records 219 signed model replies. R157 includes one extra request after an unsigned application error. A failed connection at R337 has its own record. Local text signatures and digests are not cryptographic attestations by a human or public proof of preregistration. Earlier drafts and scores remain visible for critique. No individual should infer that Gemini executed the calculations.
