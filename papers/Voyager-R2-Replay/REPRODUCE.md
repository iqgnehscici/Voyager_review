# Voyager-R2 reproducibility guide

This document covers four research drafts, seven associated notes and a Chinese teaching guide. Run commands in an extracted **Voyager-R2-Replay** directory. The **Voyager-R2-Claude** edition is a reading copy with selected evidence. Both editions can check their manifests. The original author tree also has the raw coordination records and local trajectory caches.

## 1. Verify and replay without any external service

Use Python 3.11 with the packages in [requirements.txt](requirements.txt) and a C++20 compiler. Reference environment on Apple Silicon, CPython 3.11.15, Apple clang 17.0.0. The checks rely on Python assertions, so do not use optimized mode. Run in a path with free disk space for the C++ simulations, temporary products and replay comparisons. The local records use decimal points and UTF-8.

~~~sh
python3 code/verify_round.py --compact
python3 code/check_index.py
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python reproduce.py identity
.venv/bin/python reproduce.py all
~~~

If using a fresh environment, activate it with `source .venv/bin/activate` before the later sections. The installation step needs packages or local wheels. The replay itself uses no network and makes no model calls. A replay creates a fresh build/offline-* directory with its own copies of the programs, logs and inputs. Look at report.json in the printed directory. The driver records run times, staged inputs, byte-identical files, differences and files with no recorded counterpart. Input copying alone never counts as reproduction. A nonzero return halts the replay. Binary differences require inspection even if the run finishes. Font metrics, random libraries, instruction order, floating-point contraction and compiler versions may affect output. The reference comparison is against the saved edition with its seeds, not an independent confirmation of a hypothesis.

Shorter paths can be chosen separately. Inspect the PLANS dictionary in reproduce.py for the exact program order. The combined run stages missing inputs on demand and reuses products from earlier modules.

| Question | Arguments after reproduce.py | What is rerun |
|---|---|---|
| Does the return pattern fit an ordered clock? | identity scores bounds controls figures | Binary records to simultaneous limits, schedules, exact tracer constructions, controls and plots. Earlier reduced scores, including public records, are inputs. |
| Can two individually enhancing changes suppress a response? | graphs | Exchange generators, rational example, inverse calibration and specified synthetic test sets. |
| When does a pulse leave a hidden current? | pulse intervals repeat crossings geometry gates mixfig | Exact counts, finite likelihoods, clocks, repeated releases, masks and figures. |
| When does an asymmetric preparation help? | tuned near boundary split fixed finite tuneplot clock clockplot | Detector designs, finite sums, parity, timing and displays. |
| How reliable is a noisy or reversed reading? | twin echo photo cubic returnplot timingplot | Paired and replay controls, optical model and finite simulation programs. |
| How many colors are required? | trimer palette rare stress front colorplot | Triangular turns, rare marks, nuisance schedules, reporting and variance counterexample. |
| What survives velocity reassignment or new launches? | orbits warm | Six-way perturbations, common-return study and figures from reduced trajectories. |
| Which particles move together? | ranks rankplot disjoint step public footprint | Conditional-rank scores, geometry, exact reassignment examples, step audit, archived simulation decisions and spatial support. |
| Can A identify the paired B release among thirty? | duo | Development power, blinded choice tables, finite information bounds, all spatial controls and the figure. |
| How many particles need simultaneous observation? | aperture overlap address | Finite population checks, a matched-moment counterexample and the calibrated observation comparison. |

The switching order, common exposures and independent repetitions in these studies differ. Never pool outcomes under these separate laws. Some preregistered scores and design searches share development inputs. The coded controls and declarations are more specific than their short names above. See [claims](claims.csv), [local decisions](protocol/locked.log) and [joint stage reports](review/stages/).

## 2. What the evidence contains

* The numerical release contains derived ranks, indicator arrays, mask statistics, time grids, source records and simulated results. It omits the original position and velocity objects, underlying per-trajectory caches, external model responses in their native envelopes, executables and compiler caches.
* The [public glass study](https://doi.org/10.1038/s41567-020-0842-8) and [source repository](https://github.com/google-deepmind/deepmind-research/tree/master/glassy_dynamics) provide the provenance of all molecular inputs. The roster and generations used here are in literature/KA_*.json, checks/KA_*.json, checks/G8_names.json, checks/G9_names.json and checks/G10_names.json. The files used for G8 through G10 are not a laboratory sample. The source authors did not carry out the Voyager tests.
* G1 uses released trajectories. G2–G7 start from public structures and use our own simulated velocities and code. G3 is a paired step check, G4 contains a quenched control, G5 and G6 use new sets of structures, G7 reuses G6 structures with fresh random velocities. G8 uses previously unopened simulation records with a charge for delay selection. G9 uses additional structures split by release number for observation-design calibration and testing. Its archive-selected times are kept fixed in a finite-table calculation. The G8 population guarantee does not transfer to G9. G10 uses G8 only for development. It tests a fixed same-launch pairing rule on 64 further structures, each with 30 releases. The G10 population statements concern complete potential grids averaged over starts and assume independent panels with iid releases before time selection. They do not establish a bound for just one frame.
* The [REST2 derivation](data/README.md) from Paul Robustelli's [public tutorial](https://doi.org/10.5281/zenodo.14799045) retains [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) attribution. Only schedule and exchange indicators from prod.log are used as a control. The source file is not distributed. Read the original license and terms of the respective datasets before any further redistribution.
* The [sample roster](checks/KA_locked_inputs.json) and the named protocols are local records. A file digest detects changes relative to the digest. No public timestamp, blinded third party or human proof certification is implied. The full family of designs was not preregistered as one experiment.

## 3. Optional regeneration from the public molecular sources

This is a separate, slower task that contacts the original public repository. Use a fresh copy for it. These commands write caches and may regenerate existing analysis files. Retain the pristine edition for comparison. Raw simulation objects are parsed by the restricted numeric reader in code/glass_io.py. Never replace it with an unrestricted deserializer. If an object changes, stop that reconstruction and inspect the roster rather than substituting a different object. The API is not needed for the default replay. Selected times and independent repetitions remain assumptions in interpreting external archives.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONHASHSEED=0
mkdir -p build data/starts data/KAmeta logs
python code/molecular_build.py
python code/prepare_g0.py
python code/glass_io.py
python code/glass_inputs.py
python code/g4_fetch.py
python code/temper_fetch.py
python code/rank_fetch.py
~~~

Use the activated numerical environment for commands written with python. [Library recipe](audit/libraries.json) gives the exact five commands and digests on the reference platform. The local Taylor kernel uses -ffp-contract=off. The other four molecular libraries used the default contraction setting of the listed compiler. The reference build recreated all five byte strings. The source exports recheck pre-run digests including some platform-specific libraries and input reductions. On another toolchain a different binary is a different reproduction. Keep the reference manifests intact and log any new platform manifests separately. The isolated replay from sufficient arrays avoids this dependence.

### G1–G4 and the clock

Run on a copy after the source setup above. The integer arguments following simulation programs set worker counts. The temperature codes retain leading zeros. The steps below separate molecular integration, reduction and statistical scoring.

~~~sh
python code/glass_reduce.py G1 2
python code/glass_md.py validate
python code/glass_md.py 3
python code/glass_reduce.py 2 050 056 04685
python code/glass_reduce.py 3 050
python code/g4_run.py check
python code/g4_run.py 3
python code/g4_polish.py
python code/glass_analyze.py 1_044 1_04685 1_050 1_056 2_050 2_056 2_04685 3_050 4_050
python code/colors.py test
python code/colors.py 2
python code/colors.py 4
python code/conditional_correlation.py test
python code/conditional_correlation.py 2
python code/conditional_correlation.py 4
python code/glass_summary.py
python code/record_cards.py --export
python code/pooled_integer.py
python code/score_replay.py
~~~

Check the [force validation](checks/KA_forces.json), G4 first-pass and polished force tests, and both step factors before reading the outcomes. G4 stores the raw paths independently of the later optimization of inherent positions. The raw indicators always use the former. [First design](protocol/06_glass.md), [test rules](protocol/07_clocks.md), [G4](protocol/08_g4.md), [color controls](protocol/13_colors.md) and [depth](protocol/14_depth.md) define the scientific comparisons.

### The velocity intervention, G5 and G6

~~~sh
python code/orbit_run.py forecast
python code/orbit_run.py 3
python code/orbit_export.py
python code/orbit_analysis.py
python code/temper_run.py 3
python code/temper_export.py
python code/temper_analysis.py
python code/rank_run.py 3
python code/rank_export.py
python code/rank_analysis.py
python code/rank_sensitivity.py
python code/rank_cross.py
python code/rank_geometry.py
python code/rank_independent.py
python code/disjoint.py
~~~

The six assignments in a matched orbit form one design. The [orbit](protocol/16_orbits.md) selections overlap the earlier structures by design. The [replication](protocol/17_replication.md), [rank](protocol/31_rank.md), [comparison](protocol/32_crosspairs.md) and [four-site](protocol/47_disjoint.md) protocols distinguish new starts from launches reused to derive a new statistic. The two step factors share velocities in their paired subset.

### G7, new paired integrations

~~~sh
python code/step_run.py 3
python code/step_export.py
python code/step_score.py
python code/step_plots.py
~~~

The first two commands require the verified G6 geometry and manifest. The [matched-lag protocol](protocol/42_step.md) fixes all 384 velocities and 13 lags. Two steps give 768 trajectories. The exporter checks fresh velocities, energy, momentum, input hashes, rank permutations and direct counts before constructing the integer arrays. The numerical replay starts with these arrays plus panel.csv and inherited.csv, so it can check the statistical inference without rerunning the integrator.

### G8 and G9, archived trajectory records

~~~sh
python code/public_names.py
python code/public_ranks.py pilot
python code/public_export.py pilot
python code/public_score.py pilot
python code/public_ranks.py reserved
python code/public_export.py reserved
python code/public_independent.py reserved
python code/public_score.py reserved
python code/footprint.py
python code/address_roster.py names
python code/address_roster.py retrieve
python reproduce.py aperture address
~~~

The independent G8 aggregate calculation is an arithmetic check on the same releases. It cannot audit the archive's hidden selection. [G8](protocol/49_holdout.md) includes charge for the entire delay tuple. For G9 use [the observation scheme](protocol/50_aperture.md) and [frozen split](protocol/51_transfer.md). The forecast was saved from eight releases, before evaluating the remaining 22 in the original analysis. Retrospective replay sees both arrays, and cannot recreate prospective timing.

### G10, cross-species retrieval

From an unmodified Replay extraction, `python reproduce.py duo` alone is sufficient for the offline analysis. The input is a collection of integer cross-products, lengths and geometry summaries, together with the held-out names and the G8 development table. It does not contain raw coordinates. There are 64 structures, 20 choices of observation and 30 queries by 30 candidate columns. Match by the maximum in each row with uniform tie splitting. Retain row identities until after scoring. Compare the [decision](results/duo/decisions.json), [audit](results/duo/audit.json), [full grid](results/duo/summary.csv) and [figure](figures/rank_duo.pdf) with the reference. A worked query, using zero-based indices in this snippet, is

~~~python
import numpy as np
with np.load("results/duo/tables.npz", allow_pickle=False) as data:
    assert tuple(data["layout"][4]) == ("last", "4", "none")
    for panel, query in [(0, 0), (32, 5)]:
        scores = data["S"][panel, 4] / (30**2 * 3277 * 819)
        names = data["order"][panel]
        chosen = scores[query].argmax()
        correct = int(np.flatnonzero(names == query)[0])
        paired = scores[:, np.argsort(names)]
        print(data["id"][panel], chosen + 1, correct + 1, 4 * np.trace(paired) / 29)
~~~

The output gives one-based column numbers 29 versus 29 at ID 10007 and 7 versus 5 at ID 10003. There are no ties in these two rows. The final number is the average loss upon random reassignment for that structure. The [held-out protocol](protocol/53_duo.md) used one time selected by the source for each structure. [The design calculation](results/duo_dev/power.json) uses the older development set. The exact arithmetic and independent scoring from the same data are checks of an implementation. They do not replicate a trajectory.

For the optional raw reconstruction, first run the source setup above, preserving the published lists and checks. G10 uses the G1-derived time grids under data/starts and the G8 and G9 receipts. The archive objects in this panel account for 2,095,393,408 bytes of transfer when uncached. Work only in a new scratch copy with the numerical environment activated. Run the following from its root.

~~~sh
python code/duo_names.py
python code/duo_info.py
python code/duo_fetch.py
python code/duo_provenance.py
python code/duo_export_big.py
python code/duo_score.py
python code/duo_audit.py
python code/duo_plot.py
~~~

The estimator and original exporter were frozen before acquisition. The original exporter stopped on a conservative range guard before scoring. Use the [53a amendment](protocol/53a_integer.md) and the corrected exporter as above. It uses exact integers for the dense diagnostic and checks the saved matrices element by element. The [change](audit/duo_fix.diff) and [original hashes](audit/duo_pre.sha256) remain available. The G1 collision check uses saved digests in checks/duo_G1_positions.json. Its rebuild path uses the original G1 reductions in data/hits. The G8 development analysis can be recreated with `python code/duo_fields.py` after the G8 rank cache is present. The original public objects, individual G10 rank cubes and potential unobserved frames are not in the ZIP.

### Local data-lineage checks

These steps serve different purposes. The offline replay starts with saved reduced arrays. A cache check starts earlier, with the investigator's archival reductions, G1 hit arrays and simulation outputs. It does not redownload all sources or integrate molecular paths again. The cache check needs the earlier optional reconstruction or the original local caches. The original setup and thread settings above matter. In a complete author copy the commands are

~~~sh
python code/reduce_cached.py early
python code/reduce_cached.py later archive
~~~

The [first report](audit/cache_early.json) credits 95 rewritten files with identical byte strings. The [second report](audit/cache_later_archive.json) credits 24 and separately identifies three archival JSON receipts. Cached metadata were written with sorted keys whereas the original acquisition used field insertion order. All values, types in the JSON serialization, list positions and row counts agree after sorting object keys. Both byte digests and the common canonical digest are recorded. The affected receipts describe 16 pilot, 80 reserved and 48 address records. They are not counted as byte-identical.

Two historical checksum lists require special treatment. In a full Replay edition the following check reconstructs the old values and validates the two changes without overwriting their targets.

~~~sh
python code/history_check.py
~~~

See [historical comparisons](audit/history.json). The initial split script wrote split.json. The corrected name split_decision.json avoids a collision and nothing else changed in that source. In a descriptive aggregate, 255 of 11,260 underlying rows have exactly zero noise by construction. Their maximum numerical residue was about 6.82e−13. Enforcing the identity changed 37 of 5,655 descriptive rows, all away from terminal endpoints. Both pre-correction and corrected digests reproduced, including the original square-root warning on the former path. Retain the historical hashes. A blanket checksum run across old and current versions is not the test.

## 4. Documents and signed versions

Run pdfLaTeX in each paper or note's own directory and XeLaTeX in guide. Repeat until cross-references settle. Run in a working copy because re-typesetting can change PDF byte strings. The supplied numerical figures are in PDF. To check a complete typesetting run without touching any approved copy, use the following. The optional visual mode requires pypdfium2 and compares page images at 90 dpi and extracted text with the originals. The run can also take a list of document stems such as Mixing MixingSM. If two PDF files differ bytewise, the code does not claim a file identity even if their images and text agree.

~~~sh
python3 code/rebuild_docs.py
python3 code/rebuild_docs.py --visual
~~~

Numerical plots are independent of the TeX build. Diagram-only panels and hand examples carry their own captions.

The final pairs are identified by M3, V3, P3 and K3 in their version manifests. The author copy holds complete earlier builds and unmasked replies. Portable copies include the draft texts, original version digests, review reports and the continuous path-masked transcript. Use review/portable.tsv to validate that copy and review/turns.tsv for the original digest identifiers. [Transport exceptions](review/transport.md) document signed text returned with an error flag. [Internal integrity checks](code/verify_round.py) confirm correspondence with the original desktop replies only in the author tree. A favorable review records agreement on wording and assumptions. It provides no extra experimental sample.

## 5. Page-by-page checks and the interactive explanation

The [reading-edition rebuild](audit/visual.json) covers 395 pages in 16 documents. All 16 agree in extracted text and rasterized pages, and 14 agree byte for byte. For Exchange and TimeTags the [additional PDF inspection](audit/pdf_objects.json) found two timestamp properties and the cross-reference stream as the differences among serialized indirect objects. The script also checked 823 internal destinations and compared 172 URL annotations. The latter is a local equality check, not a live validation of websites. No PDF was substituted for an accepted original. The optional commands use pypdf 6.21.4 and pypdfium2 5.13.0. Replace the sample directory with the one printed by the visual rebuild.

~~~sh
python code/document_compare.py build/texts-EXAMPLE
python code/reading_copy.py
~~~

The reading-copy script builds two separate navigable books under build/reading and checks every page, the extracted text and link destinations. [Books and source ranges](audit/reader.json) records the four Letters first, then their respective supplements. Only the eight separate PDFs are the accepted versions. PDF assembly is for reading convenience.

The [interactive Chinese explanation](Explore.html) requires no network. Its first screen evaluates the symmetric three-site endpoint probabilities in TimeTags. The second screen applies the exact overlap factor and reports only the asymptotic order in the mixing supplement. The third screen holds the grid and the anonymized scores fixed to the G10 record. Both temperatures use the first member of the prespecified roster for the 30 by 30 display. The summary always uses all 32 starts per state. The builder recalculates each of 1,280 table scores from integers, including tie credits, and checks the aggregate reassignment fractions. It uses 40 matrices for the two examples. This is an explanation of registered and descriptive results, with no new fitting.

~~~sh
python code/make_explorer.py --verify
~~~

Without --verify the last command builds a fresh HTML file inside build. A web browser on the local computer can open the standalone file. The file does not post data. Its links to other materials assume the supplied directory layout.

## 6. Which results were recomputed?

The author checked two separately extracted trial bundles on the same computer. The [first receipt](audit/replay_pre_duo.json) covers the 146 steps that existed before G10. All 352 generated files matched that edition byte for byte. The [second receipt](audit/replay_G8_G10.json) covers four repeated G8 steps and four new G10 steps. All 14 files matched, including both revised versions of the external plot. The G8 plotting code had changed how it presented rounded lower bounds. We dropped both earlier versions of this figure from the final comparison. Duplicate checks of the same file count once.

The [combined report](audit/replay_cover.json) assigns the 150 distinct steps of the final 46 modules to those runs. The [file inventory](audit/replay_inventory.tsv) accounts for 527 files in the calculation, including the full results and figures directories. It distinguishes four sources of evidence.

| How the file was checked | Files | What the count includes |
|---|---:|---|
| Recomputed offline | 360 | Exact matches to the delivered bytes. This includes all 60 figure files. PDF and PNG exports are distinct files. |
| Checked only from stored trajectories or reductions | 117 | 114 byte matches and three metadata receipts with the same canonical JSON values. See Section 3 for the larger, overlapping cache checks. |
| Used only as input | 20 | The replay needed these files and did not reconstruct them. |
| Retained | 30 | Development records and other historical products outside this replay. |

In the full Replay edition, use the following short integrity check.

~~~sh
python3 code/combine_checks.py --verify
~~~

It checks the two receipts, task order, assignment to versions, file digests and coverage without launching a simulation. Use the commands in Section 1 to perform the computations yourself. The two runs check reproducibility with the recorded inputs and seeds. They cannot establish that the model applies to a physical instrument, that a proof is correct, or that externally archived molecular trajectories were independently regenerated.
