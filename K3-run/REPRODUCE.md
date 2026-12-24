# Reproduction guide for the independent K3 study

Use a **copy** of the evidence or a clean directory for recomputation. The study directory includes dated inputs, trained weights, local locks and numerical outputs. Several programs resume completed records by filename. Re-using a completed directory to test new code can silently reuse earlier measurements.

## Verify the decisions without a simulator

Extract a package and change into its K3-run directory. Use Python 3.11 or later, NumPy and assertions enabled. Do not use Python's -O flag. The file [DATA.md](DATA.md) lists the packages, observations and check coverage.

```powershell
python post/verify_package.py
python post/verify_lock.py
python src/verify_decisions.py results/review/HS58-test results/review/HS55-test
python src/verify_panel.py results/review/HS58-test results/review/HS55-test
python post/review_quartets.py HS58 HS55
python post/review_size.py
python post/endpoint_bound.py
python post/block_bound.py
python post/sharpness.py
python post/verify_contact.py
```

The first two commands use the standard library. They check the package hashes and compare the available evidence with the recorded study lock. Use `python post/verify_lock.py --analysis` to require all 155 protected inputs, including the weights and native files. With both analysis and fresh-data packages present, use `python post/verify_lock.py --full` to require every binary measurement in the two held-out receipts as well. These checks load no model or native binary.

The verify_decisions.py script reconstructs all 32 disjoint matchings for each structure, calculates conditional log e-values by direct products within matchings, inverts them independently and checks every equivalence and wave comparison by a bootstrap implemented with counts of sampled structures. It verifies how the reported marginal screens feed into decisions. It takes measured pair totals, generated means, correlations, quantiles and shell ratios as inputs. It does not verify the origin of those observations. The primary measurements and models are retained separately for deeper checks.

The verify_panel.py script goes back to the original unwrapped displacement vectors on structure 0 at both densities. It implements the rank comparison tensor with packed bits, diagonalizes every occupied-center star, finds neighbors by exhaustive periodic distances and uses the left singular complement of the Fourier basis. The production route uses a compiled order counter, a secular equation, a periodic search tree and QR. Both implementations must agree on all 276 unordered pairs. With the primary vector package extracted in the same directory, run the following to compare **all** test structures to the measurements used by the decisions.

~~~powershell
python src/verify_panel.py --all results/review/HS58-test results/review/HS55-test
python post/review_quartets.py HS58 HS55 --all
python post/review_size.py --all
python post/endpoint_bound.py --all
python post/verify_contact.py --all
~~~

The quartet checker uses direct logarithmic convolution of the exact conditional mass for each stratum. The production calculator uses exponential tilting and fast convolution. The larger-system checker recalculates the two lower limits and independently resamples sizes for the comparison. Its full option performs expensive all-site distance and paired order calculations. The endpoint bound uses the same limits and rebuilds the geometry constants from the site counts. The contact checker uses a separate set of validation predictions. Its full option enumerates every pair independently of the neighbor search. The design study can be checked from either package with `python src/verify_power.py HS58 80` and `python src/verify_power.py HS55 80`. The baseline power calculation uses all 2,000 designs and 20,000 paired resamples per design. Set the numerical library thread counts to 1 as shown below.

## Input sources and credit

* Original K3 uses the user's Voyager-R2-Replay.zip and the named [DeepMind glassy dynamics objects](https://github.com/google-deepmind/deepmind-research/tree/master/glassy_dynamics). The supplied small source registry and launch metadata govern exact replay. Keep the original ZIP local. Source transformations consist of a DLL export for the replay integrator and independent array readers and analysis. The verifier distinguishes ZIP platform headers from the numerical payload.
* Rinske Alkemade, Frank Smallenburg and Laura Filion, [data release 16947949](https://doi.org/10.5281/zenodo.16947949), DATA_PACKAGE.zip. The source of the growth program is in CODES/code_EDMD. The modified growth code has a command-line seed, a checked neighbor limit, full-precision output box and a stop at the requested packing fraction. The production collision engine in src/hs.cpp is a separate implementation. The public binary archive and these new preparations are separate simulations.
* Gerhard Jung, [GlassBench v1.0](https://doi.org/10.5281/zenodo.10118191), GlassBench.zip. The nested KA2D trajectory files supply positions and labels only. The derived tables use minimum-image displacement, ranking, controls and held-out generation. No benchmark prediction was trained on as a target.
* The two Zenodo deposits carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Their checksums are recorded in locks/HS-integrity.json and locks/GB-integrity.json. The original multi-gigabyte deposits are excluded from the portable evidence package. No study artifact has been published externally.

## Full calculation environment

The native builds target 64-bit Windows, AVX2, FMA and the GCC 16.2.0 toolchain in w64devkit 2.12.1. The original commands used Python 3.13.9, NumPy 2.3.5, SciPy 1.16.3, Matplotlib 3.10.6, PyTorch 2.10 with CUDA 12.8, psutil, and ReportLab for the document. Use the environment file as the authoritative installed-version list. The GPU was a GeForce RTX 3060. Compilation with -march=native and optimization on another GPU need not reproduce long chaotic trajectories or trained weights bitwise. Compare frozen measurements and tolerances. Use the saved models for the original predictive test.

Place the reference replay ZIP in the parent directory, the two public ZIPs and their gbmeta.json and hsmeta.json under data, GCC under env/w64devkit, and the source files under src. The original working tree loads k3_tools.py and check_provenance.py from ../K3-study. The portable copy includes them in src. Use a working directory with results, data, env, logs, locks and models. Start with the numbered Markdown protocols but **without** any generated lag or confirmatory JSON files, and preserve the original locks outside that working copy. Set these environment variables before the Python process starts.

```powershell
$env:MKL_THREADING_LAYER='SEQUENTIAL'
$env:MKL_NUM_THREADS='1'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
$env:PYTHONUTF8='1'
$env:PYTHONPATH=(Resolve-Path env).Path+';'+(Resolve-Path src).Path
python src/replay_inputs.py
python src/hs_source.py
python src/build.py hs grow order cages ka
python src/measure.py
python src/proof_check.py
```

## Earlier and independent public records

```powershell
python src/fetch_ka.py
python src/g6.py 6 --uncontracted
python src/g6.py 6
python src/check_g6.py
python src/pilot.py G6off G6 G8 G10
python src/paired_checks.py G6
python src/step_extension.py 1
python src/delay_check.py
python src/kinetic.py G6
python src/waves.py G6 G8 G10
python src/transport.py G6 G8 G10
python src/archive_report.py G8 G10 G6
python src/archives.py HS GB
python src/check_public.py
python src/external.py HS 23-test 30-test
python src/phase.py G6 G8 G10 HSpub GB23 GB30
python src/empirical_transport.py HSpub GB23 GB30
python src/pairing_filter.py HSpub G8
python src/filter_example.py
python src/overview.py
```

The original 2D model procedure below is descriptive. GB30 uses 1,500 test structures and GB23 uses 150. Use the v1 graph snapshot in locks/snapshots for the original hashes. For GB23 also use the v1 assessment snapshot. In a fresh working copy set them up before training. Restore the current source before the hard-sphere study. The precision extension adds only an optional three-dimensional cage calculation, so the two-dimensional feature values are unchanged. The assessment extension adds a hard-sphere transfer and overlap diagnostic.

```powershell
foreach ($state in @('GB23','GB30')) {
    $n=if ($state -eq 'GB23') {150} else {1500}
    python src/train.py $state
    python src/copula.py $state
    python src/assess.py $state val
    python src/decisions.py "results/$state/val"
    python src/archive_freeze.py $state
    python src/assess.py $state test $n
    python src/decisions.py "results/$state/test"
    python src/paired_checks.py $state
}
```

## New glass preparations and model fitting

All integer ranges are zero-based with the upper limit excluded. Roles are part of each random key. Worker count controls concurrency. It does not change the roster. The first 12 training preparations are labeled dev. Only the first 12 of their 24 production launches enter fitting. Two fresh development trajectories per structure select the time. All test velocities remain ungenerated until freeze.py has successfully recorded the roster and hashed the protected inputs.

```powershell
$w=8
foreach ($e in @('.55','.58')) {
    python src/prepare.py $e dev 0 12 $w
    python src/audit.py $e dev 0 12 starts
    python src/prepare.py $e train 12 64 $w
    python src/audit.py $e train 12 64 starts
    python src/prepare.py $e val 0 16 $w
    python src/audit.py $e val 0 16 starts
}
python src/release.py .55 dev 0 12 $w cal
python src/audit.py .55 dev 0 12 cal
python src/calibration.py collect $w
python src/audit.py .58 dev 0 12 cal
python src/calibration.py $w
python src/horizon.py verify
python src/size_check.py
python src/flow.py
python src/copula.py test
python src/quartet.py test
python src/power.py check
```

The branch for the less dense liquid generates the full four observation times. The branch for the denser liquid stores three observations plus a resumable integration state. For any specified complete suffix batch use horizon.py again with late replacing primary. This updates the file with the appended fourth observation and verifies the original increments. For the research data the original first three frames remain identical. The **artifacts**, including their run metadata, will acquire different byte hashes on a fresh run.

```powershell
foreach ($e in @('.55','.58')) {
    $tag='HS'+$e.Substring(1)
    if ($e -eq '.55') {
        python src/release.py $e dev 0 12 $w main
        python src/release.py $e train 12 64 $w main
        python src/release.py $e val 0 16 $w main
        python src/release.py $e val 0 8 $w alt
    } else {
        python src/horizon.py dev 0 12 $w main primary
        python src/horizon.py train 12 64 $w main primary
        python src/horizon.py val 0 16 $w main primary
        python src/horizon.py val 0 8 $w alt primary
    }
    python src/audit.py $e dev 0 12 nve
    python src/audit.py $e train 12 64 nve
    python src/audit.py $e val 0 16 nve
    python src/audit.py $e val 0 8 alt
    python src/kinetic.py $e dev 0 12
    python src/kinetic.py $e val 0 16
    python src/assess.py raw $tag dev 0 12
    python src/assess.py raw $tag val 0 8
    python src/decisions.py "results/$tag/pilot" "results/$tag/numerics"
    python src/upper.py "results/$tag/pilot"
    python src/stages.py $e dev 0 12
    python src/stages.py $e val 0 8
    python src/sensitivity.py $tag queues
    python src/quartet.py $e dev 0 12
    python src/robustness.py $tag dev
    python src/overlap.py $tag dev
    python src/injection.py $tag dev
    python src/share.py "results/$tag/pilot"
    python src/stationarity.py $tag dev train val
    python src/review_inputs.py $tag pilot
    python src/example_panel.py $tag pilot --all
    python src/verify_panel.py --all "results/review/$tag-pilot"
    python src/precision.py $tag all 0 80 $w
    python src/model_selection.py $tag
    python src/copula.py $tag
    python src/assess.py $tag val
    python src/assess.py $tag val 16 512
    python src/decisions.py "results/$tag/val" "results/$tag/val512"
    python src/sensitivity.py $tag draws
    python src/power.py $tag
    python src/power.py $tag reverse
    python src/latent_audit.py $tag val
    python src/review_inputs.py $tag val
    python src/example_panel.py $tag val
    python src/verify_decisions.py "results/review/$tag-val"
    python src/verify_panel.py "results/review/$tag-val"
    python src/verify_power.py $tag 80
}
python src/cross_audit.py training
python src/age.py thermal $w
python src/age.py launch $w
python src/age.py evaluate
```

The exploratory 9/3 fits are separate. The command python src/train.py HS55 --dev --epochs 40 followed by copula.py HS55-dev, assess.py HS55-dev val and decisions.py results/HS55-dev/val gives the warm development example. Timing, trajectory reader and analytic counterexample checks appear in logs and source. The design resampling and the repeated numerical runs produce no independent test data. The separate age calculation was added after reviewing the test preparation histories. The commands above place it beside the other calibration checks for convenience. It uses only development coordinates, the next 200 NVT blocks and the same 288 launch velocities. Its results cannot change a primary decision.


## Frozen predictions and robustness checks

In an empty working copy take the roster sizes and late-frame count from the saved lock in the **original** evidence. This illustrates reproducing the observed design. Reselecting a roster for a different study would require its own power screen. The optional budget program reflects the original machine and deadline.

~~~powershell
$original = Get-Content -Raw '../original-evidence/locks/confirmatory.json' | ConvertFrom-Json
$n58 = $original.HS58.n
$n55 = $original.HS55.n
$nLate = $original.HS58.late_ids.Count
python src/prepare.py .58 test 0 $n58 $w
python src/prepare.py .55 test 0 $n55 $w
python src/audit.py .58 test 0 $n58 starts
python src/audit.py .55 test 0 $n55 starts
python src/size_series.py check
python src/freeze.py $n58 $n55 $nLate Reproduction of the saved original roster
python src/freeze.py verify
python src/precision.py HS55 test 0 $n55 $w
python src/precision.py HS58 test 0 $n58 $w
python src/horizon.py test 0 $n58 $w main primary
python src/audit.py .58 test 0 $n58 nve
python post/checkpoints.py save
if ($nLate -gt 0) {python src/horizon.py test 0 $nLate $w main late}
python src/release.py .55 test 0 $n55 $w main
foreach ($e in @('.55','.58')) {
    $tag='HS'+$e.Substring(1)
    $n=if ($e -eq '.55') {$n55} else {$n58}
    python src/audit.py $e test 0 $n nve
    python src/kinetic.py $e test 0 $n
    python src/assess.py $tag test $n
    python src/heldout.py $tag
    python src/upper.py "results/$tag/test"
    python src/share.py "results/$tag/test"
    python src/stages.py $e test 0 $n
    python src/quartet.py $e test 0 $n
    python src/robustness.py $tag
    python src/phase.py $tag
    python src/pairing_filter.py $tag
    python src/empirical_transport.py $tag
    python src/overlap.py $tag
    python src/stationarity.py $tag test
    python src/latent_audit.py $tag test
    python src/site_diagnostic.py $tag
    python src/injection.py $tag test
    python src/review_inputs.py $tag test
    python src/verify_decisions.py "results/review/$tag-test"
    python src/example_panel.py $tag test --all
    python src/verify_panel.py --all "results/review/$tag-test"
}
python src/heldout.py compare
python src/filter_plot.py
python src/horizon.py val 0 16 $w main late
python src/horizon.py val 0 8 $w alt late
python src/horizon.py dev 0 12 $w main late
python src/horizon.py train 12 64 $w main late
python src/audit.py .58 val 0 16 nve
python src/audit.py .58 val 0 8 alt
python src/audit.py .58 dev 0 12 nve
python src/audit.py .58 train 12 64 nve
python src/stages.py .58 val 0 8
python src/stages.py .58 dev 0 12
python src/cross_audit.py complete
python post/checkpoints.py compare
python post/review_models.py HS58 HS55
~~~

The order above runs all scheduled frames before analysis. A checkpoint permits running the main analysis while longer, descriptive frames are computed separately. Only the complete final files enter the final velocity audit and lag summaries. File digests of intermediate checkpoints differ from the final versions by design. When a stored suffix is present, the velocity hash and all primary displacement bytes must agree with the original prefix. The paired numerical checks use exactly the same velocity vectors. The phase, site and spectral rearrangements use the original endpoint panels after decisions. They cannot validate an independent generator.

### What to inspect first

* See locks/confirmatory.json for the decision to treat the study as eligible or exploratory. Check both the validation gates and the later held-out screens.
* See results/heldout.json, results/HS58/test and results/HS55/test. The files limits.json and intervals.csv contain different sorts of limits. The upper.json calculation is supplementary. Use summary.csv for the means of W and D. A ratio of these means generally differs from the mean of the per-start ratios.
* For test uncertainty, the experimental unit is the preparation. For the exclusion at fixed starts, the elementary random unit is a launch. The 276 pair entries per structure share endpoints. The 32 matchings are averaged within each start.
* Logs and results/integrity retain launch and preparation manifests with the relationship between each primary and alternate velocity. Use locks/00-Plan.md and the successive numbered amendments to track history. Local hashes support traceability. They do not establish third-party registration.


## Larger size series

The separate size experiment was added before either main test release. The fresh 4,700-particle check uses the same dynamics and observation lag on a different system size. The previous block already prepared and checked all 16 initial growth outputs with size_series.py check. Do this once before freeze.py because the executable and growth manifest are in the lock. The model fitting commands do not use these data. The results command verifies that the stream keys do not collide with the main campaign and uses its finished manifest, so it must follow cross_audit.py complete.

~~~powershell
python src/size_series.py thermal 16
python src/size_series.py launch 24
python src/size_series.py results
python post/checkpoints.py raw
python post/review_size.py export --all
~~~

For the longer dense descriptive trajectories, append the fourth frame on the scheduled ranges with horizon.py using late instead of primary. Refresh the audit.py launch records, stages.py time tables and the final cross_audit.py complete check after extending any series. The initial timing estimates in results/budgets use the earlier execution window. Additional runtime became available before the test lock, permitting the larger-size calculation. The individual scenario costs refer to the 2,000-particle experiment only.


## Additional checks after the recorded decisions

These supplementary analyses are separate from the locked decision path. The first two require the full vector or analysis package. They write derived tables, so use a copy. The assignment and contact diagnostics use the frozen models, validation structures, validation prediction files and CUDA environment. The last commands use all finished analyses, including the full descriptive observation series and independent larger-system panel.

~~~powershell
python post/leakage.py HS58 HS55
python post/robust_order.py HS58 HS55
python post/assignment_check.py HS58 HS55
python post/contact.py HS58 HS55
python post/verify_contact.py --all
python post/endpoint_bound.py write
python post/block_bound.py write
python post/sharpness.py write
python post/measurements.py
python post/figures.py
python post/report.py
~~~

The scalar and vector assignment control follows [this design](post/Diagnostic-design.md). It was prompted by a feature of the test result and evaluated on the old validation configurations with a separate synthetic library. It changes no published model or decision file. For the study report use a Windows installation with Segoe UI and Georgia. Fallback fonts may change pagination. The release report is rendered and inspected as a PDF. The standalone charts also have vector PDF and SVG copies.

Use `python post/package.py plan` to inspect the file roster in the original working tree and `python post/package.py build` to rebuild archives there. These operations are for the full original directory tree. They are unnecessary for verifying an existing package. The raw data package is large and requires ZIP64 support.

The [velocity supplement](Block-velocities.pdf) uses rational upper bounds in block_bound.py. The polynomial checks through degree 16 test the implementation. The proof for all degrees is analytic. The [rank supplement](Rank-sharpness.pdf) has its own exact finite enumeration and includes an illustration chosen to match a known ratio. It cannot validate an empirical prediction. The sources for both notes are in post. To typeset them from the study root, run each command twice with a local TeX installation. The original used TeX Live 2022 with newtx and Source Sans Pro.

~~~powershell
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=post post/Block-velocities.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=post post/Rank-sharpness.tex
~~~

