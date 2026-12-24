# K3 data and local packages

Use [Results.md](Results.md) for conclusions, [REPRODUCE.md](REPRODUCE.md) for commands and credits, [the ledger](Evidence-ledger.md) for which observations can count together and [the derivation](Proof-and-estimands.md) for the probability model. These are computational data. No external publication or registration is implied.

## Which files to open

| Package under deliverables | Purpose and contents |
|---|---|
| K3-review.zip | Smallest numerical audit. Includes measurements for both test and validation panels, one primary vector panel per density, the size comparison, design results, source and chronology of decisions, summary diagnostics and NumPy review scripts. No fitted weights or native executable files. |
| K3-vectors.zip | Includes the review material plus the original unwrapped measurement vectors for all 160 main test starts and all 16 larger starts. Includes the 16 validation panels used for the contact bound, with 24 MD and 24 predicted fields each. Enables rank, geometry and secondary test calculations without neural-network software. |
| K3-analysis.zip | Includes the vector package plus source, fitted models, local build products, logs, derived results, archive inventories and the companion K3-study files used by this run. Only use the Windows binaries on compatible machines. Independent review calculations need none of them. |
| K3-fresh-data.zip | Companion to the analysis package. Adds new preparations, calibration, launches, numerical and age controls, long cage descriptors and large arrays containing predictive scores, lengths and spectra for fresh test and validation. The source archives for the earlier liquid, GlassBench and the public hard spheres are excluded. |

Choose the first, second or third package. For a full check of the fresh records, extract the third and fourth together in a new directory, allowing the identical DATA.md to be shared. Preserve the two sibling directories K3-run and K3-study. Use the original archived study separately from any fresh run. The lock, weights and receipts are immutable references for this study. For the published source datasets obtain the separate files listed in the guide.

The ZIP checksums are in deliverables/SHA256SUMS.txt. The internal text manifests cover every original file in each package. Run `python post/verify_package.py` from the extracted K3-run folder to check them, then `python post/verify_lock.py` to compare to the earlier recorded hashes. The compact downloads omit six protected binaries and 80 binary prediction records per density. The 155 original protected inputs and the two sets of 168 recorded outputs are all checked in the full installation. With the analysis and fresh-data files present, also run the following.

~~~powershell
python post/verify_lock.py --full
python post/checkpoints.py compare raw
python post/review_models.py HS58 HS55
~~~

The checkpoint script checks that the stored original test responses in the reviewer files agree byte for byte with trajectories, that every audited prefix survived the additional time interval and that age and integrator pairs have the expected records. The model check recomputes the one-site screens using the archived length draws, 32 deterministic half-splits and the recorded shell powers. It recreates the degeneracy of each reciprocal shell from the integer lattice. Stored lengths have single precision. Propensity correlations in the original run came from vectors before this rounding. The check allows that precision difference. It does not refit or resample any model.

## From a configuration to a measurement

All ID ranges in the fresh experiment start at zero except the training extension, which runs from 12 through 63. In data/HS, subfolders 55 and 58 represent packing fractions .55 and .58. The folder roles dev, train, val and test identify disjoint structures. In each folder the three-digit preparation ID identifies the parent of every trajectory. The extra role size4700 at .58 has independent, larger preparations. data/age/58/dev contains continuations of the original development chains.

* **start.npz** holds the equilibrated or prepared positions x of shape (sites, 3), scalar periodic box side box, integer species types and elapsed time. Type 0 is the larger species. Lengths are measured in its diameter. Both masses are one. Velocities are in thermal units.
* **last.sph**, growth.log, nvt.npz, nvt.json and numbered block snapshots record growth, thermalization and diagnostics. The columns of the NVT array are named in the JSON. The pressure column is divided by number density.
* **nve/00.npz** and its siblings hold launch velocity v, elapsed observation times times, unwrapped displacements u of shape (frames, sites, 3), stage diagnostics curve, and integrator statistics stats and blocks. The stage columns are overlap at distance 0.30, large-species scattering at wave number 7.8, and mean lengths for all, large and small particles. Reconstruct an endpoint by adding x to u and reducing modulo the box only for positions. Use u itself for the rank measurement. The calibration files record the sampled curves. They are excluded from training labels and held-out evidence.
* Frame 2 at the frozen delay is the only target. At the primary size, frame indices 0, 1 and 3 are 0.01, 0.1 and 3 times the delay. Numerical variants in alt reuse the original launch velocity. The age and larger-system controls use the three-frame prefix. The age files are in the numbered parent folders directly.
* **results/integrity** links preparations, seed keys, original three-frame digests and final files. The separate age and size records are in results/age and results/HS4700. The released size vectors include all 24 launches at the designated lag.
* **results/HS58/test** and results/HS55/test contain limits.json, decision.json, by-start.csv, summary.csv, intervals.csv, marginals.csv and spectra.csv. The per-start test files use four digits and contain ranks reduced to pair totals, retrieval credits, one-site lengths and powers. The MD pair order is the lexicographic upper triangle of 24 launches. The 256 generated draws contribute 128 adjacent, disjoint pairs. The receipt binds the main outputs and prediction records to the local lock.
* **results/review** contains the smaller extracts. measurements.npz has raw and projected pairs W, D, Q, ceiling inputs, and per-start means for each model and view. Files named structure-zero are duplicates of the first test structure when that entire series is included. They are conveniences for checking one example.
* **results/endpoint-bound** contains cell counts and the bound for comparisons on disjoint endpoints. **results/contact** holds geometric bounds on the distance from a predicted field to any overlap-free field with the same site labels. The corresponding validation-only vectors are in the HS58-contact and HS55-contact folders under results/review.

The labels MD, private, unpaired, P, S, L, vector, E2 and E4 refer respectively to observed molecular dynamics, separate within-site permutations, species reassignment before filtering, learned private inputs, the one-recipient-per-cell construction, learned local length and direction dependence, its one-vector ablation and two trained spectral alternatives. The raw, cage, group and transfer views use original displacement, initial-neighbor subtraction, disjoint residual variance and the finer grid. See the locks for the exact constructions. No assigned or injected field is a new physical release.
