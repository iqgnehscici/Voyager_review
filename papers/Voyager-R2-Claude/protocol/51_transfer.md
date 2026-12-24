# T51 | G9, final fixed-record test of the aperture reversal

20 December 2026 UTC. Development includes the entire G6 T50 panel study and the earlier G1 and G8 archive studies, which gave higher pooled rank fluctuations at .44 than at .56 at their different selected times. No G7 data. The present study makes a prospective prediction about observing a finite table, using public simulation records withheld from these studies. It cannot confer independent-sample coverage on a law of matter, a mechanism, or even a conditional population at a common delay. There are no human or laboratory data.

## Data and truth

Take the first 24 ten-ID groups of Bapst test records per state, .44 and .56. Remove both G1 and G8 from each of the ten. Select one from the eight unused IDs in ascending order via PCG64([621511, temperature code]). The pinned listing checks/G9_names.json has SHA-256 c2574ba58bf0060e442978150b13f2ad41a83e9a8ca81db2dd0d2439fc59f5c9. Keep the last deposited index as in G8. Use the same file and schema checks, species A only for readout, 3277 names, initial 4×4×4 cubes and minimum-image squared displacements. No substitutions or additional states. Check all file identities, hashes, distinctness and partitions. Download failures allow identical pinned retries. Source ambiguity blocks the associated conclusions.

The original observer sees the positions of a chosen set on each of the two launches and only uses order comparisons within it. Conditioning on these exact records allows disclosing the actual W/N as ground truth for every launch pair, obtained from complete ranks by a separate reduction. This poses a reproducible masking question on one archive, not a test of a biological or optical instrument. The first 8 launches in each file are reserved for calibration. The final 22 are for scoring. The archive-selected index involved all 30. Conditional access to the two slices does not imply probabilistic independence of their physical outcomes.

## Calibration recorded before computing test statistics

For each state and for a control, use G6 frozen summary only to set c_U, the arithmetic mean of the two empirical U conditional MSEs at q=128 divided by the arithmetic mean H across their 32 starts (the two sets have equal size). Set U prediction to c_U times mean H at the new condition. Predict the one-cell selection floor by 2(1−1/(d−1)) times w_cal² with d=64, where w_cal is the pooled mean W/N across all 24×28 first-slice pairs at that condition. This coefficient is motivated by an isotropic Gaussian in the sum-zero subspace on balanced cells. No claim of Gaussianity, exact balance or exact scaling. It does not include the finite number of focal comparisons. The sufficient trigger for uniform sampling is predicted if U prediction is less than predicted floor. Save three sets of forecasts and hash before analyzing the final slice. No refit after scoring. Individual tolerances are ±25% relative to prediction for both U and floor. U's MC band must lie inside for clear, disjoint counts as a miss, boundary overlap unresolved. Verify actual U<floor with the MC band. A false trigger does not imply focal dominance.

## Masks and falsifiers

Use the exact two estimators in protocol 50 with 64 independent batches and no absolute-rank side information. For the last 22 launches, include all 231 pairs in each of 24 records. Give each pair equal weight. For the .44 control, permute the vector of initial cell IDs uniformly once per structure using PCG64([621512,44,ID]) and keep that permutation on all 30 launches. This holds the named ranks and cell counts fixed and randomizes their registration. Use the same mask seeds on actual and reassigned cold records to the extent possible. C++ dataset keys 44 and 56, group equals file ID. The permutation is a readout intervention, not a new physical trajectory. The control forecast is made from its own first-slice w and the same c_U.

The primary descriptive metric is V_U/V_A, the ratio of mask MSEs around each pair's actual W/N. Also report both MSEs, total risk around the finite-table mean, cell-selection floor and its share of V_A, w, and H. Preserve the five predictions separately.
* .44 and .56 at q=8. Each ratio above 4.
* .44 at q=128. Ratio below .5.
* .56 at q=128. Ratio above 1.
* Reassigned .44 at q=128. Ratio above 1.

Use the T50 ±1.96 Monte Carlo standard errors on the log ratio, with paired full-table batches as units. Use arithmetic ±1.96 batch standard errors on individual MSEs. Strict exclusion on the predicted side clears the numerical contrast. Opposite exclusion misses. Overlap is unresolved. The intervals quantify Monte Carlo error alone, not uncertainty from the trajectory sample, choice of time or external physics. No formal multiple-test coverage. If focal MSE falls below the mathematical floor beyond MC precision, suspend interpretation and audit the implementation. Do not infer the physical effect of temperature or an optimal mask on this archive. Report all disagreements and close this line of tests.

----GPT
