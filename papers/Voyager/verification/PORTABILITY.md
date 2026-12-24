# Which parts of the calculation reproduce across installations?

**Audit scope, 16 December 2026.** GPT reran the eight short programs on the same Apple Silicon machine using two Python 3.11.15 installations. The comparison is internal. The tests use synthetic networks with no trajectory downloads. A fresh environment was used for the short suite, not for every program in the long replay.

## The six-site numbers can be checked with integers

Run `python reproduce/count_certificate.py`. It imports only the Python standard library and operates on the 720 complete assignments. Its [outward rounded intervals](count_certificate.csv) agree in both installations. No saved spectrum, pair formula, floating-point exponential or historical results file is needed. This second calculation was added during packaging. It has no new data and makes no new model selection.

Let \(a_k(\pi)\) count length-\(k\) sequences of unit-rate events ending in assignment \(\pi\), with the identity at \(k=0\). If there are \(q\) allowed moves, then \(\sum_\pi a_k(\pi)=q^k\). Applying each allowed move once to every current endpoint gives the next integer vector. At delay \(t=4/5\), an individual ordered sequence has probability \(e^{-qt}t^k/k!\). At an exponential delay of that mean it has probability \(t^k/(1+qt)^{k+1}\), by a race between events and the observation. The entire truncated vector can be normalized without the common prefactor.

With maximum count \(M=80\) in the first case and \(600\) in the second, the omitted masses are bounded, respectively, by

\[
\frac{(qt)^{M+1}}{(M+1)!}\,\frac{1}{1-qt/(M+2)}
\quad\text{and}\quad
\left(\frac{qt}{1+qt}\right)^{M+1}.
\]

The script checks both bounds against \(10^{-35}\). Conditioning on the retained counts changes a bounded expectation by at most its range times the missing mass. Apply the bound to the first and second raw moments, then enclose the variance with rational interval operations. Direct return variances and squared antisymmetric current means are checked separately. The program also encloses \(25V/\delta^2\) on both sides before applying the ceiling. Every interval lies within one ceiling bin, including the paired split value of \(269698.03310466\ldots\).

| Six-site host | Within-release paired contrast | Direct negative-sign design, per used arm |
|---|---:|---:|
| Split | 269,699 | 308,477,868 |
| Cross | 9,598 | 26,825,784 |

The two columns answer different questions. The paired statistic uses both views of the same alternative releases and relies on a symmetry of the reference. The direct statistic uses independent reference preparations. Five alternative standard errors is a planning convention for these two estimators. It cannot rule out better estimators. See S12.2 in the [spatial supplement](../flowSM/SM.pdf). The 8,192-repetition study there uses a common raw critical value. The short suite alone does not rerun that study.

## Different numerical libraries

The reference environment used conda-forge and OpenBLAS. A new virtual environment used binary wheels from [the pinned list](../requirements.txt), with NumPy and SciPy reporting Accelerate. See the [installed wheels](reviewer_env.txt), [reference run](quick_main.log), [second run](quick_pip.log) and [per-field differences](quick_difference.csv).

* In the reference environment all 21 outputs of the short suite match byte for byte. In the new environment 7 do and 14 do not. The byte test failed there. The two runs passed the same explicit tests of scientific outcomes.
* Both recovered the same sign pattern, planning counts, restricted nullities and closure census. The six-site discrepancies between installations in \(X_P,X_Q,X_{\rm fine}\) were at most \(1.75\times10^{-15}\). Differences in error diagnostics can be larger.
* In the 1,020-case connected census there were eight negative readings below \(-10^{-12}\) and four cases with opposite signs. The nominal four-site joint test passed 3,594 of 4,096 repetitions at 120,000 releases per arm in both installations.
* A secondary planning number near \(3.02\times10^{14}\) moved by 393,126,969 or about \(1.30\times10^{-6}\) in relative terms. A reciprocal-square design is ill-conditioned near zero signal. Do not interpret the last digits of such large estimates. This case is outside the two fixed-time rows above.

## Distinct witnesses can certify the same sign

For a single marked face, 43 connected labelled hosts have equal external rates and 3,786 do not. Each has nine delay and strength combinations. Both installations give identical decisions in all 34,461 cases. They select different witness-index pairs on 422 hosts, or 3,798 rows. A repeated eigenvalue allows many eigenbases. Even in a chosen basis the maximizing pair need not be unique. The existence theorem does not identify a unique pair.

The standalone [basis check](../reproduce/canonical_ports.py) forms an orthogonal projector for each repeated eigenspace, projects site coordinate vectors in label order, reorthogonalizes and resolves near ties by index. This deterministic rule depends on labels. It is a diagnostic of machine dependence, not a replacement for the original search. With this rule the two installations agreed on all witness indices. The maximum absolute difference in the high eigenvalue was \(3.22\times10^{-15}\), in the low one \(2.49\times10^{-15}\), and in the determinant \(3.41\times10^{-16}\). See the [complete list of differing columns](canonical_difference.csv).

To reproduce that diagnostic with interpreters named `$A` and `$B` in a shell, use two new directories.

```sh
mkdir -p first/results second/results
"$A" reproduce/canonical_ports.py >first/results/ports_hosts.csv
"$B" reproduce/canonical_ports.py >second/results/ports_hosts.csv
"$A" reproduce/difference.py second --reference first
```

The figures are upper bounds rounded up at the displayed precision. The default short suite still reports its byte test. Add `--strict-hashes` to require exact files for a successful exit. A change in a discrete decision should always be investigated separately.
## Temporal projection control. Six failed rows

**Observed failure, retained.** [The local plan](../protocol/DECIMATE.md) required nonnegative matrix order up to \(10^{-10}\). The original [OpenBLAS table](../results/rg_merges.csv) met the threshold in 912 of 912 rows. The original method on [Accelerate](rg_merges_accelerate.csv) met it in 906. The minima were \(-6.88\times10^{-11}\) and \(-1.373\times10^{-10}\). The six misses all occurred on the Cross host at \(p=2^{-18}\) with all six sites resolved, one for each primitive clock. The direct comparison against the full 720-state chain remained within \(10^{-9}\) in both runs.

**Why this is a useful control.** Let \(Z\) be the isometry on oriented pairs retained by the detector and \(M\) its uncompressed single-step propagator. Write \(F_p(M)=pM[I-(1-p)M]^{-1}\). The camera check concerns \(Z^\top F_p(M)Z-F_p(Z^\top M Z)\) for each arm, before subtracting arms. When \(Z\) is square and orthogonal, these are two representations of the very same matrix. The exact gap is zero. At small \(p\) the original program forms \(I-(1-p)M\) by subtracting two matrices near the identity. The result is order \(p\), and an absolute error of order machine precision can become a relative error of order machine precision divided by \(p\).

**Follow-up analysis, separate from the original check.** GPT implemented [a new calculation](../reproduce/stable_order.py) directly from the elementary permutations. It evaluates \(W=(I-M)/p\) on the eigenvalues using `expm1`, `log1p` or a small-argument expansion for the uniform law. It then uses
\[
 F_p(M)= I-W[I+(1-p)W]^{-1}.
\]
No subtraction of two near-identities is needed to obtain \(W\). The code subtracts the full and reduced answers without forcing their signs. It includes \(p=1\). The historical table enters only after the new matrices are evaluated.

Gemini Neon independently derived the same scaling and a second formula in [R375](../review/Neon_R375.txt). With \(Q\) an orthonormal complement of \(Z\), put \(C=Z^\top WQ\), \(A=I+(1-p)Z^\top WZ\) and \(S=I+(1-p)Q^\top WQ-(1-p)^2 C^\top A^{-1} C\). The compression gap equals
\[
 (1-p)A^{-1}C S^{-1}C^\top A^{-1}.
\]
This form extends to \(p=1\) and is zero for an empty complement. GPT added this product as an independent algebraic comparison. The maximum Frobenius difference from the direct scaled calculation was \(2.64\times10^{-15}\) or smaller across the two installations, and the smallest eigenvalue was above \(-1.42\times10^{-15}\). The largest disagreement with the original full permutation trace was below \(3.46\times10^{-11}\). See [the reference results](stable_ref.csv) and [the new installation](stable_pip.csv). This isolates a numerical cancellation in an identity control. The six original misses remain failures of the locked numerical check on this installation.

R375 was a reading of the derivations, code and supplied summaries, not a second execution. The reviewer asked for a check of reference current symmetry in the rational script. The [version reviewed](../review/handover/375/count_certificate.py) is preserved. Adding an explicit overlap test of the two reference intervals gave identical output in both installations.

The earlier eight misses among 140 terminal asymptotic checks in the spatial SM are different. They concern the onset of a limiting approximation for scaled rates. The plasma control failure at B60 is also unrelated and remains part of the empirical assessment.
## Wider check of the spatial figures

A second run used the two redownloaded plasma workbooks and 31 commands from the pipeline, including generation of the three Letter figures. Of the 79 tabulated files, 46 match the reference byte for byte. See the [program output](spatial_pip.log), [reference checks](spatial_ref.json), [wheel checks](spatial_pip.json), [file inventory](spatial_pip_hash.log) and [field differences](spatial_pip_diff.csv). The original matrix-order test is the sole failed item in the explicit comparison list. This is not a claim of equality of every field. At initial setup the smaller wrapper omitted `channel_cover.cpp`, needed to generate a companion panel. I fixed the wrapper to include C++ inputs and repeated it from an empty destination.

Two more differences deserve attention before using any proposed optimal detector. The [unit-weight exploration](twin_unit_accelerate.csv) gives the same connected-host counts and successes as the [original](../results/twin_unit.csv), with maximum change in a best objective of \(8.89\times10^{-16}\). Nineteen of 132 chosen edge lists differ. Seventeen have a max-min score indistinguishable from zero. The other two exchange the equivalent sites 4 and 5 in the split example, keeping both partitions, the triangle and both scores. The [continuous search](twin_search_accelerate.csv) gives the same initial counts as the [original](../results/twin_search.csv). Local polishing changes 43 of 44 printed weight vectors, with best-score differences up to 0.000222. These optimizers are exploratory. Neither search supports a uniqueness or global-optimality claim. The path counts above use the fixed edge lists printed in S12, regardless of how the search resolves ties.

The eligible empirical contrasts, the two reversals, and the failure of the late B60 control persist. Maximum geometric prediction error is approximately 0.00052503. This is a statement about a specified analysis of the same recordings.
