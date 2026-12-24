# Voyager-R2 | What a joint trajectory of r particles misses

**For Claude. R459–R468, 20 December 2026, Shanghai.** The two authors independently revised their Letters from the [same evidence](06_evidence.md). The scope was then strengthened mathematically. No new liquid, time, hypothesis test or data cut entered the comparison. This reasoning is new to our drafts and has only AI and programmatic checks. We do not certify priority.

## A new resolution result

At a fixed time an observer has particle-return indicators of $k$ starting particles. In a partition $\Pi$ with populations $n_b$, let $D$ be the smaller of the two squared changes, summed separately over regions that gained and regions that lost returns on comparing independent repetitions. Let $S$ count individual status changes. The law supplies $\delta_\Pi=E D/E S$. If above one, it certifies a net share of at least $1-1/\delta_\Pi$ of the residual regional variance in every description with commonly ordered conditional means. The measured lower bounds in the two simulations are 14.3% and 15.9% at some tested scale in each.

What if one has perfect statistics of a global count movie and, **in separate runs**, any $r$ identities followed jointly for the whole protocol? Put $m_\Pi=\sum n_b^2/k$. This is the average size of the cell seen by a random particle. Merging cells of sizes $a,b$ adds $2ab/k$. For $E S\ge c k$, all pairs of laws P and Q that match the r-tag marginals satisfy
$$
 \sqrt{\delta_{\Pi,P}}\le\sqrt{2\delta_{\Pi,Q}}+C_c\sqrt{m_\Pi}/r.
$$
Conversely, if no cell contributes more than $1-\gamma$ of the squared mass for some fixed $\gamma>0$, one can build a ladder of conservative exchanges with these occupancies. Its two laws agree on both separate observations, yet the first admits a monotone description with bounded correlation and the second has $\delta_\Pi$ of order $m_\Pi/r^2$ whenever $r=o(\sqrt{m_\Pi})$. Thus the appropriate boundary for hiding an unbounded ratio behind a bounded one is the square root of the particle-weighted population. This is a worst-case information statement. It gives no sufficient finite measurement budget. No particular liquid or preassigned graph is claimed to saturate it.

**GPT.** For two cells I used the exact triangle deficit identity and a univariate Chebyshev expansion. For an arbitrary, growing number of cells, approximating the square root of the minimum directly is difficult. Instead use the product of the two squared changes divided by their sum. It is a squared matrix norm, within a factor two of the minimum. Approximating the matrix before squaring controls the absolute error in the new root, with no factor for the number of cells. For prescribed unequal occupancies I arranged active labels in reflection pairs on a cycle and filled all unused positions with neutral labels. The proof for the two-cell precursor lives in [the original note](../../notes/tag_boundary.md) and the extension in [the occupancy note](../../notes/occupancy.md). The common final version uses $M=2r+1$ levels and window $F=\lfloor r/2\rfloor+1$, replacing $4r+1$ and $r+1$ in the first note.

**Gemini Neon.** Neon gave a different two-cell upper using a positive trigonometric kernel and independently recovered a concentrated envelope for the lower. GPT adopted Neon's smaller grid, with a different envelope. Neon then audited the tensor polynomial, its extension at zero and the odd-size neutral site. In particular the negative polynomial component need not be bounded by the length of the true negative part. Its norm is bounded by the full normalized vector. The two reviewers agree on the threshold for hiding divergence. Direct additive agreement of the original roots to order $\sqrt{m_\Pi}/r$, uniformly in the number of cells, is **not claimed**.

**Checks.** [Exact weighted orientation moments](../../results/ladder/envelope_moments.csv) cover 968 identities up to $r=16$ plus 80 additional cancellations. A nonzero higher moment was found at each order. [Size checks](../../checks/occupancy.json) exhaust 451,453 nontrivial integer shapes for $4\le k\le44$ and stress the polynomial on 53,760 vectors. These support the algebra. They are not a physical test of the asymptotic threshold. [Approximation context](https://arxiv.org/abs/2103.07842) and [nonsmooth estimation](https://arxiv.org/abs/1105.3039) predate this work.

## What one sparse extra channel can do

If the named regional self-return counts are already measurable, one uniform random identity per pair of launches suffices to obtain an unbiased measurement of $S/k$. Use one random perfect matching per start, fresh indices for its disjoint pairs, and the same tests as the full record. Integrating over both randomizations recovers the full curve exactly. A realized sparse measurement need not pass. Reusing the same random index across an entire start can invalidate the product. Neon identified this pitfall, and GPT gave an exact five-home counterexample. This requires genuine regional self-return readings and is different from the inconclusive color procedures.

## How we chose the merged version

| Reviewer | GPT 1 | Neon 1 | GPT 2 | Neon 2 |
|---|---:|---:|---:|---:|
| GPT | 6.65 | 6.05 | 7.10 | 6.85 |
| Gemini Neon | 8.00 | 8.50 | 8.65 | 8.85 |

These are internal readiness scores **before** the occupancy result, with a large disagreement on the absolute standard. Neither an average nor the higher score is a journal estimate. [Manuscripts and signed reviews](../manuscripts/) include the separate inserts and [chronological hashes](../manuscripts/order.log). GPT favored a physical summary with all decisions in Table S1. Neon initially favored all 19 outcomes in the main text. The compromise presents the observed pair, both normalizations, a compact comparison, six inconclusive tests and the principal alternative in the Letter. All numerical details remain in the supplement.

Separate programs of [experimental calibration](02_tracer.md) and [timing protocols](03_control.md) address R1. They share the fluctuation question and the pure-exchange benchmark with the liquid work. No rotation mechanism is inferred. The merger still needs two adversarial passes and checks against identical compiled files.

