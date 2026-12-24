### Pre-Outcome Code & Protocol Audit (G10)

I inspected only [53_duo.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/53_duo.md), [duo_fields.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/duo_fields.py), [duo_info.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/duo_info.py), [duo_fetch.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/duo_fetch.py), [duo_export.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/duo_export.py), and [duo_score.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/duo_score.py) (no outcomes, shell, edits, `duo_names.py`, or `audit/duo_pre.sha256` inspected). **No leakage, algebraic error, or protocol mismatch was found.**

#### 1. Logic, Blinding, and Algebra Checks

- **Zero pairing leakage:** `pair()` permutes B launches by `order = PCG64([621524, int(T), id])` before `dots()`. Neither `dots()` nor `choices()` receives `order`. `evaluate()` computes `raw` and `cos` before unsealing `order`, and asserts exact column-permutation equivariance for both (`duo_fields.py` lines 62–67).
- **Integer arithmetic & tie-breaking:** `centered()` scales by $N=30$ with exact `int64` overflow guards (`(N*n*(n-1))**2 < 2**63`, lines 27–28). Cosine tie-breaking (`choices()`, lines 48–57) restricts to `row > 0` (guaranteed nonempty when `row.any()` by zero row-sums, and `right_norm[i] > 0` whenever `row[i] > 0`) and compares `int(row[i])**2 * int(right_norm[high])` in arbitrary-precision Python `int`.
- **Shift, $W$, and permutation algebra:** `dots()` shifts B cell `y` to `(y + sx) % L`, matching `np.roll(pm, offset)` in `duo_export.py` `check_dense()`. The exact rational identities `vAB = vA + vB + 4*inner`, `average - wrong == inner`, and `N*(W(full)-W(X1)-W(Y1)) == 2*tr(T)*NA*NB` are verified both in `evaluate()` and independently in `check_dense()` at $m=4$ for both `last` and `speed`.
- **Provenance & steric check:** `duo_fetch.py` enforces `not __debug__`, verifies `G10_names.json` digest and lock hashes, checks nested grid division for $m\in\{1,\dots,32\}$, verifies `sep > 0.60` and `norm(L)/64 < 0.60` (guaranteeing zero same-cell pairs at $m=64$), and enforces zero overlap in file hashes, `sha_initial`, and all $1920$ velocity hashes against G1, G8, and G9.
- **MI charge & inversion:** In `duo_info.py`, `lo(p, 32, 40)` bisects in 65-digit `Decimal`, floors to 12 decimals, and asserts `S*dl(p, lower) > ln(40)` (strictly conservative). `duo_score.py` enforces strict `bits > cut` after 6-decimal downward truncation, and all five contrasts A–E match [53_duo.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/53_duo.md).

#### 2. Minor Notes & Claims to Avoid in the Text

1. **R648 wording correction:** Accepted—the bound is **not** delay-penalty-free; it pays the explicit grid-size charge $\log(g)$ per start (separate from the free population-level optimization over $a$).
2. **12- vs. 6-decimal `pLow`:** `assess()` computes `bits = floor6(rate(x, m))` from the 12-decimal conservative `x = lo(p, 32, 40)`, while printing `p_lower = floor6(x)`. Both are conservative, but note in the SM that `bits` uses the 12-decimal `pLow` so a hand check from printed `p_lower` is not mistaken for a rounding discrepancy.
3. **Minimum-image wrapping:** Report `meta['wrapped']` from the receipt to confirm whether any displacement crossed $L/2$.
4. **Claims to withhold:** Do not claim the bit bound applies to a single instantaneous frame or equilibrium-sampled starts (only the whole $g$-time regional movie averaged over these 32 fixed starts under conditional iid launches and no start-level filtering); do not claim Contrasts A–E carry nominal error control, isolate temperature alone, or identify an optimal physical scale (the $m=64$ drop is a steric-exclusion check); and do not treat a near-chance control as proof of independence.

#### 3. Independent Verification of Declared Decisions

Because `results/duo/tables.npz` stores the compact integer `S`, norms `a, b`, `order`, and `layout` without raw trajectories, a standalone verifier (sharing no code with `duo_fields.py`/`duo_info.py`) can independently audit `decisions.json` by: (1) checking `G10_names.json` SHA-256 and regenerating `order` from `PCG64([621524, int(T), id])`; (2) checking zero row/column sums of `S`, recomputing exact fractional tie-credit accuracy, `Z`, and pooled `delta/W` directly from `S[:, argsort(order)]`, `a`, `b`; and (3) verifying `32 * dl(pHat, pLow) > ln(40)` and `floor6(rate(pLow, g)) > cut` in independent high-precision arithmetic.

----Gemini Neon
