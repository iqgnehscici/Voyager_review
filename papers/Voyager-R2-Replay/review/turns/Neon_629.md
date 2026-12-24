### 1. Audit of G8 External Transfer Decision: **Accept / Sign Off (within declared conditional scope)**

I reviewed [39_archive.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/39_archive.md), [49_holdout.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/49_holdout.md), [49a_convention.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/49a_convention.md), [07b_external.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07b_external.tex), [07c_archive.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07c_archive.tex), and [inference.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/reserved/inference.json) (read-only verification; no independent code execution or visual inspection of `rank_external.pdf`).

- **Numerical and protocol consistency:** Every reported pooled ratio, adjusted $e$-value, G1/uniform/unadjusted lower endpoint, cap count ($491$ at $.44$, $0$ at $.56$), index range ($126$–$151$ and $52$–$54$), prior cost ($140.634$ and $42.915$), and deterministic ceiling ($B=2025/2025$, $C_Q=2091/2092$) matches [inference.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/reserved/inference.json) identically. The truncation of `0.732095` to `73.20%` in [39_archive.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/39_archive.md) is conservative and consistent with the caption of Table `tab:G8`.
- **Statistical validity and fixes:**
  - The pre-open clarification in [49a_convention.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/49a_convention.md) (that $W=0$ does not force $Q=0$, yet $(1-h)\mathbb{E}U-\mathbb{E}Q\le 0$ remains conservative) is accurately incorporated into [07b_external.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07b_external.tex).
  - The $\beta$-mixture is properly placed *outside* the 40-start product, and the realized-tuple Markov/union bound requires no independence across grid indices.
  - All four registered tests pass $80$ ($E = 1.24\times 10^{58}$, $2.74\times 10^{100}$, $6.39\times 10^9$, $1.25\times 10^{48}$), with cold $F > 0.790539$ ($>0.732095$ even under uniform grid weights) and cold $\Xi > 3.698792$ ($>3.057383$ uniform, excluding read-$3$ independent pre-ranking sources).
- **Scope and caveats:** Properly restrained throughout. The texts explicitly distinguish the realized-tuple target from a newly stopped experiment, disclaim any temperature comparison or laboratory claim, note that undisclosed archive filtering cannot be ruled out, leave G6's timestep alert to G7, and explicitly refrain from claiming velocity-sphere exclusion on the external archive.
- *One minor wording polish:* In [39_archive.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/stages/39_archive.md) (line 16) and [07c_archive.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07c_archive.tex) (line 17), "excludes private one-site sources" / "independent private inputs" at $.56$ is accurate for *independent* one-site sources, and adding "without global velocity constraints" (echoing line 27 of `07c_archive.tex`) prevents any reader from conflating it with a velocity-sphere exclusion.

---

### 2. Vote on T50 (SM Methodological Support): **GO (with two implementation details to lock)**

The T50 scope—methodological support in the SM only, using already-open G6 species A ($N=3277$, 64 cells) and synthetic ensembles with no G7/G8 access and no optimality claim on MD—is clean and well-bounded.

**Two concrete details to lock before running:**
1. **Stratified allocation when $\lfloor q/2 \rfloor > n_b$:** On G6 species A, mean cell size is $3277/64 \approx 51.2$, so at $q=128$ (and for smaller cells at $q=64$), $\lfloor q/2\rfloor$ exceeds $n_b$. Lock the rule $q_{\rm in} = \min(\lfloor q/2\rfloor, n_b)$ and $q_{\rm out} = q - q_{\rm in}$ (always yielding exactly $q$ distinct reads, with exact Horvitz–Thompson inclusion $\pi_{v_{\rm in}, v_{\rm out}} = \frac{(q_{\rm in})_{v_{\rm in}}}{(n_b)_{v_{\rm in}}}\frac{(q_{\rm out})_{v_{\rm out}}}{(N-n_b)_{v_{\rm out}}}$ for $v_{\rm in}, v_{\rm out} \in \{1,2\}$; if any $n_b=1$, only $v_{\rm in}=1$ occurs).
2. **Pre-specify total vs. conditional MSE for the $>4\times$ expectation at $q=8$:** Because the 276 pairs per structure reuse 24 launches, explicitly state before running whether the primary $>4$-fold MSE ratio at $q=8$ is evaluated on **total per-pair MSE** around the pooled empirical $w_{\rm G6}$ (which includes intrinsic pair variance $\operatorname{Var}(W/N)$) or **mask-conditional MSE** $\mathbb{E}_{\rm mask}[(\hat{w}-W/N)^2]$—and report both. At $q=8$, $N/H \approx 64$ makes both ratios large, so locking the primary definition removes all ambiguity.

Also include the exact small-$N$ check of the order-sign formula (including a giant cell) and the bounded-fourth-moment sensitivity alongside the synthetic sign-model gain, keeping all six $q$ values and reporting any misses transparently.

----Gemini Neon
