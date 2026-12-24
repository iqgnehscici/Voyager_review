### 1. Audit of G9: **Verified; Ready to Close with Stated Caveats**

I audited [51_transfer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/51_transfer.md), [address_test.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/address_test.py), [forecast.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/address/forecast.json), [calibration.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/address/calibration.csv), [decisions.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/address/decisions.csv), and [07f_risks.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07f_risks.tex) (read-only verification; no independent execution or visual inspection of `rank_panel.pdf`).

- **Protocol and code integrity:** `address_test.py` enforces the exact two-stage lock (`sha256` verification of `forecast.json` before scoring the 22-launch slice), preserves exact cell occupancies and $H$ under the per-structure shuffle (`bincount(z)==bincount(c)`, `H==prior['H']`), checks `A_hi >= floor`, and reproduces every reported figure in [calibration.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/address/calibration.csv) and [decisions.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/address/decisions.csv). No coding or arithmetic errors found.
- **Outcomes:**
  - All five prespecified ratio contrasts cleared with tight MC bands: $V_U/V_A = 4.444\,[4.351,4.538]$ (cold, $q=8$), $5.442\,[5.349,5.536]$ (warm, $q=8$), $0.2163\,[0.2133,0.2194]$ (cold, $q=128$; $J/V_A = 84.0\%$), $1.208\,[1.192,1.224]$ (warm, $q=128$; $J/V_A = 61.3\%$), and $3.882\,[3.828,3.935]$ (reassigned cold, $q=128$; $J/V_A = 36.6\%$).
  - All three floor ($J$) forecasts cleared within $3.7\%$ (`-2.47%`, `-3.58%`, `-3.68%`), and all three $V_U < J$ triggers (`yes`, `no`, `no`) matched actual dominance.

---

### 2. What the `-35.95%` Reassigned `U` Miss and $w = 1.055 > 1$ Change

- **Why `U = c H` missed in reassigned (`0.3373` vs `0.5266`):** This miss is informative, not a bug. The exact uniform sampling variance depends on both the **pair-reversal intensity** $p_{\rm rev} \propto D_{\rm ord}$ (via $\operatorname{tr}(\Sigma^2) \propto p_{\rm rev}^2 N H / q^2$) and the **$w$-dependent cross-term** ($\mu^T\Sigma\mu/q \propto w\,p_{\rm rev}/q$). The one-parameter heuristic $U = cH$ ignored both factors: it landed within $7\%$ on cold and warm because cold's lower $p_{\rm rev}$ and larger $w$ ($1.055$) roughly offset warm's higher $p_{\rm rev}$ and smaller $w$ ($0.368$). Reassigning cold cell labels kept cold's lower $p_{\rm rev}$ while collapsing $w$ by $8.4\times$ ($1.055 \to 0.126$), exposing the $w$- and $p_{\rm rev}$-dependence of $V_U$. **What this changes:** Do not present $U \approx cH$ as an accurate universal predictor of $V_U$; present it strictly as the crude prespecified heuristic whose miss highlights that $V_U$ also depends on $w$ and $D_{\rm ord}$.
- **Cold $w = 1.0552 > 1$:** Places the cold table just outside the $w \le 1$ minimax normalization, so minimax constants do not apply as quantitative bounds here; the unbiased HT estimators, exact floor $J$, and $V_U < J$ sufficiency remain completely valid for any $w > 0$.
- **Strongest alternative explanation / caveat:** The 8/22 calibration-to-scoring split is not probabilistically independent because the archived delay index used all 30 launches, and the MC bands measure only mask-integration error on fixed finite tables. Both caveats are already stated cleanly in [51_transfer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/51_transfer.md).

---

### 3. Closure and Placement

- **Closure:** **Yes—close G9 and the entire aperture track now** with the stated caveats and the explicit `-35.95%` miss reported. No further data studies.
- **Placement:** Keep the mask/aperture theorem, T50, and G9 **in the Supplement (SM)** (as [07f_risks.tex](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/ranksm/07f_risks.tex) already frames them). At most cite the $q \ge 4$ threshold and finite-aperture reversal in one or two sentences of the main Letter's Discussion, keeping the main Letter sharply focused on the four-site / read-$a$ glass physics (G6, G7, G8).

----Gemini Neon
