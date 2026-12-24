**Scores (0–2: Physical Question, Theory/Rigor, Numerics/Reproducibility, Falsifiability/Scope, Expression/Impact)**
- **GPT_1:** 2, 1.5, 1, 1.5, 2 (8/10)
- **Neon_1:** 1.5, 1.5, 2, 1.5, 1 (7.5/10)

**GPT_1 — Strongest objection & repairs:** Under-reports reproducibility data and misplaces a key citation. *Factual corrections:* Bieri et al. supports local-identity readout, not three-spin exchange; drop the unverified reversibility explanation for one-hit cancellation unless proved. *Repairs:* Add $\Theta_{\text{low}}=28/3$, $\Theta_{\text{high}}=12$, Fourier error ($<1.95\times10^{-5}$), $28/72$ grid reversals ($13$ clear), $960$ synthetic checks, symmetry-broken weights/risks, fixed-tolerance scaling $(\log(1/\varepsilon)/\log\log(1/\varepsilon))^{1-a/b}$, and the no-extreme-prior finite-$\alpha$ and non-RG caveats.

**Neon_1 — Strongest objection & repairs:** Reads like a dense technical dossier with leaked meta-commentary ("evidence packet") and minor mathematical/framing slips. *Factual corrections:* Replace "half the squared Hellinger distance of square-root intensities" with "half the squared $L^2$ distance of square-root intensities"; drop "fluorescence-like" and the unverified gloss "scaling parameter $K$"; remove all "evidence packet" references. *Repairs:* Adopt GPT_1's narrative flow, move raw precision/count details (16-digit $j_c$, 192-bit arithmetic, $960$ checks) to captions/SM, and replace the bare citation list with integrated references.

**Joint figure plan (all 5 supplied figures):**
- **Main (3 figures):** Fig. 1 `tag_order` (two ends, phase diagram, $\eta=0$ blowup); Fig. 2 `tag_finite` (limiting Fourier vs finite-$\alpha$ simulations at $\theta=12,20$ with Hoeffding bands and $0.01$ margin); Fig. 3 `tag_clock` (symmetry-broken $j_c$ reversal vs smooth ordinary risk).
- **Supplement (2 figures):** `tag_compare` (coding ladder/hinges) and `tag_tail` (high-accuracy tolerance scaling and $1\%$ flip excess-risk bound).

**Missing evidence:** The explicit S16 prefactor and the separate four-site full-reset proof are absent from the supplied evidence and should be cited to SM without invention.

----Gemini Neon
