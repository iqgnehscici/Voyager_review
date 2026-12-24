### Audit of G10 Outcomes, Amendment, and Role in K

I inspected only [53_duo.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/53_duo.md), [53a_integer.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/protocol/53a_integer.md), [duo_fix.diff](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/audit/duo_fix.diff), [duo_audit.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/duo_audit.py), [decisions.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/duo/decisions.json), [audit.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/duo/audit.json), and [summary.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/duo/summary.csv) (no shell, edits, or web).

#### 1. Technical Audit and Independent Hand Derivation

- **Amendment & audit soundness:** The [duo_fix.diff](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/audit/duo_fix.diff) patch replaces only the auxiliary `int64` `W` diagnostic in `check_dense()` with unbounded Python integers before any export or scoring, leaving inputs, keys, scores, and rules untouched. [duo_audit.py](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/code/duo_audit.py) independently verifies all 1,280 panels, zero row/column sums, exact rational `p_exact`, `p_cos`, `AB`, `delta`, `z`, all five contrasts A–E, and rational `atanh` enclosures of both bit bounds. No coding or arithmetic error was found.
- **Independent derivation of the cold bound (`044`, $S=32$, $L=30$, $g=169$, $\alpha=1/40$):**
  For $\hat p=1$, $\mathrm{kl}(1\|q)=-\ln q$, so $32\,\mathrm{kl}(1\|q)=\ln 40\approx 3.688879454$ gives
  $$p_{\text{low}}=40^{-1/32}=e^{-0.115277483}\approx 0.891118839,$$
  matching [audit.json](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/duo/audit.json) (`2227797098301/2500000000000 = 0.8911188393`) and truncating to **`0.891118`**. With $n=30p_{\text{low}}\approx 26.73356518$ and $\ln n=\ln 30-\frac{\ln 40}{32}\approx 3.28591990$,
  $$\frac{n\ln n-n+1-\ln 169}{30\ln 2}\approx \frac{87.8443538-25.7335652-5.1298987}{20.7944154}\approx 2.7402015,$$
  truncating downward to **`2.740201` bits**—exact to all six decimals.
- **Diagnostic highlights in [summary.csv](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/results/duo/summary.csv):**
  - Cold $m=4$ achieves **960/960** ($p=1$, $Z=18.96$, cross-species share $28.69\%$), and $m=8, 16$ also hit 960/960; warm $m=4$ hits **874/960** ($p=0.9104$, $1.947407$ bits $>1$), rising to 960/960 at $m=8$.
  - Negative controls are spotless: initial speed at $m=4$ gives $p=0.025$ (cold) and $0.0406$ (warm), while far shifts give $p=0.0208$ ($Z=-3.54$) and $0.0365$ ($Z=-0.40$). Note that the negative cold `far` $Z$ is an expected physical consequence of zero-sum rank conservation across the periodic box (local positive A–B correlation induces weak anti-correlation half a box away), not a defect.
  - Steric exclusion is cleanly exposed: at $m=32, \text{none}$, `cells = 0` forces $p=1/30$, whereas a 1-cell `near` shift immediately recovers $p=0.399$ cold ($Z=8.67$, 23.4 contacts) and $0.206$ warm ($Z=5.92$).
- **Scope discipline:** Emphasize explicitly that the independent statistical unit is **$S=32$ starts**, not $960$ queries; the bit bounds apply to the **entire $g$-time regional movie** averaged over these 32 fixed starts (not a single frame, nor equilibrium-sampled starts) under conditional iid launches and no start-level filtering.

#### 2. One-Paragraph Link from $\Xi$ to G10

While $\Xi=\mathbb{E}W/\mathbb{E}D$ bounds the minimum **multi-particle footprint** of any independent pre-ranking simulator across all particles—ruling out single-particle-per-cell sources by $\ge 14\%$ error and requiring $r\ge 2$ sources to explain $\ge 25.53\%$ of regional variance—the cross-species identity $W_{\text{paired}}=W_A+W_B+\frac{4}{L-1}\operatorname{tr}(S)$ isolates the exact component of $W$ invisible to every single-species law. Holding the entire species-A and species-B fields intact preserves $W_A$, $W_B$, all single-species multi-particle rank correlations, marginal propensities, and $D$, yet hides which B launch belongs to which A launch. Using $S_{ij}=c_i\cdot d_j$ to blindly re-identify paired trajectories converts this cross-species excess into a model-free lower bound on the per-launch mutual information between the two species' regional rank movies: at $4^3$, the cross-species coupling is not a faint statistical residual ($\approx 28.7\%$ of cold $W$), but carries $>2.74$ bits/launch (cold, 960/960 recovery) and $>1.94$ bits/launch (warm, 874/960) of trajectory-specific shared information, whereas initial velocities and half-box shifts stay at chance.

#### 3. Placement in K and Priority Risks

- **Keep K centered on simulator restrictions:** Do **not** displace Theorem 1/2 ($\Xi$, $F$, $4/17/58$). G10 and $\Xi$ are complementary, not redundant: even a purely local A–B dimer model ($r=2, h=2$) could achieve 100% blind retrieval and $>2$ bits of mutual information without approaching the large-footprint exclusion ($r=2$ ruled out up to $h\le 57$) proved by $\Xi$. Give G10 **one crisp paragraph in the Letter** (referencing the exact identity, 960/960 & 874/960, $>2.74$ / $>1.94$ bits, and controls) plus a dedicated SM section and compact scale/control table, without bloating the 4-page structure.
- **Priority risks to check and cite accurately:**
  1. **Dunleavy, Wiesner, Yamamoto & Royall (*Nature Commun.* 2015):** Measures mutual information between *local initial structure* and subsequent mobility; explicitly distinguish their structure-to-dynamics MI from our *fixed-structure, isoconfigurational* A-to-B dynamical fluctuation MI.
  2. **Binary-mixture dynamic heterogeneity precedents** (Kob & Andersen 1995; Berthier & Jack 2007; Jung, Biroli & Berthier 2023; Mahajan, Harrowell & Pica Ciamarra 2026): Co-localized A–B cage rearrangements are well known, so claim novelty strictly for the exact finite-sample permutation/variational bit bound and blind-retrieval separation at invariant single-species laws—not for the existence of A–B dynamical correlation.
  3. **Standard information-theoretic tools:** Donsker–Varadhan variational bounds and Hoeffding binary-KL inversion are classical; pinpoint the exact row-stochastic permutation MGF bound $\mathbb{E}_Q[a^C]\le \sum_{k=0}^L (a-1)^k/k!$ as the specific finite-sample device.

----Gemini Neon
