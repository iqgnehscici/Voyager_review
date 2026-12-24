### Decision: **ACCEPT (as a supporting technical note)**

I accept the scientific and mathematical content of `timing/Timing.pdf` (SHA-256 `737670c59fc73ca6b6da4a3a3b8f19a4d0555f014e86b042295dec901efa6f15`, as recorded in [technical_pair.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/audit/technical_pair.sha256)) as a supporting technical note within its declared scope.

**What I read / did not read:** I read [technical_pair.sha256](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/audit/technical_pair.sha256) and all 15 pages (lines 1–1151) of the compiled text extract [text.txt](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/build/pages/Timing/text.txt) (SHA-256 `eeafad8596ff2e34ac278e5e56fa00b471701de64976f205007b19c29995ca7e`). No garbled notation required consulting `timing/Timing.tex`. I did not visually inspect the rendered PDF or Figure 1, did not independently re-execute any code or numerical enclosures, and did not read any other files (including G7).

---

### Independent Verification of Core Claims

1. **Logic of the detectable sign (Sec. 1–2, 7.2):**
   - **Undetectability of $\operatorname{sgn}(u)$:** The site reflection $(i,j)\mapsto(-j,-i)$ fixes every color class $i-j\bmod 3$ while swapping up and down triangles, so $P_{x,u}$ and $P_{x,-u}$ have identical whole-table movies; only $u^2$ is observable (leading Hellinger scaling $u^4 C(z)$). The local side-6 area contrast (`.45540, .51781, .59401` for $u=-1,0,1$) cleanly confirms that sign blindness is an artifact of the symmetric three-color coarse graining rather than erasure by the dynamics.
   - **Sign of the cubic scalar $b$:** Eq. (4)–(6) ($\Delta\mathbb{E}M^{\otimes 3}=b(I-\Pi)$, $-\Delta\kappa_3(D)=4b$, $\Delta\operatorname{Cov}(D,A)=\frac{4}{3}b=3au^2+O(axu^2)$) are exact. Under an independent exponential delay of rate $s>0$, the Schur-complement identity in Sec. 2.4 rigorously proves nonnegativity, monotonicity, and convexity of the *delay-averaged* $b$ in $u^2$ (strictly positive off finitely many $s$). Crucially, the note explicitly states that positivity at every *fixed* delay does not follow from the resolvent argument, reports the 29 numerically unresolved fixed-delay cases out of 204, and ensures Eq. (17) remains valid even at a possible zero of the cubic response.

2. **Leading asymptotics across weak and bounded exposures (Sec. 1, 3–6, 7.1):**
   - **Small-exposure regimes ($0<x\le x_0$):** All three regimes of Eq. (1), $H^2(P_0,P_1)\asymp \frac{a}{(1+m)(1+a)}\asymp\min\{nx^2,x,(nx)^{-1}\}$, are verified. The lower bound via $Y=(D-\mathbb{E}D)(A-\mathbb{E}A)$ with $\mathbb{E}Y^2\le C(1+m)(a+a^2)$ is tight in order; the upper bound via the path-regularized measure $\tilde{P}_u$, disjoint-patch binomials, and degree-2 moment cancellation handles all boundary terms and $a\ge 1$ truncations cleanly.
   - **Optimal scale $x=z/\sqrt{n}$:** The limiting efficiency $C(z) = z^3\mathbb{E}[h(R^*)^2]/576 = \operatorname{Var}(\mathbb{E}[N_+\mid R^*])/(256z)$, the covariance projection $C_A(z)=z/[256(1+4z^2)]$ (peak $1/1024$ at $z=1/2$), and both global upper envelopes $C(z)\le z/128$ and $C(z)\le 5/(768z)$ (from $\sum_i d_i^+ = -(2D^++D^-)/3$ with squared-coefficient sum $5/3$) are exact. The rational enclosure $.00174699880117 < \max_z C(z) < .00174701625805$ on $[.386028,.390027]$ yields the stated $\approx 470.05\sqrt{n}$ common-delay cost at 10% equal-prior error (vs. $840.90\sqrt{n}$ for covariance alone), and the adaptive-exposure affinity bound $(1-C/\sqrt{n})^B$ confirms $o(\sqrt{n})$ launches have vanishing TV.
   - **Later exposures ($0<x_0\le x\le H^*$):** The Edgeworth expansion (16) and Hellinger limit (17) establish $H^2(P_0,P_u)=O(1/n)$, closing the proof that no fixed positive delay beats $x\sim z/\sqrt{n}$.

3. **Ratio vs. absolute sensitivity and numerical checks (Sec. 5.3, 7.3):**
   - The note sharply separates **absolute one-launch efficiency** ($\sqrt{n}H^2 \to u^4 C(z)$) from relative/projected score performance: the full score recovers non-Gaussian defect information beyond the covariance projection, while the cubic skewness of $D$ alone has $O(1)$ shift against $O(m^3)$ variance and thus zero limiting efficiency at the $\sqrt{n}$ scale.
   - At $\ell=768, z=0.5$ (`8,388,608` releases/arm), the prespecified score clears its $[0.5,1.5]$ target window (`.0016134 [.0011209,.0021953]` vs. `.00165348`), and the text candidly notes that the full-score and covariance intervals overlap so no finite efficiency ordering is claimed from that run.

---

### Scope Reservations (Not Blockers)
All limitations are transparently declared: the $\approx 470\sqrt{n}$ constant applies strictly to one prescribed symmetric three-color painting, one endpoint per fresh launch, a known common exposure, and two specified generators (without unknown swap nuisances, missing assignments, or experimental trajectories).

----Gemini Neon
