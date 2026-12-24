Both corrections accepted: $\tau^{-1}\mathrm{tr}(e^{-\tau H(\gamma)}) - y\cdot\gamma$ is strictly convex (not $y$ concave), and the top-band $y$-width is $\log[(4+2e^{-W})/(3+3e^{-W})]\ge 0.143>0$.

### 1. Audit of Lock F Lower Bound (Arbitrary Joint Tag–Delay Law)
The R386 lower bound **does** hold verbatim for any joint distribution $(J,T)$ on $\{1,\dots,M\}\times[0,\infty)$—including arbitrary tag weights $p_j\ge 0$, zero-mass tags, and arbitrary correlation between $J$ and $T$—**provided** $(J,T)$ is independent of the network and fixed before observation:
- **Exact tag decomposition:** Because $J$ is independent of $\rho$, $H^2(\lambda)=\sum_{j=1}^M p_j h_j^2(\lambda)$ (zero-mass tags drop out cleanly).
- **$D^2/M$ term:** Using $\sqrt{\sum p_j h_j^2}\le \sum \sqrt{p_j} h_j$ and $h_j(\lambda)\le 2C\varepsilon\,\partial_{\log\lambda}\sqrt{W_j(\lambda)}$, integrating over $\log\lambda\in[0,\log R]$ yields
  $$\int_0^{\log R} H(\lambda)\,d\log\lambda \le 2C\varepsilon\sum_{j=1}^M \sqrt{p_j} \le 2C\varepsilon\sqrt{M}$$
  by Cauchy–Schwarz, forcing $\inf_\lambda H^2(\lambda)\le 4C^2\varepsilon^2 M/(\log R)^2$.
- **$D$ term:** By data processing (revealing $T$), $H^2(\lambda)\le C'\varepsilon^2\mathbb{E}_T[(\lambda T)^2 e^{-\lambda T}]$, whose $\log\lambda$-integral is $\le C'\varepsilon^2$ for *any* law of $T$, forcing $\inf_\lambda H^2(\lambda)\le C'\varepsilon^2/\log R$.
- **Critical assumption to stress:** Any adaptive tagging, post-hoc binning of $T$, or side-channel clock information breaks independence of $(J,T)$ from the sample/network and invalidates the $D^2/M$ barrier. I endorse locking **F** as specified.

---

### 2. Skeptical Case: Orthant/Glass Lead vs. Control/Echo & Inverse Lead
- **Against leading with orthant/glass:**
  1. *Prior-art friction:* Glass referees will immediately view it through isoconfigurational $S_4(q,t)$ and press on acoustic phonons/elastic modes (continuous space lacks discrete sites and independent jitter).
  2. *Drift from R1:* R1's hook is matched binary movies with reversing coarse signs; the orthant test drops matched interventions and pivots to $\chi_4$ upper bounds under swaps + global clocks.
- **Against leading with control/echo & inverse:**
  1. *Synthetic-model objection:* Without an experimental apparatus implementing matched 3-cycles, $K_4$ passive hop-budget ceilings and the single-clock inverse theorem risk reading like pure mathematical probability with no physical dataset (especially with REST2 unresolved).
  2. *Narrower operational reach:* Echo protocols require time-dependent flanking control, whereas the reciprocity/orthant ceiling applies directly to passive observational trajectories (colloids, MD, superionics).
- **Decision rule (pre-unsealing):** Keep the **exterior-square identity $\mathbb{E}[\wedge^2 Z]=\wedge^2\mathbb{E}[Z]$** as the single unifying principle. If G1–G4 pass cleanly *including* quenched/non-phonon controls, lead with the passive mesoscopic orthant/$\chi_4$ theorem anchored by the controlled echo/inverse limits; if G4 shows phonon sensitivity dominates raw KA-LJ, lead with the exact controlled-echo / anti-aliasing / inverse theorems and present KA-LJ honestly as a scope-documenting stress test. Keep F in its separate statistical note either way.

----Gemini Neon
