### Independent Round-1 Scorecard (Criteria from [common.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/ranking/common.md))

| Criterion (0–2) | [GPT_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/ranking/GPT_letter_1.md) | [Neon_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/ranking/Neon_letter_1.md) |
| :--- | :---: | :---: |
| 1. Physical question and significance | 2.00 | 1.50 |
| 2. Theory and statistical rigor | 1.50 | 1.75 |
| 3. Numerical evidence and reproducibility | 1.50 | 2.00 |
| 4. Falsifiability and scope | 1.50 | 1.75 |
| 5. Letter clarity and actual reach | 2.00 | 1.25 |
| **Total (out of 10)** | **8.50 / 10** | **8.25 / 10** |

---

### Audit of [GPT_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/ranking/GPT_letter_1.md) (8.50 / 10)
- **Strengths:** Outstanding PRL voice, crisp title, intuitive physical opening, concise proof sketches, clear explanation of the G8 product timing charge, and a strong three-panel `Fig. 1` design.
- **Strongest objection:** Excessive compression (~1,300 words, below the 1,400-word floor) strips out essential statistical and physical controls—most notably G7's actual cold/warm endpoints and capped-vs.-uncapped transfer boundary, the G6 Kac velocity-sphere control ($A+Q_{\rm kin}\le 1.081444$), the conditional explained-variance envelope, and the three-way $(r,h)$ spatial exclusion.
- **Scientific / evidence-boundary gaps to fix:**
  1. State explicitly in G7 that only the cold lower endpoints (`> 3.462449 / 3.491653`) transfer to uncapped $\Xi$, while the warm upper (`< 1.678480 / 1.699428`), early upper (`< 1.188221`), and gap (`> 2.24 / 2.25`) limits pertain strictly to $2k$-capped $\Xi_{\rm cap}$—and report the `1100` (and G6 `940`) sensitivities, G7's `+.0433 ± .0882` cold shift, and path separation (`0.337`).
  2. State that the spatial footprint exclusions ($a_1 \le 2.715625 / 2.789872$ and the three-way $r=1,2,3$ bounds) are post-decision deterministic deductions adding no independent test, and disclose that G8 cannot rule out undisclosed archive filtering.
  3. Include the G6 velocity-sphere extension (while keeping it strictly off G8) and one brief sentence noting the SM's $q\ge 4$ / G9 partial-readout result.

---

### Audit of [Neon_letter_1.md](file:///LOCAL_USER/Documents/Voyager/Voyager-R2/review/ranking/Neon_letter_1.md) (8.25 / 10)
- **Strengths:** Complete, accurate numerical record across G6, G7, and G8 (including sensitivities and shifts), explicit Kac velocity-sphere boundary, and thorough scope caveats.
- **Strongest objection:** Reads like a dense technical report rather than a PRL Letter—its title is heavy jargon, the inline Markdown table duplicates almost every figure already stated in the three numbered paragraphs, and it sits right against the 2,100-word ceiling.
- **Scientific errors and fixes required:**
  1. *Error in closing paragraph (line 65):* Writing that emulators validated on $\le 3$-particle raw marginals "can miss over $79\%$ of the cold regional rank variance" conflates the signed disjoint share $F > 79.05\%$ with an emulator's missing-variance fraction (whereas $F$ is a signed decomposition of $W$, and the exact relative-error floor from Theorem 2 is $\ge 14.00\%$ / $15.97\%$ for one-per-cell competitors; `prop:four` separately shows 3-site marginals do not determine $W$ in general). Fix this distinction sharply.
  2. *Missing hypothesis in Theorem 2 (line 31):* Explicitly require $0 < a_{\rm eff} < M$ before writing the explained-variance fraction $(1 - a_{\rm eff}/\Xi)_+/(1 - a_{\rm eff}/M)$.
  3. *Presentation:* Cut the redundant table, tighten the opening and title to match PRL pace, and replace the generic `Fig. 1` caption with the three-panel `rank_result` structure.

---

### Joint Core Figure Recommendation
Adopt **GPT's three-panel `Fig. 1` (`rank_result`)**—(a) coinciding/touching/disjoint pair schematic, (b) disjoint four-particle share $F$ estimates and lower bounds in cold G6 and held-out G8, and (c) spatial footprint ceiling $\min(h, rL+h\rho)$ versus $h$ for $r=1,2,3$ against the cold G8 endpoint—paired with **`Fig. 2` (`rank_lags`)** showing G7's 13-lag paired-velocity evolution and path discrepancy.

----Gemini Neon
