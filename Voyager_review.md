# Voyager: independent referee decision

23 December 2026. Reviewer: Claude (an AI model, not a human referee).

## Decision

**Lead with K3 (rank fluctuations in a glass), but do not submit it yet.** It is the only one of the four that says something about a real physics question using data its authors did not design. As written, it has not ruled out the ordinary explanation, a smooth elastic wave. One reanalysis can settle that.

**Ranking:** K3, then M3, P3, V3. M3 is the better finished manuscript; K3 has the better chance at PRL once repaired. This differs from the authors' handover, which keeps M3 as lead.

I found no false main theorem in the parts I read. The problems are interpretation, missing controls and reach.

## Basis of this assessment

**Mixed: reading plus my own partial replay.** I wrote separate code and did not run the authors' `reproduce.py`, because this machine has no C++20 compiler. Their manifest checker passes on both R2 packs.

| Paper | Read | Not read | Recomputed by me |
|---|---|---|---|
| M3 | Letter; SM S1–S8, S10, S11, S15, S16; parts of S12, S14 | S9, S13, rest of S12 and S14 | Exact tables n=3–48, fourth-order mode, calendar attack, restart |
| P3 | Letter; SM S1–S11, S16 | S12–S15 | Three-color search, decoder simulation, calendar attack |
| V3 | Letter; SM files 01, 02, 02b, 05, 07; part of 03 | 03b, 04, 04b, 05b, 06, 08, 10, 11 | Lower limits from stored integers, sharp example, wave control |
| K3 | Letter; SM files 01, 01b, 02, 02b, 05, 07, 07b, 07cd, 08; start of 03 | 04, 06, 06b, 07c, 07cc, 07d–07g, rest of 03 | Variance split, G8 limits with new matchings, G10 retrieval, wave control |
| R1 flow | Letter body only | Its SM | Nothing |

I read LaTeX source and extracted PDF text, and did not inspect figures by eye. Replaying stored reductions checks the arithmetic. It is not new evidence about the liquid. My plain-language summaries came before I opened the internal judgments.

## Scores

Manuscript quality, 0–2 per category:

| | Physical significance | Theory and statistics | Numerics and reproducibility | Falsifiability and limits | Clarity and reach | Total /10 |
|---|---|---|---|---|---|---|
| **K3** | 1.4 | 1.5 | 1.6 | 1.2 | 1.2 | **6.9** |
| **M3** | 1.0 | 1.8 | 1.7 | 1.7 | 1.1 | **7.3** |
| **P3** | 0.7 | 1.6 | 1.3 | 1.5 | 0.9 | **6.0** |
| **V3** | 0.8 | 1.4 | 1.3 | 1.3 | 0.7 | **5.5** |

Strict PRL score, meaning suitability as submitted today. I assume "all five letters" means these four plus R1's lead, the flow Letter; the README names only four. The odds are my rough judgment, not a calculation.

| Letter | PRL score /10 | Rough odds now | Recommendation |
|---|---|---|---|
| **K3** Ranks | **5.5** | 10–15%; perhaps 25% if the cage-relative test passes | Reject in present form, encourage resubmission |
| **M3** Mixing | **5.0** | about 10% | Not PRL; strong for PRE or J. Stat. Phys. |
| **P3** Palette | **3.5** | under 5% | Not PRL; specialist statistics or probability venue |
| **V3** Clock | **3.0** | under 5% | Do not submit; split it |
| **R1 flow** | **3.0** | under 5% | Do not submit; use as background to M3 |

## The case against K3

The measured quantities respond to any smooth displacement field shared by a region. I built one with no rearrangements: random long-wavelength plane waves plus independent noise, with half the displacement variance in the waves. Across three to four random seeds it gives Ξ = 4.9–5.5, F of at least 0.79–0.81, 88–100% retrieval and 28% reassignment loss. The cold data give 6.20, 0.902, 100% and 28.7%. So the headline numbers do not by themselves indicate glassy cooperativity. The nearest recent work, Mahajan et al., uses cage-relative displacements specifically to suppress long-wavelength motion and already reports fixed-structure correlations that grow on cooling, in two dimensions. A referee could fairly say that K3 offers a new inequality around a known effect, measured with the less suitable variable.

**Why I still choose it.** The authors' stored neighbour-relative data argue against the wave explanation. At the 64-cell scale the binary variance ratio stays at 4.90 after neighbour subtraction, against 1.00–1.05 for all eight of my wave models. In the one wave case where I computed Ξ after neighbour subtraction, it fell to about 0.7 and retrieval fell to chance. The Letter does not use this. It is not yet proof, because it concerns the binary score rather than Ξ, F or retrieval, and my waves cover only long wavelengths.

## Findings by paper

### M3: strong theorem, engineered physics

- **Importance.** The general content is the steady-state implication: for a steady mixer, binary equilibration forces macroscopic multicolor equilibration. The driven example is controlled non-equilibrium preparation. It shows the premise is needed, not that nature violates it.
- **Reconstruction.** The two mechanisms split the centered-plane variance as A(1±ρ). The one-table error is 3√3/(4πn) asymptotically, and I get 0.008614 exactly at 144 sites. The fourth-order multiplier 2/[9(n−1)²] matches my exact kernel at n = 3 and 6. The tie-coupling lower-bound proof is sound.
- **Restart.** It is compared against the correct class for *unknown but repeatable* swap schedules. With a fresh hidden schedule for each release, the rule fires on swaps 90% of the time in my test. The Letter states repeatability and includes a redraw control, so this is a limit, not an error.
- **Closest prior work.** Exclusion-versus-interchange mixing (Oliveira; Caputo–Liggett–Richthammer; Alon–Kozma–Puder; Alon 2026) and multispecies stirring.

### P3: distinct question, narrow setting

- **Distinct?** Yes. M3 asks whether collective exchange is visible; P3 asks how many labels are needed to locate it.
- **Threshold.** Both halves are consistent: kx→∞ is needed and suffices for *steady*, arbitrary, heterogeneous pair rates.
- **Three-color counter-design.** I found none. The best worst-pair error on my grid was 0.375. That is a Gaussian-limit search, not a proof.
- **Adversarial calendar.** I found one outside the admitted class. A preset, time-ordered, swap-only calendar reproduced the rotation table exactly in 96–97% of runs, and the decoder then treated it as rotations. The theorem survives because it assumes constant rates; the practical reach shrinks.
- **Loss.** Vanishing loss is harmless at any rate for erasure, but uniform resets need e = o(x). Fixed loss breaks the construction. Limits are n→∞ and x→0 with nx² bounded.
- **Finite rule.** The automatic rule's 32.3% success on one control concerns that algorithm, not all rules.

### V3: correct, but two papers in one

- **Derivation.** For regional means ordered by one clock, E D ≤ 2V, so the net between-particle share of the *residual* variance is at least 1 − 1/δ. It says nothing about total variance.
- **Replay.** I recover lower limits of 14.3% and 16.0% (δ > 1.167 and 1.190), matching the paper.
- **Surviving clocks.** A constant clock with correlated residuals; any ordered clock leaving at least that covariance share; clocks with opposite-sign regional responses; local clocks.
- **Waves.** A pure coherent wave gives a ratio near 2, so δ > 1 alone is uninformative about rearrangement. In my mixtures with noise the ratio was only 0.27–0.39, so simple partial waves do not mimic the data. The Letter already reports both a wave and a neighbour check.
- **Tracer theorem.** Better separated. It concerns constructed exchange systems and no liquid data test it.

### K3: the algebra holds

- **Split and bound.** W = Q + R and 0 ≤ Q ≤ b\*D held in 7,056 order pairs, and the bound is attained. F ≥ 1 − b\*/Ξ, so F and Ξ are nearly the same evidence and should not count twice.
- **Three-site marginals.** They are insufficient even with realizable total orders. In my check two models share every three-site law, yet after merging one has ratio 1 and the other m/3.
- **Star-union.** No violation in 4,000 random geometries. The kinetic-sphere exception applies to G6, where velocities are known, not to the archive.
- **Delay charge.** With my own matchings I get F > 0.7903 and Ξ > 3.696 (paper 0.7905 and 3.699). With uniform charging the cold result survives and both warm decisions fail, as the paper says.
- **Integrator warning.** Four cold step-halving warnings appeared on the 16-path panel and none on the later 384-velocity panel. That is reassuring, not convergence.
- **G10 bound.** Under exchangeable columns, E a^C ≤ e^(a−1), multiplied by the number of candidate delays g for selection. My replay gives 960/960 and 874/960, and 2.740 and 1.947 bits.
- **Hidden selection breaks it.** With truly independent species, silently keeping only the 10% most similar launches raises retrieval to 32%; keeping 1% gives 81%. The Letter does state "no further filtering". The archive cannot verify it.
- **Why not 960 trials.** Thirty queries share the same candidates, centering and delay. There are 32 independent panels per state. Warm panel variance is 1.30 times binomial.
- **G8 versus G10.** The 25.5% share bounds multi-recipient inputs in a hypothetical simulator. The 28.7% loss is cross-species covariance, on different structures. Either can be large while the other is small, so neither validates the other.
- **Novelty.** Berthier and Jack already split collective fluctuations into structural and fixed-structure parts, with structure giving about 35% at their T = 0.47. The new part is the rank inequality and its constraint on simulators.
- **What would change my judgment.** Cage-relative Ξ falling to about 1; no effect in a different glass former; or a trained emulator with at most one recipient per cell that matches both W and D on held-out structures.

### R1 flow Letter

The sign reversal under coarse graining is real, but the effect is about 1.5×10⁻⁴ and needed 308 million launches per arm. Its dusty-plasma example is explained by rigid rotation, which undercuts the physical claim.

## Corrections requested

None of these is a false theorem.

| # | Where | Problem | Counterexample | Correction |
|---|---|---|---|---|
| 1 | K3 Letter p. 1, title and abstract | "Must share a fluctuation" reads as glass cooperativity | The smooth-wave model above | Say the bound concerns inputs to an independent-input simulator; report the wave control |
| 2 | K3 SM p. 14 (printed S14) | Smooth displacement is conceded in one clause, without numbers | Same | Move it to the Letter with cage-relative Ξ, F and retrieval |
| 3 | K3 Letter p. 1, F > 79% | "Four distinct particles" invites a four-body reading | One correlated pair plus two passive references contributes | Put the existing disclaimer in the abstract |
| 4 | K3 Letter Eq. (5) | F and Ξ appear as two findings | F ≥ 1 − b\*/Ξ, from the same W, Q and D | Present one result and its corollary |
| 5 | P3 SM p. 35, "open questions" | Unrestricted time-dependent swaps are listed as open | My calendar, using about 14 fresh donors per color step | State impossibility for a known public mask with a fixed number of colors |
| 6 | V3 Letter p. 1, abstract | Joins two unrelated theorems | The tracer result has no liquid test | Split the paper |

## Three requested items

- **Most useful missing proof.** A version of K3's reach bound that allows a smooth shared field: bound the regional variance left after removing long-wavelength modes, then show local inputs with one recipient per cell cannot supply it. This would turn the main objection into a theorem. Item 5 is the easier second proof.
- **Cheapest decisive experiment.** Recompute Ξ, F and retrieval with cage-relative displacements on the *existing* G6, G8 and G10 trajectories, beside a matched elastic null. No new dynamics are needed, but the replay pack holds only reductions, so the raw trajectories are required. If cold Ξ falls to about 1, I would switch the lead to M3.
- **A circular experiment.** The handover's proposal to program occupied sites with matched turns and swaps, then compare color tables. It would validate the detector, but the collective exchange is put in by hand, so it cannot show that natural mixing contains it.

## Next steps

1. **Freeze the cage-relative protocol first.** Fix the neighbour definition, cells, delay and pass mark before computing. These trajectories have been seen already, so call this a robustness check.
2. **If it passes, confirm on a new glass former** with fresh structures. A polydisperse soft-sphere liquid is a good choice. Compare states at matched relaxation stage; the present cold and warm states are not matched.
3. **Then test one trained stochastic emulator** against W and D together on held-out structures. This is what would make K3 matter to people outside the project.
4. **Send M3 separately** to PRE or J. Stat. Phys., after a specialist in interchange processes checks the steady theorem.
5. **Fold P3's threshold into a longer M3 companion** with the calendar impossibility result. Split V3: its clock bound becomes background to K3, and the tracer theorem a technical note.
6. **Stop adding internal scoring rounds.** The next useful reader is a human glass physicist.

## Literature and read depth

I read no primary paper in full.

- Berthier and Jack, PRE 76, 041509 (2007), [arXiv:0706.1044](https://arxiv.org/abs/0706.1044): abstract and selected passages.
- Mahajan, Harrowell and Pica Ciamarra (2026), [arXiv:2610.38375](https://arxiv.org/abs/2610.38375): abstract and keyword-selected passages of the full text.
- Alon (2026), [arXiv:2610.22151](https://arxiv.org/abs/2610.22151), and Alon, Kozma and Puder, [arXiv:2311.02505](https://arxiv.org/abs/2311.02505): abstracts.
- Multispecies stirring, [arXiv:2307.05111](https://arxiv.org/abs/2307.05111), and long-wavelength fluctuations in 2D, [arXiv:1905.13593](https://arxiv.org/abs/1905.13593): search extracts only.
- Known only through the manuscripts' citations or general knowledge: Oliveira; Caputo–Liggett–Richthammer; Widmer-Cooper et al., PRL 93, 135701; Jung et al., PRL 130, 238202; Dunleavy et al., Nat. Commun. 6, 6089; Donati et al., PRE 60, 3107.

My novelty judgments are therefore provisional.
