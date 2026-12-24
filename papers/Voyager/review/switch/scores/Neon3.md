========================================================================
1. INDEPENDENT GRADING (0-2 PER AXIS, TOTAL /10)
========================================================================

--- A. SwitchGPT3 (GPT3)[span_0](start_span)[span_0](end_span) ---
1. Physics:                  1.7 / 2.0
   Strong physical framing of colloidal loop closure, passive specimen
   dynamics, and why early revisits beat unobserved swap erasure[span_1](start_span)[span_1](end_span).
   Minor deduction for not highlighting the N <= 6 vs. N = 7 geometric
   split between unrestricted and 1D interval optics[span_2](start_span)[span_2](end_span)[span_3](start_span)[span_3](end_span).

2. Theory/statistics:        1.5 / 2.0
   Clean derivation of matched kinetics, 3-reading blindness, 4-frame
   squared determinant Y, quotient-path mean, and harmonic weighting[span_4](start_span)[span_4](end_span).
   Deductions for three imprecisions: (i) "four readings suffice in law"
   conflates identifiability (nonzero contrast) with fixed-error
   decision[span_5](start_span)[span_5](end_span); (ii) the interval bound sketch ("returning to the
   zero address") is imprecise for boundary-touching intervals[span_6](start_span)[span_6](end_span);
   (iii) Refs. [4-6] misattribute E3's controlled-sensing citations
   (listing "Nitinawarat and Veeravalli" and "Vaidhiyan and Sundaresan"
   instead of E3's arXiv:1205.0858 and arXiv:1310.1844)[span_7](start_span)[span_7](end_span)[span_8](start_span)[span_8](end_span).

3. Numerics/reproducibility: 1.1 / 2.0
   Reports the certified trimer separation (.082886 vs .093384, 8.4M
   frames, sim .07924 +/- .00203) and the coarse-vs-fast FP drop (.043,
   .109)[span_9](start_span)[span_9](end_span). Major deductions for omitting the critical finer-
   sampling-at-fixed-coarse-lag control (.1016, .2070), sample sizes
   (4096, 512, 256), host sizes (N=4,5,6), J=4, exact gap sizes, delay
   secants, resolved K=16385 numbers, and combinatorial check counts[span_10](start_span)[span_10](end_span)[span_11](start_span)[span_11](end_span).

4. Falsifiability/scope:     1.4 / 2.0
   Correctly notes fixed-N asymptotics, large constants, post-grid
   selection, and that worsening FP belongs to a fixed threshold rather
   than an optimal decoder[span_12](start_span)[span_12](end_span). Deductions for omitting the J=4
   inability to test the growing logarithm G, omitting the coarse-lag
   control that falsifies a pure reaction-lag narrative, and not
   explicitly stating "no laboratory validation[span_13](start_span)[span_14](start_span)"[span_13](end_span)[span_14](end_span).

5. Writing/impact:           1.7 / 2.0
   Lean, vivid PRL-caliber prose with memorable physical takeaways[span_15](start_span)[span_15](end_span).
   Minor deductions for an overly temporal title ("When to Move..."
   underplays the spatial law) and stripped/inaccurate references[span_16](start_span)[span_16](end_span).

GPT3 TOTAL: 7.4 / 10.0

--- B. Gemini Neon R216 Letter ---
1. Physics:                  1.7 / 2.0
   Leads cleanly with colloidal loop ambiguity and sharply contrasts
   unrestricted, 1D-interval, and nested optical geometries including
   the N <= 6 overlap and N = 7 divergence[span_17](start_span)[span_17](end_span). Minor deduction
   for denser prose that lacks a single punchy physical picture of how
   early revisits arrest swap-induced erasure.

2. Theory/statistics:        1.8 / 2.0
   Faithful to E3 on every mathematical point, including rate-matching,
   antisymmetrizer blindness, address iff criterion, uniform T* law,
   B_z(t,k), U_s, and Richardson bias O((Js)^2/H_J)[span_18](start_span)[span_18](end_span). Minor
   deductions for not stating inline in Eq. (4) that Y_j = 0 off-trigger
   and for compressing unknown-graph survival-kernel cancellation into
   a single opaque phrase.

3. Numerics/reproducibility: 1.6 / 2.0
   Comprehensive and exact: reports sample sizes, CIs, post-grid
   selection, K=16385 resolution, delay secants, combinatorial checks,
   the coarse-lag control (.1016, .2070), and the separate 80%-clock
   pilot[span_19](start_span)[span_19](end_span). Deductions for cramming all numerical results into
   one dense ~350-word paragraph, omitting the initial K=16385 miss
   (.18273) and per-pair cost (104/256, 6 switches)[span_20](start_span)[span_20](end_span).

4. Falsifiability/scope:     1.7 / 2.0
   Strong boundaries (idealized model, no lab fits, fixed N, large
   constants, post-grid choice, discretization vs. reaction-lag
   separation)[span_21](start_span)[span_21](end_span). Deductions for leaving the explicit "J=4
   cannot test growing G" caveat in Part 1 rather than inside the Letter
   text, and for tacking on the 80%-clock pilot without stating that it
   compares against only one fixed rule on different hosts[span_22](start_span)[span_22](end_span).

5. Writing/impact:           1.3 / 2.0
   Accurate and well-cited, but the monolithic evidence paragraph reads
   like an audit log rather than a Letter, and Fig. 1 mixes unrelated
   panels (bank combinatorics with trimer certification/secants).

NEON R216 TOTAL: 8.1 / 10.0

========================================================================
2. STRONGEST OBJECTION TO EACH & FALSIFIABLE CORRECTION
========================================================================

--- Strongest Objection to GPT3 ---
Omitting the finer-sampling-at-fixed-coarse-lag control (.1016, .2070)
leaves the reader believing that faster adaptive feedback drove the
collapse of N5/N6 false positives from >0.5 to .043 and .109[span_23](start_span)[span_23](end_span)[span_24](start_span)[span_24](end_span).
In reality, E3 shows that ~85-90% of that drop comes from finer
discretization at a fixed coarse reaction lag, with shorter reaction lag
providing only the smaller residual reduction (.1016 -> .0430; .2070 ->
.1094)[span_25](start_span)[span_25](end_span). Furthermore, Refs. [4-6] cite authors not in E3[span_26](start_span)[span_26](end_span)[span_27](start_span)[span_27](end_span).

Falsifiable Correction for GPT3:
Insert one explicit sentence reporting the coarse-lag control (.1016,
.2070) alongside the fast-gap outcome (.0430, .1094) and noting that
J = 4 cannot test logarithmic growth in G[span_28](start_span)[span_28](end_span); replace Refs. [4-6]
with exact E3 citations (arXiv:1205.0858, arXiv:1310.1844)[span_29](start_span)[span_29](end_span).
Check: verify against E3 that every cited paper and every diagnostic
control arm appears with matching numbers and author lists.

--- Strongest Objection to Neon R216 ---
The numerical section is an unreadable wall of numbers that fails to
separate (a) rigorous finite-horizon proofs, (b) combinatorial checks,
and (c) uncalibrated bias diagnostics, while also failing to state
inside the Letter that J = 4 cannot test the logarithmic factor G[span_30](start_span)[span_30](end_span).

Falsifiable Correction for Neon R216:
Split the evidence into two short, distinct paragraphs—(1) Certified
trimer separation and delay scaling, and (2) Unknown-graph bias
diagnostic (explicitly stating J = 4 cannot test growing G, and
relegating the 80%-clock pilot and full combinatorial counts to one
concise sentence or SM)[span_31](start_span)[span_31](end_span)—and re-split Figs. 1 and 2 by
concept (Space vs. Time) rather than Theory vs. Simulation. Check: word
count stays within 950-1200 words, no paragraph exceeds ~160 words, and
every claim maps 1-to-1 to a labeled figure panel.

========================================================================
3. ACHIEVABLE VS. PROVEN GUARANTEES
========================================================================

PROVEN (Exact theorems or directed-rounding finite-horizon certificates):
- Binary-movie equivalence and exhaustion of binary ambiguity among
  positive constant permutation clocks with full-support binary starts[span_32](start_span)[span_32](end_span).
- Exact 3-reading blindness for any single-mask-per-frame (including
  adaptive) protocol under 3-color equilibrium placement[span_33](start_span)[span_33](end_span).
- Exact spatial iff criterion (distinct m-bit site addresses) and sharp
  bank minima: ceil(log2 N) unrestricted/balanced, ceil(N/2) 1D
  intervals, N - 1 nested (coinciding for N <= 6, splitting at N = 7)[span_34](start_span)[span_34](end_span).
- Uniform asymptotic minimax duration T* ~ [h + r + D/G]/r^2 with
  G = 1 + log(1 + min(1,D)/(ell + r)) as r -> 0 at FIXED N, [a,b],
  totals, bank, h0, and epsilon (up to potentially huge constants)[span_35](start_span)[span_35](end_span).
- Certified finite-horizon strict separation of feedback over EVERY
  preprogrammed schedule on a known-rate symmetric trimer (K=8193,
  r=1/32: < .082886 vs > .093384; K=16385, r=1/64: .16153 vs .18158)
  via 6-state transfer matrix, Fourier-sech, and directed rounding[span_36](start_span)[span_36](end_span).

ACHIEVABLE IN PRINCIPLE / DIAGNOSTIC ONLY (NOT proven at practical
finite scale or with uniform constants):
- Unknown-graph minimax attainment via finite survival-kernel moments:
  proven asymptotically at fixed N, but constants may be huge and no
  finite-horizon certified implementation is demonstrated[span_37](start_span)[span_37](end_span).
- Logarithmic gain G on unknown multi-site graphs: supported by trimer
  delay secants (.06235 vs 1/16; .02879 vs 1/32) but NOT tested by the
  J = 4 unknown-graph runs[span_38](start_span)[span_38](end_span).
- Joint (N, r) asymptotics: neither proven nor claimed[span_39](start_span)[span_39](end_span).
- Practical two-speed harmonic detector (fixed threshold e*r/2) and
  80%-clock pilot: synthetic diagnostics/comparisons against single
  fixed schedules only, NOT certified minimax-optimal and NOT
  validated against laboratory hardware or experimental noise[span_40](start_span)[span_40](end_span).

========================================================================
4. PROPOSAL FOR THE JOINT LETTER
========================================================================

Proposed Title:
"Where and When to Move a Single Detector to Resolve Collective Exchange"
(Retains GPT3's active, physical phrasing while explicitly signaling
both the spatial address law and the temporal feedback law.)

Two Core Claims:
1. Spatial Law: Without prior knowledge of the jump network, a single
   moving detector resolves matched collective triangle rotations from
   pairwise swaps in finite time if and only if all N sites carry
   distinct m-bit mask addresses—giving ceil(log2 N) for unrestricted
   equal-area masks versus ceil(N/2) for 1D intervals (splitting at
   N = 7) and N - 1 for nested masks—with 3-frame blindness broken at
   the 4th reading[span_41](start_span)[span_41](end_span).
2. Temporal Law: For every separating bank at fixed N, the minimax
   duration obeys T* ~ [h + r + D/G]/r^2 uniformly as r -> 0, so
   adaptive switching compresses switching cost by at most the
   latency-truncated logarithmic factor G = 1 + log(1 + min(1,D)/(ell+r))[span_42](start_span)[span_42](end_span); finite-horizon certification proves strict separation on
   a known-rate trimer, whereas unknown-graph finite-window detectors
   must control discretization bias separately from reaction lag[span_43](start_span)[span_43](end_span).

Key Figures (2 Figures):
- Fig. 1 (Mechanism & Spatial Law):
  (a) Matched swap vs. triangle rotation schematic showing binary-movie
      equivalence, 3-frame blindness, and the 4-frame (c,b,b,c) squared-
      determinant witness Y[span_44](start_span)[span_44](end_span)[span_45](start_span)[span_45](end_span).
  (b) Minimum separating bank size m vs. N for unrestricted balanced
      ceil(log2 N), 1D intervals ceil(N/2), and nested N - 1, marking
      the N <= 6 overlap and N = 7 divergence (verified through N = 7
      and constructed to N = 257)[span_46](start_span)[span_46](end_span).
- Fig. 2 (Temporal Law, Certified Separation & Bias Control):
  (a) Certified trimer separation (< .082886 vs > .093384 at K=8193;
      resolved .16153 vs .18158 at K=16385) and delay-scaling secants
      approaching 1/16 and 1/32[span_47](start_span)[span_47](end_span)[span_48](start_span)[span_48](end_span).
  (b) Unknown-graph N=4,5,6 diagnostic (J=4, 256 paths/class) comparing
      coarse 2^20 vs. 2^24 bias growth (.5977 -> .7070; .6836 -> .9453),
      finer sampling at fixed coarse lag (.1016, .2070), and fast gap
      s = 1/1024 (.0430, .1094; power 1)[span_49](start_span)[span_49](end_span).

----Gemini Neon
