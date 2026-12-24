# Voyager_review

Independent review of the Voyager manuscripts and a computational test of K3 in a binary hard-sphere glass former.

**Snapshot of 24 December 2026.** The two main test panels are complete. The separate 4,700-particle simulation was paused after 192 of 384 launches. All 16 larger preparations are present. No size-comparison conclusion is available from this snapshot.

## Start here

- [Independent referee review](Voyager_review.md) and [original handover](FOR_CLAUDE.md)
- [Research plan](K3-study/K3-research-plan.md) and [the local decision before the held-out launches](K3-run/locks/28-final-decision.md)
- [K3 findings at the pause](K3-run/Results.md), [observation ledger](K3-run/Evidence-ledger.md) and [next experiment](K3-run/Next-test.md)
- [Mathematical derivation](K3-run/Proof-and-estimands.md), [velocity constraints](K3-run/Block-velocities.pdf) and [attaining the spatial bound](K3-run/Rank-sharpness.pdf)
- [Source code](K3-run/src), [trained models](K3-run/models), [numerical results](K3-run/results), [reading record](K3-run/Reading-record.md) and [run notes](K3-run/RUN-NOTES.md)

The study used 80 held-out starts and 24 launches per start at each packing fraction, giving 3,840 test trajectories. The denser liquid passed the two restricted-input exclusions. The fitted wave controls failed calibration and the learned generator missed joint prediction. The complete five-claim package was designated exploratory before testing. All observations are computational.

## Manuscripts

| Work | Letter | Supplemental Material |
| --- | --- | --- |
| M3 | [Mixing](papers/Voyager-R2-Claude/mixing/Mixing.pdf) | [SM](papers/Voyager-R2-Claude/mixsm/MixingSM.pdf) |
| P3 | [Palette](papers/Voyager-R2-Claude/palette/Palette.pdf) | [SM](papers/Voyager-R2-Claude/palsm/PaletteSM.pdf) |
| V3 | [Clock](papers/Voyager-R2-Claude/paper/Letter.pdf) | [SM](papers/Voyager-R2-Claude/sm/SM.pdf) |
| K3 | [Ranks](papers/Voyager-R2-Claude/ranking/Rank.pdf) | [SM](papers/Voyager-R2-Claude/ranksm/RankSM.pdf) |
| R1 flow | [Flow](papers/Voyager/flowLetter/Letter.pdf) | [SM](papers/Voyager/flowSM/SM.pdf) |

The [R1](papers/Voyager), [R2](papers/Voyager-R2-Claude) and [R2 replay](papers/Voyager-R2-Replay) directories are expanded, byte-checked copies. The unmodified ZIPs and the original K3 study kit are also in the repository root.

## Check the main result

With Python 3.11 or newer and NumPy, run these commands from the repository root. They only read the completed observations.

~~~sh
cd K3-run
python post/verify_lock.py --analysis
python src/verify_decisions.py results/review/HS58-test results/review/HS55-test
python src/verify_panel.py results/review/HS58-test results/review/HS55-test
python post/review_quartets.py HS58 HS55
python post/endpoint_bound.py HS58 HS55
python post/block_bound.py HS58 HS55
python post/sharpness.py
~~~

The [full reproduction guide](K3-run/REPRODUCE.md) and [data notes](K3-run/DATA.md) describe a completed workflow. The original notes are preserved as written. The larger-size analysis, final combined PDF, measurement tables and planned four distribution ZIPs were pending at the pause. References to those future outputs in earlier notes do not indicate missing completed results.

## Data and attribution

The private [research data release](https://github.com/iqgnehscici/Voyager_review/releases/tag/k3-paused-20261224) holds the bulk files. Follow the [restore guide](snapshot/README.md) for selected datasets or a complete checkout. The repository retains the source, study lock, model weights, numerical checks and main review vectors.

The [hard-sphere archive](https://doi.org/10.5281/zenodo.16947949) and [GlassBench](https://doi.org/10.5281/zenodo.10118191) are credited in the [source guide](K3-run/REPRODUCE.md). See also the [DeepMind data notes](K3-run/data/bapst-readme.md). The original source notices and licenses remain in place. This private research snapshot contains unpublished work and internal review materials.
