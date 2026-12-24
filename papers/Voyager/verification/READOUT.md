# Independent implementation check of the dust readout

**16 December 2026.** This check used a second implementation on the same public measurements after scientific review. GPT wrote and executed both implementations. No fresh observational sample or external replication is implied. It checks how the measurement was computed in [the spatial Letter](../flowLetter/Letter.pdf) and [S13](../flowSM/SM.pdf#page=37). It does not supply the missing reference and intervention experiments.

## Which finding survives?

The two signs at A120 and B60 persist even if the angular origin is fixed across every start. Requiring the signals to beat the co-rotating comparator by 0.005 each is stricter. The follow-up required this to hold on at least 90% of the circle **in both records**. B60 misses it. The “all rays” statement about the signs and the failure of the comparison with the moving control are consistent.

| Record and lag in frames | Measured P | Measured Q | Rotation P | Rotation Q | Fixed-ray sign coverage | Fixed-ray control coverage |
|---|---:|---:|---:|---:|---:|---:|
| A, 120 | −0.239438 | 0.119987 | −0.239377 | 0.119926 | 100% | 92.0936% |
| B, 60 | −0.117444 | 0.334848 | −0.117848 | 0.334515 | 100% | 87.9811% |

The first four columns use a common, uniformly distributed ray at both endpoints of a pair. The last two columns hold the ray fixed across all pairs and report angular measure. The ends of sectors are tie points of measure zero. These percentages are deterministic geometric summaries of each recording. They are not confidence levels. The 242 and 1,364 available starting frames, respectively, yield only [2 and 23 disjoint intervals](../results/ray_tiles.csv) at the zero starting offset. Even disjoint intervals need not be statistically independent.

## Reproduce directly from the instrument records

The [position archive](https://github.com/mmitu-ml/Repository-MLST-103847) belongs to the original study. Consult its terms and [input manifest](../reproduce/inputs.csv). The release contains no original worksheets. The first command alone uses the network. In the directory that contains the `reproduce` folder, use standard Python 3.11 or later with assertions enabled.

```sh
python3 reproduce/inputs.py --fetch --group plasma
python3 reproduce/dust.py --compare results/slot_planned.csv > my_dust.csv
python3 reproduce/rays.py --compare results > my_rays.csv
```

The short paper set and the review set contain the reference tables. In the reproduction package without the large tables, omit both `--compare` options and their arguments. The two programs will compute everything from the verified worksheets before any optional table comparison. The implementations below share the workbook reader and the coordinate preparation. They do not load the original research code.

### Read the angular shift and the cell transfers

[The first implementation](../reproduce/dust.py) reads numeric cells in the XML worksheets. The given column groups and frame limits are fixed. In each frame the observed outer particles are the ones that were outermost initially. The calculation of the geometric comparator instead reselects the two central and remaining outer positions independently in every image. The rotation uses the intervening frames. No forecast on a future record was made.

In each of the six series take the four frozen lags. For the measured law sort the origin and destination particle labels afresh at the midpoint of each angular interval. Integrate using its length. For a cell count table \(C\) with populations \(m_i\), the normalized transfer table is \(F_{ij}=C_{ij}/\sqrt{m_i m_j}\). Sum its three principal second minors, then subtract the same sum for the mean table. The production program takes a different route through a histogram of endpoint permutations and a reduced minor. The [second implementation](dust_alternate.csv) checks two views in each of three reference frames and two predictions in each row. The maximum difference over 192 entries from the [original table](../results/slot_planned.csv) was [below 1.13 × 10⁻¹⁴](dust_alternate.log). The maximum discrepancy between the geometry-only prediction and the 32 eligible measurements was 0.000525033. The quantities measure different errors.

### Keep a common ray for the whole record

[The fixed-ray check](../reproduce/rays.py) sweeps the ray through the polar angles of the particles in each frame. Each crossing changes only the two possible pairs starting or ending at that frame. The code updates their full three-by-three tables. With \(a\) available origins and \(m_0,m_1,m_2\) cell sizes put

\[
 D(C)=\sum_{0\le i<j\le 2}m_{3-i-j}(C_{ii}C_{jj}-C_{ij}C_{ji}).
\]

The coefficient for each minor is the population of the remaining cell. Thus \(D(C)/(m_0m_1m_2)=e_2(F)\). For a ray within a sector, write \(C_u\) for the table at origin \(u\). The reported covariance has the exact form

\[
 X=\frac{a\sum_u D(C_u)-D(\sum_u C_u)}{a^2m_0m_1m_2}.
\]

The two partitions have equal unordered populations, and the co-rotating and measured views use the same starts. All four denominators coincide. The comparison to \(0.005=1/200\) therefore uses integer numerators, including the absolute values in the control. The ranks and angular lengths are still computed from floating-point coordinates. This does not certify the experimental locations or uncertainty in angle measurement.

A120 has 2,535 sectors and B60 has 9,969 for the measured dimer axis before adding the co-rotating boundaries. In the [24 recalculated cases](rays_alternate.csv) the two angular measures and four extrema agree with [the measured extrema](../results/ray_rows.csv) and [the original comparisons](../results/ray_main.csv) to [less than 5.11 × 10⁻¹⁵](rays_alternate.log). Both follow-up programs yielded identical CSVs using the original and separately retrieved inputs under two Python installations. This checks the arithmetic. The two procedures still analyze a single set of films.

The [fixed-lag protocol](../protocol/RANK.md) followed earlier work on these series. The [fixed-ray sensitivity protocol](../protocol/RAY.md) followed observation of the two positive cases. The later check cannot retrospectively turn a sensitivity test into a blind discovery.
