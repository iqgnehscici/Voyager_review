# Independent K3 study kit

Start with [the research plan](K3-research-plan.md). Section 2 describes the public pilots, Section 4 the scope of the new smooth-mode test, Section 5 the emulator, Section 6 the statistical decisions and Section 9 the design changes of 23 December 2026. This is a design with reference analysis code. It contains no MD outcomes, trained networks or completed power calculation.

## Run the offline checks

From this folder, using Python with NumPy and SciPy, run

~~~sh
python k3_tools.py training_geometry_T0.30.npz
~~~

The included [example output](dry_run.txt) used Python 3.13.9, NumPy 2.3.5 and SciPy 1.16.3. Expect a PASS line and near-zero changes in the projected scores when smooth waves are injected. The last digits of those changes vary by machine. Neither geometry is a hard-sphere measurement. The first uses uniform synthetic points. The second uses real starting coordinates with synthetic displacements.

## Check that the design can detect a signal

~~~sh
python k3_design_check.py
~~~

This takes one to two minutes on six processes and uses synthetic motion only. The included [output](design_check.txt) shows why Claim 2 uses a ceiling of 1 and why model L has separate length and direction channels. In `k3_tools.py`, `reach_ceiling` gives the ceiling for a chosen total reach and `split_input` builds the two-channel input.

## Adapt the small-system calculation

For each fresh 3D starting structure, supply floating point positions x of shape (N,3), unwrapped displacements u of shape (24,N,3), species types of shape (N,) and cubic length box. Sort sites by permanent ID once. Use the same cell and group membership across launches.

~~~python
import numpy as np
import k3_tools as k

def panel(x, u, types, box):
    c = k.cells_at(x, box, 3)
    raw = k.score((u*u).sum(axis=-1), types, c)
    v = k.cage(x, u, box, 12)
    relative = k.score((v*v).sum(axis=-1), types, c)
    g = k.groups(x, box, c, 10, 12)
    assert np.all(c[g] == c[g[:, :1]])
    y = k.filtered_scores(x, u, box, g)
    filtered = k.score(y, np.ones(len(g), dtype=int), c[g[:, 0]])
    return raw, relative, filtered
~~~

Collect one such triple per independent test structure in sorted order. Run **separate** calls on the raw and grouped lists with `k.lower_xi(panels, 24)` and compare to the respective cutoffs in Section 6. Overlapping neighbor subtraction changes the dependence graph. Use those scores for matched contrasts. For each contrast, pass one row of panel means per independent test structure to `k.paired_log_interval`. Its docstring gives the coefficient order. For retrieval, divide the first output of `k.retrieval(A,B)` by the number of launches to obtain the expected correct fraction.

For large systems use `k.inversion_score` for W and D, process the cage filter in small batches, and budget for the per-cell inversion counts. The reference code prioritizes auditability. Benchmark on a subset before attempting the full 100,000-particle archive. The tests check algebra and implementation consistency. They do not establish coverage, power or physical adequacy.

## Optional archive inspection

[provenance.txt](provenance.txt) contains velocity fingerprints and GlassBench documentation. [hard_spheres.txt](hard_spheres.txt) contains a directory inventory and excerpts of the archive's own README files. To repeat the bounded public metadata reads in a separate working folder with Python and curl, run

~~~sh
python check_provenance.py sodium glassbench hard_spheres
~~~

The GlassBench step writes the small initial-geometry file into the current directory. The script expects the listed archive versions, HTTP range support and network access. It does not execute pickle payloads.

**Data credit.** Gerhard Jung and contributors, [GlassBench v1.0](https://doi.org/10.5281/zenodo.10118191), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The geometry file retains box, types and initial positions only from T0.30/train/N1290T0.30_3_tc01.npz. The position outcomes have been removed and the remaining arrays repacked. See [Jung, Biroli and Berthier](https://doi.org/10.1103/PhysRevLett.130.238202). Hard-sphere file and code descriptions are from [Alkemade, Smallenburg and Filion](https://zenodo.org/records/16947949). The sampled velocity fingerprints refer to [Christensen's sodium-silicate archive](https://zenodo.org/records/10975591).
