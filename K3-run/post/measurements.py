"""Generate linked measurement tables directly from the saved study outputs."""
from readout import *
pages=[]
def add(q):pages.append(q.strip()+'\n')
def tbl(header,rows,alignment='l'):
    add('| '+' | '.join(header)+' |\n|'+ '|'.join('---' if i<len(alignment)and alignment[i]=='l' else '---:' for i in range(len(header)))+'|\n'+
        '\n'.join('| '+' | '.join(map(str,r))+' |' for r in rows))
def pct(y,d=1):return f'{float(y)*100:.{d}f}%'
def nums(r,*ks,d=3):return [f'{float(r[k]):.{d}f}'for k in ks]
def cfmt(q):return f'{q[0]:.3f} [{q[1]:.3f}, {q[2]:.3f}]'
def metric(tag,a,key):return float(pick(tab(folder(tag)/'overlap/summary.csv'),arm=a)[key])
def nickname(tag):return {'HS58':'0.58','HS55':'0.55','HS4700':'0.58 at 4,700'}[tag]
def main():
    add('''# Measurement tables

[Decision brief](K3-results.pdf) · [Main findings](Results.md) · [Mathematics](Proof-and-estimands.md) · [Data and code](DATA.md)

Every table uses the original delayed launch panels. A column of ratios always divides aggregate means. Rows for a given sample use the same structures. Values are rounded for display. Source files retain the unrounded results. The initial structure is fixed within a panel. The two densities have different preparations and velocities.

## 1. Conditional limits and the raw material for them

W is the mean squared difference of cell maps, twice the trace of the conditional covariance. D is the weighted number of same-species order reversals across cells. Q includes the diagonal and shared-endpoint terms in W. F = 1 − Q/W is the signed residual share from the disjoint endpoints. No ratio of means in this table is a ratio of independently collected datasets.''')
    tags=['HS58','HS55','HS4700']
    tbl(['Packing fraction','View','W','D','Q','W / D','F','W / D, site shuffle'],
        [[nickname(t),v,*nums(summary(t,'MD',v),'W','D','Q','Xi','F'),f'{point(t,"private",v):.3f}']for t in tags for v in views],'ll')
    add('''The ordinary cage measurement uses initial neighbors of both species. The map reuses inputs so it has no unmodified exclusion against private raw particle innovations. The projected groups are separate sets of ten scored after removing the seven additive displacement columns. They have their own geometry and a single ranking class.

The 2,000-particle rows use separate 99% one-sided bounds. The upper endpoint has its own supplementary calculation. The 4,700-particle rows use 95% lower bounds only. The raw comparison threshold includes the 1.10/0.90 multiplier. The group comparison uses one for private residuals. The one-per-cell group ceiling is a different, larger number.''')
    rows=[]
    for t in tags:
        for v in ('raw','group'):
            q=limit(t,v)
            u=doc(folder(t)/'upper.json')[v]['upper_conditional']if t!='HS4700' else None
            rows.append([nickname(t),v,*nums(q,'a1','criterion','lower'),f'{u:.3f}'if u is not None else '—',f"{q['log_e']:.2f}"])
    tbl(['Packing fraction','View','One per cell','Threshold','Lower','Upper','Natural log e at threshold'],rows,'ll')
    add('''### Contributions from disjoint comparisons

K3 gives Q ≤ b* D for every pair of valid total orders. Inverting this inequality with the existing lower limit on W / D gives a lower limit on the population signed fraction F. These are consequences of the preceding limits. A negative lower endpoint may be left negative because covariance terms have signs. The numerical audit uses every observed pair and the two largest per-class cell counts. [Audit](post/endpoint_bound.py) · [Dense geometry](results/endpoint-bound/HS58.csv).''')
    tbl(['Packing fraction','View','b*','Observed F','Lower F','Level'],
        [[nickname(t),r['view'],*nums(r,'b_star','F','F_lower',d=5),pct(1-float(r['alpha']),0)]
        for t in tags for r in tab(R/'endpoint-bound'/(t+'.csv'))],'ll')
    add('''The roster is conditional. The fixed lag, equal replication, iid velocity launches within each start and independent streams across starts are essential. Multiplying the 32 matchings would be invalid. Each start contributes the average of its matching products. All 276 unordered pairs enter the descriptive means. [Derivation](Proof-and-estimands.md) · [Dense limits](results/HS58/test/limits.json) · [Other density](results/HS55/test/limits.json) · [Size check](results/HS4700/size/limits.json).

### Consequences for the dense primary roster

A broad input is one that may reach multiple sites in a cell for raw ranks, or multiple groups in the full box for the private-group comparison. The explained fraction is a lower bound on the share of a candidate's own regional variance predictable from the set of all such broad inputs alone. The assumptions of the fixed independent-source representation matter. The bound differs from F and from the reassignment loss. These are transformations of the same limit.''')
    tbl(['Constraint','Minimum worst relative error','Explained if exact','Explained with 10% tolerance'],
        [[label,pct(share('HS58',v)['min_max_relative_error'],2),pct(share('HS58',v)['min_explained_fraction'],2),pct(share('HS58',v,.1)['min_explained_fraction'],2)]for label,v in [('One raw site per cell','raw'),('Private group residuals','group')]])
    add('''In the original [group output](results/HS58/test/limits.json) the field forced_error is calculated against the **one-group-per-cell** bound. Its zero is consistent with the [private-group calculation](results/HS58/test/shared-input-consequence.csv). The latter is the appropriate column for the primary private-residual question. Subject to the additional restriction of one group in any cell, a budget of at most three groups in total per source is excluded by the same limit. No count of independently initiated events follows.

### Conditional calculations added after the decisions

The [velocity extension](Block-velocities.pdf) permits arbitrary nonlinear use of a group's own ten constrained velocities and independent private residual noise. It does not permit the residual to depend on another group's initial velocities. These comparisons reuse the previous lower limits exactly. The first term comes from one-block projections and the second from their pairwise remainder. The bounds use the actual largest cell shares and the conservative inequality λ ≥ 1. The 0.55 and larger-size rows are descriptive.''')
    fields=['first','second','ceiling','lower_ratio','minimum_error']
    tbl(['Packing fraction','First term','Pair remainder','Kinetic ceiling','Original lower','Minimum error'],
        [[nickname(t),*nums(tab(R/'block-velocities'/(t+'.csv'))[0],*fields[:-1],d=5),pct(tab(R/'block-velocities'/(t+'.csv'))[0][fields[-1]],2)]for t in tags])
    add('''The separate [two-order example](Rank-sharpness.pdf) shows how one shared input reaching at most one unit per cell can give a large ratio. Its dense projected illustration was deliberately set to the measured ratio of 1.15382. W and D in that construction were 7.449 and 6.456, against the observed 35.595 and 30.850. This is a counterexample to interpreting the ratio alone. The 2.15036 group bound in the protocol is valid. The exact union Laplacian gives the smaller numerical ceiling of about 2.00015 on these geometries. [Evaluation](results/sharpness/HS58.csv).

## 2. Trained predictions and model checks

For each start, 256 generated draws supply 128 disjoint pairs per model. The one-site law is mathematically common to P, S and L. P draws privately. S connects fixed slots across initial cells with at most one recipient per cell at the main grid. L mixes separate length and direction sources across nearby particles. The single-vector variant is an ablation. E2 and E4 add longitudinal and transverse Gaussian modes with wavevector magnitude at most two and four in box units. They shrink the private residual contribution to account for wave power. The private reshuffle in section 1 instead uses the actual empirical vectors of each particle.

### Predictive targets

All entries are L divided by MD, with the lower and upper one-sided 99% limits in brackets. Paired bootstrap t limits resample 80 whole starts 20,000 times, seed 231208. The confidence statements are pointwise. The claimed joint success requires every component interval to be inside its margin. Agreement of just D or a failure to reject equality does not suffice.''')
    tbl(['Packing fraction','View','W ratio and limits','D ratio and limits','Required interval'],
        [[nickname(t),v,cfmt(bounds(t,v,'W')),cfmt(bounds(t,v,'D')),'0.85–1.15'if v=='transfer'else '0.90–1.10']for t in den for v in ('raw','cage','transfer')],'ll')
    add('''### One-site calibration and fitted fields

A and B are the large and small particles. The propensity columns give correlations divided by their split-half reliability ceilings. The mark is 90% for both species. Every length percentile ratio must lie in [0.90, 1.10]. Resolved power is the ratio of summed shell powers weighted by degeneracy. E2 and E4 need [0.80, 1.20]. The common screen for P, S and L concerns one-site accuracy. Scores in the MD reference row are not predictors and are omitted here.''')
    for t in den:
        add('#### Packing fraction '+nickname(t))
        rows=[]
        for a in ('P','S','L','vector','E2','E4'):
            r=doc(folder(t)/'screens.json')[a]
            rows.append([a,*[pct(prop(t,a,j),2) for j in (0,1)],*[' / '.join(nums(quant(t,a,j),'r10','r50','r90'))for j in (0,1)],
                         f"{r['spectrum_ratio']:.3f}",'Pass'if r['adequate']else 'Fail'])
        tbl(['Arm','Propensity A','Propensity B','A, q10 / q50 / q90','B, q10 / q50 / q90','Power','Screen'],rows)
        tbl(['Arm','Raw W','Raw D','Raw W / D','Cage W / D','Group W / D','Cage MD / model ratio and limits'],
          [[a,*nums(summary(t,a),'W','D','Xi'),f'{point(t,a,"cage"):.3f}',f'{point(t,a,"group"):.3f}',
           cfmt(bounds(t,'cage','MD_over_model_Xi',a)) if a!='MD'else '—']for a in ('MD','P','S','L','vector','E2','E4','private')])
    add('''The lower cage-contrast requirement was 1.20 for each adequate wave family. The numerical contrasts are large. The fitted fields fail the one-site screens, so the mechanism question remains unresolved. At 0.58 the E4 wave variance alone exceeded the intended single-site variance for 8.44% of large and 1.31% of small sites. The private residual variance was truncated at zero there. [Clipping](results/HS58/test/latent/wave-summary.csv) · [Resolved shells](results/HS58/test/spectra.csv) · [Validation](results/HS58/val/marginals.csv).

The main S coupling has at most one possible recipient per cell in each channel on the 3³ grid, a property checked from the actual normalized loading matrices. On the 4³ grid the same coupling can reach seven sites in one cell at 0.58. The transfer question concerns prediction by L only. See [actual recipient counts](results/HS58/test/latent/reach-summary.csv).

## 3. Direct physics checks

### Conventional fluctuations and neighbor replacement

Mean overlap is the fraction moving at most 0.30 diameters. The isoconfigurational susceptibility is N times the launch variance of that mean, averaged over starts. The cell version sums cell count variances divided by N. Site variance omits pair covariances. The global and regional quantities are different. Absolute overlap also changes under common monotone recalibration of lengths, while order statistics do not.''')
    tbl(['Density','Model','Mean overlap','Site variance','Cell susceptibility','Global susceptibility'],
        [[nickname(t),a,*[f'{metric(t,a,k):.4f}'for k in ('overlap','private','chi_cells','chi4_iso')]]for t in den for a in ('MD','P','S','L','E2','E4')],'ll')
    add('''Neighbor turnover measures the lost share of the 12 closest initial neighbors. Association is the correlation of the projected group score with group-averaged turnover, centered at each group across launches, then averaged over starts. Penetration is the fraction of sites that have any illegal hard-core contact deeper than 0.000001. The diagnostic uses one 24-draw matched panel per start. Positive association can arise mechanically even for private displacement draws. The counts for L preclude a physical endpoint interpretation.''')
    tbl(['Density','Arm','Turnover','Association','Sites penetrating another sphere'],
       [[nickname(t),a,pct(turn(t,a,'turnover')['mean']),cfmt(values(turn(t,a,'association'),'mean','lo95','hi95')),pct(turn(t,a,'any_overlap')['mean'],2)]for t in den for a in ('MD','L','P','E2','E4')],'ll')
    add('''The brackets above are whole-start percentile limits. At 0.58 the difference in the turnover association, MD minus L, is 0.086 [0.069, 0.103]. [Paired differences](results/HS58/test/turnover-differences.csv) · [Comparison with susceptibility](results/HS58/test/overlap/intervals.csv).

### How far from a physically possible endpoint?

This separate, post-result diagnostic uses the first eight validation structures at each density, with 24 MD and 24 L endpoints per structure. Each violating pair requires the endpoints to move at least the penetration depth in total. Selecting disjoint pairs gives deterministic lower bounds on any correction of those labeled coordinates. Both the RMS and site fraction pool the eight equally represented structures within each density. No confidence statement or new trial is involved. The model is unchanged. [Proof and design](post/Contact-design.md) · [Independent checker](post/verify_contact.py).''')
    tbl(['Packing fraction','Arm','Invalid configurations','Affected sites','Minimum RMS change','Minimum relative to RMS motion','Sites forced to move >0.05'],
        [[nickname(t),q['arm'],q['illegal']+' / '+q['endpoints'],pct(q['any_overlap'],2),*nums(q,'rms_lower',d=4),
         pct(q['relative_lower'],2),pct(q['fraction_forced_above005'],2)] for t in den for q in tab(R/'contact'/t/'summary.csv')],'ll')
    add('''### Raw partner retrieval and filter artifacts

The first two columns after density use the original A-to-B assignment. The signed loss is the effect of removing the pairing covariance, normalized by W. The final columns use eight further independent within-site permutations of the empirical vectors. Mixed subtracts the actual cross-species neighbors. Copy uses independent permutations for neighbor inputs on opposite species. Chance is 1/24 or 4.17%.''')
    tbl(['Density','Raw retrieval','Raw loss / W','Shuffled raw','Shuffled mixed','Shuffled copy'],
        [[nickname(t),pct(point(t,'MD','raw','retrieval'),2),pct(point(t,'MD','raw','frac'),2),
          *[pct(pick(tab(folder(t)/'pairing-filter/summary.csv'),view=v)['retrieval'],2)for v in ('raw','cage','copy')]]for t in den])
    add('''The separate raw permutation tails are 0.0001 at both densities, using 9,999 joint permutations and tie splitting. There is one B-column permutation per start in each randomization. The mixed filter does not preserve raw species independence. The [synthetic counterexample](Proof-and-estimands.md) shows that retrieval can tend to one from private raw Gaussian inputs alone.

### Residual quartets

Each quartet compares two disjoint pairs. Under the relevant null and fixed structure, the intersections of the two success sets have a hypergeometric law after conditioning on each margin. The across-cell calculation needs private groups and uses disjoint quartets. The within-cell calculation allows an innovation to reach one group in each of many cells. For a particular cell the calculation combines only independent starts, then adjusts the minimum tail over 27 cells. Each dense secondary question has its own 0.005 allocation. There is no joint 5% guarantee including the primary family. The 0.55 comparison remains descriptive.''')
    rows=[]
    for t in den:
        q=doc(R/t/'quartets/test/MD.json')
        for k in ('across','within'):
            e=q[k+'_effect'];p=q['private']['log10_p']if k=='across'else q['adjusted_log10']
            rows.append([nickname(t),k,f'{p:.3f}',*nums(e,'mean_covariance','lower_positive_covariance',d=5),pct(e['min_dependent_fraction'],2)])
    tbl(['Density','Quartets','log10 tail','Mean covariance','99.5% lower','Minimum dependent fraction'],rows,'ll')
    add('''The 0.58 across-cell result is approximately 4.51 × 10⁻³⁴¹. The value p = 0 in the floating-point [production record](results/HS58/quartets/test/MD.json) is underflow. Use log10_p. The [separate log-space computation](post/review_quartets.py) retains the exponent. Positive mean covariance gives a lower fraction of dependent tested quartets under any exact representation, with equal start weighting. The fraction concerns quartets. It gives no minimum share of regional variance and cannot be added to another result.
    
Under the supplementary velocity extension, two within-cell comparisons each use at most 20 own velocities. With independent extra inputs reaching at most one group per cell, their covariance cannot exceed 1/396. The dense pointwise covariance lower limit is 0.01438. Under that extended null the independence-based hypergeometric p-value cannot be carried over. The [moment bound](Block-velocities.pdf) uses the independence of launches instead.

## 4. Observation time, size and simulation quality

### Four fixed frames

The lag t* is the first log-interpolated crossing of mean overlap 0.50 on separate development velocities. The intermediate and later frames are descriptive. The original 0.58 prefixes have been linked to all four-frame records.''')
    rows=[]
    for t in den:
        for i,k in enumerate(('0.01','0.1','1','3')):
            r=[summary(t,'MD',v,'stages/summary.csv',stage=i)for v in views]
            rows.append([nickname(t),k,f"{float(r[0]['t']):.5f}",*[f"{float(q['Xi']):.4f}"for q in r]])
    tbl(['Density','t / t*','Elapsed time','Raw W / D','Cage W / D','Group W / D'],rows)
    add('''### Larger system at the same density

The ratio column compares the two MD values of W / D. The 4³ grid on 4,700 sites matches the occupancy of the 3³ primary grid closely. It changes the physical wavelengths in the projector. This is independent of the transfer of L on the same 2,000 sites. The 95% percentile limits resample the two sets of whole starts independently, with 20,000 draws and seed 231247.''')
    tbl(['View','4,700 / 2,000 and limits','4,700 W / D','2,000 W / D'],
       [[v,cfmt(values(size(v),'ratio','lower95','upper95')),*nums(size(v),'large','small')]for v in views])
    a=doc(folder('HS4700')/'limits.json')
    big=tab(R/'HS4700/preparations.csv')
    by=tab(folder('HS4700')/'by-start.csv')
    add(f'''Mean overlap was {a['large_overlap']:.4f} at 4,700 and {a['small_overlap']:.4f} at 2,000. The prespecified stage rule {'passed' if a['stage_matched'] else 'failed'}. Larger-box occupancy was 73.4375 sites per cell against 74.0741 at primary size. Projected group coverage was {pct(np.mean([float(v['coverage']) for v in big]),2)} of the large systems. The between-start standard deviations of W / D for raw, cage and group measurements were {", ".join(f"{np.std([float(q['Xi'])for q in subset(by,arm='MD',view=v)],ddof=1):.3f}"for v in views)}, respectively. [Larger-system records](results/HS4700/size/summary.csv).
    
The larger preparations also show drift. From the third to the last quarter, the mean pressure divided by density fell from 22.5533 to 22.4953, or 0.26%, and the 500-unit overlap rose from 0.77095 to 0.78318. The 95% paired intervals for the two changes were [−0.1014, −0.0147] and [0.0027, 0.0218]. These are pointwise preparation diagnostics. [All eight changes](results/HS4700/changes.csv) · [By chain](results/HS4700/stationarity.csv).

### Age and numerical checks

Twelve development chains were continued from 100,000 to 200,000 time units. Each pair used the same 24 launch velocities. The table gives later divided by earlier values with separate paired one-sided 95% limits. Total changes above 5% trigger a warning. No chain was substituted.''')
    av=tab(R/'age/ratios.csv')
    tbl(['View','W ratio and limits','D ratio and limits','W / D ratio and limits'],
        [[v,*[cfmt(values(pick(av,view=v,quantity=k),'ratio','lower','upper'))for k in ('W','D','Xi')]]for v in views])
    check=doc(R/'integrity/complete.json')
    add(f'''The separate 0.58 preparation drift in pressure divided by number density was −0.0450 over the last two 25,000-unit blocks, with a 95% interval [−0.0738, −0.0163] across 80 test preparations. The 12-chain age comparison changed overlap by +0.0099. Cage W and projected W triggered magnitude warnings. Their paired limits contain one. All statements concern the specified preparation and elapsed time.

The main [integrity audit](results/integrity/complete.json) checks {check['structures']} structures, {check['unique_launches_including_calibration']:,} distinct launch velocities including {check['calibration']} calibration streams and {check['numerical_pairs']} paired solver controls. The worst relative kinetic drift was {check['worst_energy']:.3g} and the largest center-of-mass speed was {check['worst_com']:.3g}. The largest matched change over six primary totals was 0.72% at 0.58 and 1.38% at 0.55. The larger systems and paired age experiment have separate records. [Solver pair checks](results/HS58/numerics/paired-review.csv) · [Age audit](results/age/summary.json) · [Larger systems](results/HS4700/audit.json).

## 5. Interpreting the projectors and surrogates

The projected group ratio at 0.58 ranged from {ranges('HS58',0.)[0]:.4f} to {ranges('HS58',0.)[1]:.4f} across the four fixed packing seeds. Shifting the cell origin by half a cell gave {ranges('HS58',.5)[0]:.4f}. These sensitivity panels use the original observations. They supply no new evidence.

The following injected fields use the same dense geometries. They combine fixed synthetic noise with specific harmonics or a correlated jump mask. Each row is a separate control. The first axial shell cancels algebraically after projection. A small change in the ratio need not mean that individual ranks are stable.''')
    tbl(['Synthetic field','Raw','Cage','Projected'],[[a,*[f"{float(summary('HS58',a,v,'injected/summary.csv')['Xi']):.4f}"for v in views]]for a in
        ('private','half_n2_1','half_n2_2','half_n2_4','strong_n2_4','jump_2.5','jump_4.0')])
    add('''The post-result leakage calculation asks how much the observed rejection is guaranteed to tolerate under arbitrary amplitude perturbations. An ambiguous comparison is one close enough to reverse under two allowed perturbations. The bounds on W and D permit even mutually incompatible worst cases. The conservative floor need not be sharp. [Stability argument](Proof-and-estimands.md) · [Grid](results/sensitivity/HS58/envelope.csv).

### Surrogates that reuse observation-level records

The phase manipulation either retains the observed high-mode residuals or independently permutes them at each site. Assignment to the spectrum keeps every site's observed vector list, at the price of using held-out information. These are diagnostics of dependence. They do not qualify as forecasts.''')
    rows=[]
    for t in den:
        for a in ['intact','shuffled','transport']:
            rr=[summary(t,a,v,'phases/summary.csv') if a!='transport' else pick(tab(folder(t)/'transport/summary.csv'),view=v)for v in views]
            rows.append([nickname(t),a,*[f"{float(q['Xi']):.3f}"for q in rr]])
    tbl(['Density','Operation','Raw','Cage','Group'],rows,'ll')
    add('''A second observation-level check assigns the observed lengths or whole vectors at each site to the model draws, suppressing the original launch identities. These are ten 24-draw blocks, including only 240 of the 256 generated draws. All retain the original empirical site samples. The first comparison below uses those same generated blocks without assignment.''')
    rows=[]
    for t in den:
        for a in ('P','S','L','E2','E4'):
            src=tab(folder(t)/'site-diagnostic/summary.csv')
            rows.append([nickname(t),a,*[f"{float(pick(src,arm=a,view=v,assignment=x)['Xi']):.3f}"for x,v in
                [('generated','raw'),('lengths','raw'),('vectors','raw'),('vectors','cage'),('vectors','group')]]])
    tbl(['Density','Model','Generated raw','Assigned length raw','Assigned vector raw','Assigned vector cage','Assigned vector group'],rows,'ll')
    add('''### Why assigning the correct samples can still reduce the measured signal

The 0.58 length assignment above gives W = 1,598.76 and D = 370.37, close to MD at 1,604.84 and 369.38. It uses the real site samples. To check whether the assignment itself distorts the statistic, I returned to the 16 existing validation configurations at each density. After the main decision, I generated independent libraries from the very same L model and from P, which has the same one-site law. Even a perfect population match can be attenuated by a finite-sample assignment.

The following entries divide assigned W / D by the original L value on the same ten blocks. The original release labels in the libraries are discarded. Every vector assignment uses 24 vectors at a time. The scalar comparison uses sets of 24 and 240 lengths on the same 240 target draws. The numbers in brackets are descriptive 95% percentile limits across validation starts. There are only 24 MD observations per validation start.

![Comparison with independent libraries](figures/7-assignment.png)
''')
    items=[('rank24','raw'),('rank240','raw'),('vector24','raw'),('vector24','cage'),('vector24','group')]
    rows=[]
    for t in den:
        src=tab(R/'assignment'/t/'summary.csv')
        for k,v in items:
            rows.append([nickname(t),k,v,*[cfmt(values(pick(src,library=l,method=k,view=v),'Xi_ratio','Xi_low','Xi_high'))
                if k!='rank240'or l!='MD'else '—'for l in ('L','P','MD')]])
    tbl(['Density','Assignment','View','Independent L','Independent P','Validation MD'],rows,'lll')
    add('''The independent L library reduced the dense raw ratio by 7.9% for 24 lengths, 0.7% for 240 lengths and 46.3% for 24 whole vectors. The control is evidence of a finite-assignment artifact. Subtracting this shift from the MD assignment would require an unjustified assumption of equal bias across laws. [Design and timing](post/Diagnostic-design.md) · [Code](post/assignment_check.py).

## 6. Design and audit notes

The base power experiment uses the validation distributions. At 80 starts the raw, group and wave numerical margins passed 2,000 of 2,000 mock dense studies. The joint L comparison and the spatial transfer comparison each passed 0 of 2,000. Both power stress calculations are separate from that base run. The [controls](results/HS58/design/controls.csv) include fitted-model draws on the same validation geometries. They cannot validate the model. The [withdrawn calculation and repair](locks/24-power-repair.md) precede the local test lock. No test was rerun to choose a different result.

See the [frozen decisions](results/heldout.json), [lock and protected hashes](locks/confirmatory.json), [source guide](REPRODUCE.md) and [study ledger](Evidence-ledger.md). The independent routines are different calculations on the same observations. Reproduction of statistics is distinct from independent scientific replication.''')
    Path('Measurements.md').write_text('\n'.join(pages),encoding='utf8')
if __name__=='__main__':main()
