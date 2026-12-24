
"""Render the reader's report from archived summaries after post/figures.py."""
from layout import *
def earlier():
    page(6,'External context','What carries over to another liquid?')
    intro('The earlier computer simulations show an excess over independently shuffled motion. Their different sampling units and observation times limit the comparison.')
    picture('6-liquids')
    caption('Figure 6. Each row uses its own geometry and time. The horizontal segments connect a measurement to a permutation of those same vectors. G8 is the earlier binary Lennard-Jones study. The single public hard-sphere structure has 50 launches. The two KA2D times are unmatched.')
    h2('Three records in the original study')
    body('<b>G6.</b> The matching floating-point build reproduced the archived ranks. Halving the integration step changed cold raw W by −8.17% on the original two-start control. On a separate set of 14 starts the paired change was −2.81% with one-sided 95% endpoints of −7.09% and +1.53%. The numerical warning remains.')
    body('<b>G8.</b> Recomputing the original selected-delay correction gave a lower raw ratio of 3.699 and a lower disjoint-term share of 0.791 for the cold liquid. The raw point estimate was 6.196. The new cage transformation is retrospective.')
    body('<b>G10.</b> In each state, 32 panels supply 30 queries apiece. Every query in a panel uses the same candidate list. Reassignment measures covariance between species maps. It cannot validate the G8 decomposition or provide 960 independent trials.')
    h2('Two external checks')
    body('The '+cite('GlassBench data','https://zenodo.org/records/10118191')+' supplied 150 and 1,500 official test structures with 20 launches each. The two local generators reached 66.6% and 82.4% of raw W, falling to 55.5% and 71.9% for cage W. Lack of complete parent and seed information limits the inference. Neither density nor temperature effects can be inferred across these datasets.')
    callout('A measurement can create partner information','On the '+cite('public hard-sphere record','https://zenodo.org/records/16947949')+', private shuffles gave 2.31% raw partner retrieval, 99.06% after mixed-neighbor subtraction and 2.38% with independent copies of the neighbor inputs. Chance was 2%. These 32 repeats used one configuration. The filter can couple two maps even under private raw noise.',True)
    end()

def finalpage():
    page(7,'Implications','What would change the recommendation?')
    intro('A useful follow-up would predict where a physical rearrangement occurs, how it changes a local neighborhood and how these changes combine across the sample.')
    h2('Where a Letter could contribute')
    body('Isoconfigurational propensity is established by '+cite('Widmer-Cooper and colleagues','https://doi.org/10.1103/PhysRevLett.93.135701')+'. '+cite('Berthier and Jack','https://arxiv.org/pdf/0706.1044')+' separated structure-related and dynamical fluctuations. '+cite('Dunleavy and colleagues','https://pmc.ncbi.nlm.nih.gov/articles/PMC4354007/')+' already measured conditional correlations in hard spheres. An excess of collective fluctuations alone has limited novelty.')
    body(cite('Ridout and Liu','https://arxiv.org/pdf/2406.05868')+' studied a stochastic model with overlapping local rearrangements. '+cite('Mahajan, Harrowell and Pica Ciamarra','https://arxiv.org/pdf/2610.38375')+' studied launch fluctuations and cage-relative relaxation. A local event can propagate widely. The distinctive question is how widely independent random inputs must reach at a specified later time to reproduce rank statistics.')
    h2('A development test before more production runs')
    body('<b>1. Test a constrained generator.</b> Use the retained training and validation trajectories. Fit local displacement proposals in correlated patches and resolve contacts using only the initial geometry and generated draws. Track the final recipients after every correction. Check for residual overlaps and record failed proposals. Re-evaluate length quantiles, propensity, shell powers and neighbor turnover before simulating more test starts.')
    body('<b>2. Give the wave explanation its best chance.</b> Fit both shell families with a flexible conditional residual law on development data. Require the 10th, 50th and 90th percentiles within 10%, propensity for both species at least 90% of the reliability ceiling and aggregate power within 20%. Resolve preparation drift on independent longer chains. Freeze the entire procedure before a new test.')
    body('<b>3. Reserve a genuinely new comparison.</b> Calculate prospective power from development only. On independent starts, seek a lower cage ratio above 1.20 against both adequate alternatives, plus joint W and D equivalence for the physical generator within 10% at the main grid and 15% at the transfer grid. A successful calibrated wave predictor would weaken the rearrangement interpretation.')
    h2('The most useful missing proof')
    body('Bound the residual motion from physically plausible shorter waves. The companion proof controls how near ties affect ranks for a given error envelope. It remains to justify an envelope from independent elastic measurements.')
    callout('What would be circular','Optimizing a model on the recorded W and D and then claiming predictive success on those same observations would reuse the targets. A reshuffling of their vectors cannot create a new test set.',True)
    h2('Read depth and verification')
    caption('The reading record names the sections inspected. I used the original propensity abstract, selected methods and results for the closest physics papers, and Section II of '+cite('Alkemade, Smallenburg and Filion','https://arxiv.org/pdf/2507.16339')+' for the hard-sphere design. The priority assessment is targeted. The public records were replayed or reanalyzed and new independent simulations were run locally.')
    caption('The companion files include Results.md, Proof-and-estimands.md, DATA.md, Reading-record.md and REPRODUCE.md. The study used a local hash lock. No external preregistration, laboratory observation or probability of editorial acceptance is implied.')
    end()


def decisionpage():
    page(1,'Decision brief','How far must stochastic inputs reach in a glass?')
    t='HS58'
    d=doc(folder(t)/'decision.json')
    assert d['raw']and d['group']and not any(d[k] for k in ('formal','wave_supported','L_totals','L_transfer'))
    raw=limit(t,'raw');group=limit(t,'group')
    intro('To reproduce the denser liquid’s rank statistics, some independent random input must be able to influence two particles in one initial cell. The trained alternative overstated regional rank variance and understated global overlap fluctuations.')
    callout('Recommendation    /    Develop a narrower Letter','Lead with the quantitative limit on simulators. Hold the proposed five-claim PRL submission. The two exclusions passed, both fitted wave models failed their calibration screens and the trained alternative missed two spatial scales. A claim of a specific microscopic mechanism would go beyond the data.')
    h2('What was done')
    body('I ran event-driven molecular dynamics (MD) in a three-dimensional binary hard-sphere liquid. At each packing fraction, 80 independently prepared test structures were each released 24 times with different velocities. That gives 3,840 held-out trajectories, with 16 additional larger structures for size sensitivity. All are computer simulations.')
    body('Separate development runs fixed the observation times. The fractions of particles moving at most 0.30 large-sphere diameters were 0.4966 at packing fraction 0.58 and 0.5001 at 0.55. The two states met the planned stage criterion. Neither main exclusion passed at 0.55.')
    body('Each launch starts from the same structure. We measure the squared change in regional rank totals (W) and count weighted order reversals between particles in different regions (D). A high ratio W / D means that order changes reinforce one another at the regional scale.')
    h2('Five decisions at packing fraction 0.58')
    table(['Planned question','Held-out result','Decision'],[
        ['Exclude one site per cell','Raw lower limit %.3f exceeds %.3f.'%(raw['lower'],raw['criterion']),'Pass'],
        ['Exclude private group noise','Projected lower limit %.3f exceeds 1.'%group['lower'],'Pass'],
        ['Two calibrated wave families','Large numerical gap. Neither family qualified.','Unresolved'],
        ['Local generator within 10%','Raw W was 20.2% high. Cage W was inconclusive.','Fail'],
        ['Finer grid within 15%','W was 18.3% high. D met the margin.','Fail']],
        [32,53,15],'lll',sz=9.45,pad=5.3,colored=[2])
    caption('Each exclusion uses a one-sided 99% limit conditional on the held-out structures. The model comparisons use approximate paired intervals across starts. The validation failures were recorded before the first test release, making the five-claim package exploratory.')
    h2('The central quantitative result')
    body('A restricted simulator must miss at least one of the two raw expectations by <b>23.7%</b>. For a model matching both within 10%, inputs reaching multiple particles in a cell must explain at least <b>25.4%</b> of its own regional variance in the stated independent-input representation.')
    body('After projecting out the specified smooth displacement modes, the guaranteed error against private residual groups is <b>6.0%</b>. This is a weaker constraint. The projected ratio alone leaves open inputs that affect one group in each of many cells. The separate distributional check on page 4 gives more information.')
    end()

def theory():
    t='HS58'
    page(2,'Measurement and inference','What the two exclusions mean')
    intro('Consider a simulator with independent sources of noise. Trace every source to all outputs it might affect by the measurement time, including effects passed on through collisions or other updates.')
    picture('1-exclusions')
    caption('Figure 1. Each dot shows the ratio of aggregate means. The short stroke marks its lower limit. The two rows with 2,000 particles use 99% limits. The independent 4,700-particle check uses 95%. The orange threshold includes the 10% tolerance for raw ranks. It equals one for the private-group comparison.')
    h2('How the bound works')
    body('Rank displacement lengths separately for the 600 large and 1,400 small spheres. Sum normalized ranks within each initial cell of a 3 × 3 × 3 grid. For a pair of launches, W is the squared distance between the resulting maps. Its expectation is twice the sum of the cell variances. D counts same-species, cross-cell order reversals with the K3 geometry weights.')
    body('Under the raw restriction, each independent input can affect at most one final particle in each cell. Conditional on the structure, every variance component involving that input can use only comparisons incident on those particles. The largest eigenvalue of their cell comparison matrix bounds W relative to D. The roster ceiling is 2.607. Matching both totals within 10% therefore requires W / D at most 2.607 × 1.10 / 0.90.')
    body('The grouped score uses disjoint sets of ten sites inside a cell. Project each displacement component away from the constant and the six first axial sine and cosine columns. Rank the squared residuals of the groups. One input confined to one group now gives a bound of one, even if movement within each group is arbitrary.')
    h2('Which uncertainty is controlled?')
    body('Use 12 disjoint pairs per matching. Average 32 matching products within each start. Multiply across independent starts at each bet, then average over four bets. Invert this e-value at 100 for the main bounds and 20 for the size check. The point estimates use all 276 pairs, which share endpoints.')
    body('A second implication requires no model of the random inputs. At 0.58 the signed contributions involving four distinct endpoints account for at least 74.2% of raw variance and 5.1% of projected variance. These follow from the same two 99% limits. An endpoint in the projected view is a group.',10.3,14.0)
    caption('The raw single-velocity ceiling of 1.1704 is below 2.607. A supplementary calculation allows each group to use all ten of its own constrained velocities. Its ceiling rises to 1.09874, below 1.12722. The minimum discrepancy falls to 1.28%. Propagation across groups remains outside this class. See Block-velocities.pdf.')
    end()

def prediction():
    t='HS58'
    page(3,'Predictive test','The local generator misses the spatial pattern')
    intro('The model reproduces mean overlap to within 0.001. Yet it overstates raw regional rank variance by 20.2% and produces only 48.2% of the observed conditional overlap susceptibility.')
    picture('2-totals')
    caption('Figure 2. Left, the blue area satisfies the necessary raw bound using the measured MD ratio. The green box is the prediction target. P and S nearly coincide. Right, shaded regions are the allowed margins. Each whisker gives two separate 99% one-sided limits. The uncertainty calculations resampled whole starts 20,000 times.')
    h2('Same single-site law, different shared motion')
    body('A three-layer graph network and conditional spline give P, S and L the same one-site law. P is private. S shares draws across at most one site per cell. L shares length and direction inputs within 4.0 and 2.5 diameters. Moving from S to L raises raw W from 223 to 1,928 while D changes from 392 to 391.')
    rows=[]
    for v,name in [('raw','Raw, 3³'),('cage','Cage, 3³'),('transfer','Raw, 4³')]:
        rows.append([name,f"{point(t,'MD',v,'W'):.1f}",f"{point(t,'MD',v,'D'):.1f}",span(bounds(t,v,'W')),span(bounds(t,v,'D'))])
    table(['View','MD W','MD D','L / MD for W','L / MD for D'],rows,[16,12,12,30,30],sz=9.6,pad=4.3)
    body('Every D interval lies inside its margin. The upper limit of 1.121 for cage W misses the 1.10 criterion. This leaves cage equivalence unresolved. The raw W intervals lie wholly above both upper margins. The model also misses the 90% propensity requirement, reaching 87.4% and 89.3% of the estimated ceiling for the two species.')
    callout('Endpoint feasibility','On the test panel, 97.6% of L particles penetrated another sphere. MD gave zero. On eight separate validation structures, any hard-core correction to the labeled L predictions must move at least 32.8% of sites by more than 0.05 diameters. Resolving contacts can spread input effects.',True)
    end()


def waves():
    t='HS58'
    page(4,'Motion and mechanism','Which smooth motions remain possible?')
    intro('The projection removes exactly one finite family of additive waves. It leaves shorter wavelengths and other sources of shared motion available as explanations.')
    picture('3-controls')
    caption('Figure 3. Left, all fields pass through the same 12-neighbor subtraction. Assigned vectors reuse the observed site samples. Right, the three half-wave mixtures put half their component variance in one shell. The 99% example uses the second axial harmonic. The jump mask has range four diameters. All injections are synthetic.')
    body('A half-variance axial wave gives a raw ratio of 4.283, close to the MD value 4.345. Projection restores every synthetic private group rank. The resulting ratio of 0.670 is well below 1.154 in MD.',10.3,14.2)
    h2('Why fitted wave models cannot settle the mechanism')
    body('The fitted E2 and E4 alternatives use independent longitudinal and transverse Gaussian modes through wave numbers 2 and 4 in box units. They matched total resolved power to within 8.1%. The observed cage ratio was 6.55 and 6.73 times theirs. But they overpredicted the lower length decile by 15–20% and 40–47% respectively, and they missed propensity. These are inadequate alternatives.')
    h2('Residual rankings carry a second kind of information')
    body('The projected ratio stays below the one-group-per-cell ceiling of 2.150. A construction in Rank-sharpness.pdf matches the ratio while missing both totals by 79%. For four groups in one cell under that restriction, the concurrence of two disjoint comparisons is hypergeometric given their margins when the residual inputs are independent.')
    q=doc(R/'HS58/quartets/test/MD.json')
    assert abs(q['adjusted_log10']+10.44218627)<1.e-6
    body('The within-cell result rejects that larger class for the <b>joint rank law</b> after a 27-cell adjustment (p = 3.61 × 10<super>−11</super>). The 99.5% lower bound on mean comparison covariance is 0.0144. These are the same launches as the variance test. This supplementary result cannot raise the guaranteed error in W or D.')
    s=doc(R/'sensitivity/HS58/stability.json')
    delta=s['sufficient_delta']
    callout('Sensitivity to unremoved waves',f'In a post-result calculation I let every projected root score shift adversarially. The original rejection survives all shifts up to {delta:.3g} large-particle diameters, or {100*s["relative_to_mean_median"]:.3g}% of the mean within-start median. This sufficient radius is conservative. The experiment supplies no physical guarantee that real wave leakage is this small.',True)
    end()
def sizepage():
    page(5,'Stability and size','Scale, delay and preparation history')
    d=doc(folder('HS4700')/'limits.json')
    intro('The 4,700-particle check keeps the mean number of particles per region close to 74. Changing the cell grid at fixed system size asks a separate question about spatial prediction.')
    picture('4-scales',.96)
    caption('Figure 4. Panel a lists packing fraction, grid and particle count. The independent larger sample has no fitted model. Panel b shows the association of residual group scores with loss of initial neighbors across launches, with 95% whole-start percentile intervals. Shared geometry can contribute even under private noise.')
    r=[size(v)for v in views]
    table(['W / D','2,000 particles','4,700 particles','Larger / smaller, 95% interval'],
        [[l,f"{float(q['small']):.3f}",f"{float(q['large']):.3f}",cfmt]for l,q,cfmt in zip(
            ('Raw','Cage','Group'),r,[span(values(k,'ratio','lower95','upper95'))for k in r])],
            [16,21,21,42],pad=3.55,gap=7)
    matched='passed'if d['stage_matched']else 'failed'
    body(f'Mean overlap was {d["large_overlap"]:.4f} at the larger size against {d["small_overlap"]:.4f} at 2,000. The stage comparison {matched}. These 16 additional preparations cannot establish a size-independent limit. The removed wavelengths scale with box size.',10.25,14.0,gap=7)
    picture('5-lags',.82,gap=3)
    caption('Figure 5. The dashed line is the only decision time. Original observations remained unchanged when the last frame was appended. The three other times do not contribute additional tests.',gap=7)
    body('<b>Preparation warning.</b> Dense pressure divided by number density fell 0.20% at the main size and 0.26% at the larger size across the last two quarters. On 12 development chains, doubling preparation time cut cage W by 6.1% and group W by 6.5%. Both triggered the 5% warning. The paired intervals include zero change. Conclusions apply to the specified preparation.',10.1,13.65)
    end()
if __name__=='__main__':
    start()
    decisionpage();theory();prediction();waves();sizepage();earlier();finalpage()
    finish()

