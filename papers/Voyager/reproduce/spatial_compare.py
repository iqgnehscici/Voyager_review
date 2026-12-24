"""Report spatial-figure checks and retain any failure against the original margin."""
import argparse
import csv
import json
from pathlib import Path
import sys


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory",type=Path)
    args=ap.parse_args()
    dst=args.directory
    def rows(name):
        with (dst/'results'/(name+'.csv')).open() as f:
            return list(csv.DictReader(f))
    report={}
    def check(tag,stat,passed):
        report[tag]={'value':stat,'reproduced':bool(passed)}
    for name in ('flow_twins','rg_joint','slot_signs','rg_controls'):
        pdf=dst/'figures'/(name+'.pdf')
        check(name,pdf.is_file(),pdf.is_file() and pdf.read_bytes().startswith(b'%PDF-'))
    a=rows('twin_accuracy')
    s={(i['host'],i['timing']):(float(i['P']),float(i['Q'])) for i in a}
    check('two_views',list(s['split','fixed']),all(s[g,'fixed'][0]<0<s[g,'fixed'][1] and
          min(s[g,'exponential'])>0 for g in ('split','cross')))
    a=rows('rg_composition')
    e=max(float(i['max_diff']) for i in a)
    check('composition_max_abs',e,len(a)==54 and e<1e-9)
    a=rows('rg_merges')
    e=max(float(i['err']) for i in a)
    check('trace_max_abs',e,len(a)==912 and e<1e-9)
    bad=[(i['host'],i['k'],i['camera'],i['clock'],float(i['eig'])) for i in a if float(i['eig']) < -1e-10]
    check('original_order_test',bad,not bad)
    a=[i for i in rows('rg_limits') if i['j']=='20']
    bad=sum(int(i['fail']) for i in a)
    check('previously_reported_terminal_misses',[bad,len(a)],len(a)==140 and bad==8)
    a=[i for i in rows('rg_extend') if i['j']=='32']
    e=max(float(i['err']) for i in a)
    check('later_grid_max',e,len(a)==140 and e<1e-6)
    for n in ('rg_equal','rg_sparse'):
        a=[i for i in rows(n) if i['j']=='24' and (n=='rg_equal' or
                  (i['k_case']=='diagonal' and i['kind']=='tuned' and i['linked']=='1'))]
        v=float(a[0]['ratio'])
        check(n+'_j24',v,len(a)==1 and abs(1-v)<3e-6)
    a=[r for r in rows('rg_paired') if r['host']=='split' and r['test']=='asym']
    p={r['hyp']:float(r['p']) for r in a}
    check('paired_size_power',p,p['0']<=.02 and p['1']>=.9)
    a=[r for r in rows('slot_planned') if r['eligible']=='1']
    hits=[(r['group'],int(r['h'])) for r in a if r['over_outer']=='1' and float(r['P'])*float(r['Q'])<0]
    check('measured_opposite_with_margin',hits,len(a)==16 and hits==[('A',120),('B',60)])
    e=max(abs(float(r[k])-float(r[k+'_hat'])) for r in a for k in ('P','Q'))
    check('rotation_max_abs',e,e<.00053)
    m=[float(r['over_outer']) for r in rows('ray_main') if (r['group'],int(r['h'])) in hits]
    check('previously_reported_control_miss',m,len(m)==2 and m[0]>.9>m[1])
    failures=[k for k,v in report.items() if not v['reproduced']]
    print(json.dumps(report,indent=2,allow_nan=False))
    (dst/'spatial_report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    if failures:
        sys.exit('Review '+str(failures)+'. Keep all failures. See verification/PORTABILITY.md.')


if __name__=="__main__":
    main()
