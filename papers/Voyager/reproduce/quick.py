"""Run a short synthetic test from copied source with no recorded trajectories or seeded results."""
import os
import argparse
import csv
import subprocess
import shutil
import sys
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
PROGRAMS='small fixed twin_checks twin_power closure ports_census ports_box ports_trial'.split()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--dest',type=Path,required=True)
    ap.add_argument('--strict-hashes',action='store_true',
                    help='also require exact reference bytes, including BLAS-dependent choices')
    args=ap.parse_args()
    dst=args.dest.resolve()
    dst.mkdir(exist_ok=False,parents=True)
    for d in ['code','results','logs','figures']:
        (dst/d).mkdir()
    for f in (BASE/'code').glob('*.py'):
        shutil.copyfile(f,dst/'code'/f.name)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
             VECLIB_MAXIMUM_THREADS='1',MPLBACKEND='Agg',PYTHONPATH=str(dst/'code'))
    for name in PROGRAMS:
        print(name,flush=True)
        with (dst/'logs'/(name+'.log')).open('w') as f:
            subprocess.run([sys.executable,'-u',str(dst/'code'/(name+'.py'))],cwd=dst,env=env,
                           check=True,stdout=f,stderr=subprocess.STDOUT)
    def rows(name):
        with (dst/'results'/(name+'.csv')).open() as f:
            return list(csv.DictReader(f))
    def require(test,description):
        if not test:
            raise ArithmeticError(description)
        print('pass',description)
    a=rows('enumeration')
    require([int(t['positive_face_dimension_2']) for t in a]==[1,4,10,20] and
            all(int(t['positive_face_dimension_3'])==0 for t in a),'restricted kernel dimensions')
    a=rows('twin_accuracy')
    f,x=[next(i for i in a if i['host']=='split' and i['timing']==k) for k in ['fixed','exponential']]
    require(float(f['P'])<0<float(f['Q']) and float(x['P'])>0 and float(x['Q'])>0 and
            max(float(i['err']) for i in a)<1e-9,'full group and pair comparison')
    a=rows('twin_design')
    n5={i['test']:int(i['n5']) for i in a
        if i['host']=='split' and i['timing']=='fixed' and i['obs']=='C'}
    require((n5['pair'],n5['P'])==(269699,308477868),'six-site paired and direct planning numbers')
    a=rows('closure_connected')
    require(len(a)==1020 and sum(float(i['per_mode'])<-1e-12 for i in a)==8
            and sum(i['opposite']=='True' for i in a)==4,'connected six-site census')
    a=rows('ports_hosts')
    require(len(a)==34461 and sum(i['same']=='True' for i in a)==387 and
            len(set((i['n'],i['host'],i['g'],i['t']) for i in a))==34461 and
            all((i['same']=='True' and float(i['low'])>-2e-12) or
                (i['same']=='False' and float(i['low'])<-2e-13 and float(i['high'])>2e-13)
                for i in a),'all 34461 sign decisions')
    a=rows("ports_summary")
    require(sum(int(i["graphs"]) for i in a)==3829 and not any(int(i["check"]) for i in a),'one-face criterion on 3829 hosts')
    a=rows('ports_power')
    r=next(i for i in a if i['setting']=='nominal' and int(i['n'])==120000)
    require(float(r["LCB95"])>.8 and int(r["reps"])==4096,'nominal joint detector power')
    print('Nominal successes',r['passed'],'of',r['reps'])
    require(len(list((dst/'results').glob('*.*')))==21,'quick inventory of 21 files')
    print('Separate byte check (sensitive to BLAS and platform)',flush=True)
    rc=subprocess.run([sys.executable,str(BASE/'reproduce/compare.py'),str(dst),'--subset']).returncode
    if rc:
        with (dst/'difference.csv').open('w',newline='') as out:
            subprocess.run([sys.executable,str(BASE/'reproduce/difference.py'),str(dst)],
                           stdout=out,check=True)
        print('Byte check FAILED. The selected scientific checks passed. Inspect difference.csv.')
        if args.strict_hashes or rc!=1:
            sys.exit(rc)
    else:
        print('Both scientific checks and reference hashes passed.')


if __name__=='__main__':
    main()
