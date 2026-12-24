"""Regenerate the spatial Letter's figures and key controls using only the plasma inputs.

This is a reproducibility selection from the original pipeline, not a new
pre-registration. No saved data tables or figure files enter the computation.
Use an empty destination, then inspect it with spatial_compare.py.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
PROGRAMS="""
    plasma_io twin_search twin_unit twin_analytic twin_checks twin_power
    decimate decimate_depth decimate_limits decimate_follow
    clock_orders clock_sparse clock_profile
    slot_rank rank_score slot_run slot_certificate slot_defect slot_winding
    slot_ray slot_color slot_channels channel_small
    closure ports ports_census ports_box ports_trial
    flow_plots rg_panels slot_plots
""".split()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dest",type=Path,required=True)
    parser.add_argument("--from-inputs",type=Path,default=ROOT,help="root containing data/plasma")
    args=parser.parse_args()
    dst=args.dest.resolve()
    if dst.exists():
        sys.exit('Choose a new directory.')
    src=args.from_inputs.resolve()
    subprocess.run([sys.executable,str(ROOT/'reproduce/inputs.py'),'--group','plasma','--root',str(src)],check=True)
    dst.mkdir(parents=True)
    for d in ['code','results','logs','figures','data/plasma','flowSM','guide']:
        (dst/d).mkdir(parents=True,exist_ok=True)
    for pattern in ('*.py','*.cpp'):
        for f in (ROOT/'code').glob(pattern):
            shutil.copyfile(f,dst/'code'/f.name)
    for f in ['data1.xlsx','data2.xlsx']:
        shutil.copyfile(src/'data/plasma'/f,dst/'data/plasma'/f)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
             VECLIB_MAXIMUM_THREADS='1',MPLBACKEND='Agg',PYTHONPATH=str(dst/'code'))
    for i,name in enumerate(PROGRAMS,1):
        print(i,len(PROGRAMS),name,flush=True)
        with (dst/'logs'/(name+'.log')).open('w') as f:
            subprocess.run([sys.executable,'-u',str(dst/'code'/(name+'.py'))],cwd=dst,env=env,
                           check=True,stdout=f,stderr=subprocess.STDOUT)
    rc=subprocess.run([sys.executable,str(ROOT/'reproduce/spatial_compare.py'),str(dst)]).returncode
    # Diagnose lost digits while preserving the original gate status.
    with (dst/'stable.csv').open('w',newline='') as f:
        subprocess.run([sys.executable,str(ROOT/'reproduce/stable_order.py'),'--compare',
                        str(dst/'results/rg_merges.csv')],check=True,stdout=f,env=env)
    if rc:
        sys.exit("The original check failed. See spatial_report.json and the separate stable.csv.")


if __name__=="__main__":
    main()
