"""Diagnose differences between saved and recalculated tables. No tolerances imposed.

A numeric column lists its largest absolute and normalized discrepancy and
number of unequal printed fields. An unmatched string or layout is explicit.
Rows are compared in file order. This is not a hypothesis test.
"""
import csv
import hashlib
import math
from pathlib import Path
import argparse
import sys

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("replay",type=Path)
    p.add_argument("--reference",type=Path,default=ROOT)
    a=p.parse_args()
    w=csv.writer(sys.stdout)
    w.writerow(["name","field","status","n_changed","maximum_absolute","maximum_scaled","max_abs_row","ref_at_max_abs","test_at_max_abs"])
    for f in sorted((a.replay/'results').glob("*.*")):
        old=a.reference/"results"/f.name
        if not old.is_file():
            w.writerow([f.name,"*","no local reference","","","","","",""])
            continue
        if old.read_bytes()==f.read_bytes():
            w.writerow([f.name,"*","byte identical",0,"","","","",""])
            continue
        if f.suffix!='.csv':
            w.writerow([f.name,"*","inspect non-CSV","","","","","",""])
            continue
        with old.open() as ref, f.open() as exp:
            t,u=csv.reader(ref),csv.reader(exp)
            fields=next(t)
            if next(u)!=fields:
                w.writerow([f.name,"*","column mismatch","","","","","",""])
                continue
            diffs=[[0,0,0.,0.,None,"",""] for _ in fields]
            row=1
            for src,new in zip(t,u,strict=True):
                row+=1
                if len(src)!=len(fields) or len(new)!=len(fields):
                    raise ValueError("check shape of "+f.name)
                for j,(l,r) in enumerate(zip(src,new)):
                    if l==r:continue
                    d=diffs[j];d[0]+=1
                    try:
                        x,y=float(l),float(r)
                        if not math.isfinite(x) or not math.isfinite(y): raise ValueError()
                        da=abs(x-y)
                        if da>=d[2]:
                            d[4:]=[row,l,r]
                        d[2]=max(d[2],da)
                        d[3]=max(d[3],da/max(1,abs(x),abs(y)))
                    except (ValueError,OverflowError):
                        d[1]+=1
                        d[4:]=[row,l,r]
            for k,d in zip(fields,diffs):
                if d[0]:
                    w.writerow([f.name,k,"numeric" if not d[1] else "inspect categorical",d[0],*d[2:]])
            if not any(d[0] for d in diffs):
                w.writerow([f.name,"*","format only",0,0,0,"","",""])


if __name__=="__main__":
    main()
