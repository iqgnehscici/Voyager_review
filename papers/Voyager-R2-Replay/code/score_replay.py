"""Independent recombination of all 19 and 9 single-scale checks, using NumPy only.
Inputs are start-specific compressed evidence or raw differences for the cap test.
See verify_evidence.py for the much larger source-level audit.
"""
from pathlib import Path
import numpy as np
import csv, json
root=Path("results")
def logavg(z):
    z=np.asarray(z,dtype=np.longdouble)
    return float((z.max()+np.log(np.exp(z-z.max()).mean()))/np.log(np.longdouble(10)))
def records(path):
    with open(root/"summary"/path) as f:
        return list(csv.DictReader(f))
primary={(int(r["g"]),r["claim"]):float(r["log10_e"]) for r in records("decisions.csv")}
scales={(r["test"],int(r["d"])):float(r["log10_e"]) for r in records("subscales.csv")}
scores={}
fixed={}
for g,T,sub,mode in [(2,"050",0,"raw"),(2,"050",1,"raw"),(4,"050",0,"raw"),(4,"050",0,"y"),(1,"044",0,"raw")]:
    suffix = "_"+mode + ("_A" if sub else "_all")
    with np.load(root/f"KA/G{g}_{T}_sub{sub}_{mode}.npz",allow_pickle=False) as z:
        for name in ("fixed","far","order","rank"):
            if name not in z or (name=="rank" and g!=2):continue
            vals=np.sum(z[name],axis=0,dtype=np.longdouble)+np.sum(z["charge"][:,0],dtype=np.longdouble)
            for label,m in ((("rank1",vals[0]),("rank2",vals[1])) if name=="rank" else ((name,vals),)):
                scores[g,label+suffix]=logavg(m)
                if g==2 and name in ("rank","order"):
                    for d,w in zip((2,4,8),m):
                        fixed[label,d]=logavg(w)
for g in (2,4):
    for q in (2,3):
        with np.load(root/f"colors/G{g}_raw_q{q}.npz",allow_pickle=False) as z:
            scores[g,"ordered_%d_colors"%q]=logavg(z["logs"][:,0].sum(0,dtype=np.longdouble))
    with np.load(root/f"depth/G{g}_stat.npz",allow_pickle=False) as z:
        x=np.asarray(z["obs"],dtype=np.longdouble)
    # start, channel, resolution, numerator/debit, matching, pair
    for j,channel in enumerate(("full","paint")):
        d,b=x[:,j,:,0],x[:,j,:,1]
        v=d-b if not j else (d-b-.5)/3.5
        f=1+v[...,None]*np.array([.25,.5,.9,1],np.longdouble)
        assert np.min(f)>=0
        scores[g,"m1_"+channel]=logavg(np.log(f.prod(axis=3).mean(axis=2)).sum(axis=0))
out={}
for label,recomputed,reference,num in [("primary",scores,primary,19),("additional",fixed,scales,9)]:
    assert len(recomputed)==num and set(recomputed)==set(reference)
    err=max(abs(v-reference[k]) for k,v in recomputed.items())
    assert err<1e-9
    tests=[{"key":list(k),"log10":v,"over_380":bool(v>=np.log10(380)),"over_560":bool(v>=np.log10(560))}
           for k,v in sorted(recomputed.items())]
    out[label]=dict(max_abs_log10_difference=err,n=len(tests),tests=tests)
    print(label,"count",num,"maximum log10 difference",err,"over 560",sum(r["over_560"] for r in tests))
assert sum(x["over_380"] for x in out["primary"]["tests"])==13
assert sum(x["over_560"] for x in out["primary"]["tests"]+out["additional"]["tests"])==19
Path("checks/score_replay.json").write_text(json.dumps(out,indent=2)+"\n")
