"""G9. Score fixed finite records only. Run 'first', seal forecasts, then 'last'."""
from panel_score import I2,I4,ratio,source,get,M,np,sys,json,write
from pathlib import Path
import hashlib,csv
out=Path("results/address")
def load(t,shuffle,part):
    rows=[];count=8 if part=='first' else 22
    with np.load(out/f"T{t}_{part}.npz",allow_pickle=False) as x:
        ids=x['id'];ranks=x['rank'];cells=x['cell'];time=x['time']
    assert ranks.shape==(24,count,3277)
    assert np.all(np.sort(ranks,axis=2)==np.arange(1,3278))
    for k,c,R in zip(ids,cells,ranks):
        if shuffle:
            z=np.random.default_rng([621512,int(t),int(k)]).permutation(c)
            assert np.all(np.bincount(z)==np.bincount(c));c=z
        assert min(np.bincount(c))>0 and max(c)==63
        # Within-pair signs only. The full W/N is computed separately in get().
        rows.append((int(k),I2(c),I2(R),I4(np.column_stack(np.triu_indices(count,1)))))
    return rows,[float(time.min()),float(time.max())]
arms=[('044',False,'cold'),('056',False,'warm'),('044',True,'reassigned')]
def val(x):return hashlib.sha256(Path(x).read_bytes()).hexdigest()
def first():
    dev=Path("results/aperture")
    with (dev/'risk.csv').open() as f:
        u=[float(x['U_mse']) for x in csv.DictReader(f) if x['task'].startswith('G6_') and x['q']=='128']
    with (dev/'population.csv').open() as f:
        h=[float(x['H']) for x in csv.DictReader(f) if x['task'].startswith('G6_')]
    assert len(u)==len(h)==2
    c=sum(u)/sum(h)
    jobs=[]
    for t,shuffle,label in arms:
        groups,span=load(t,shuffle,'first')
        W,tr=get(groups,label);w=float(W.mean())
        assert len(W)==24*28
        H=float(np.mean([x['H'] for x in tr]))
        pred_u=c*H;pred_f=2*(1.-1./63)*w*w
        jobs.append(dict(label=label,time=span,cal=w,H=H,c=c,U=pred_u,floor=pred_f,trigger=bool(pred_u<pred_f)))
    (out/'forecast.json').write_text(json.dumps(jobs,indent=2)+'\n')
    sig=val(out/'forecast.json')
    (out/'forecast.sha256').write_text(sig+'  results/address/forecast.json\n')
    print('first slice only',jobs,sig,flush=True)
def band(x):
    u=float(x.mean());sd=float(x.std(ddof=1))/np.sqrt(len(x))
    return u,u-1.96*sd,u+1.96*sd
def hit(a,b,v):
    if .75*v<=a<=b<=1.25*v:return 'cleared'
    if a>1.25*v or b<.75*v:return 'miss'
    return 'unresolved'
def last():
    p=out/'forecast.json';assert val(p)==(out/'forecast.sha256').read_text().split()[0]
    pred=json.loads(p.read_text())
    rows=[];details=[];meta=[];checks=[]
    for (t,shuffle,label),prior in zip(arms,pred):
        groups,span=load(t,shuffle,'last')
        W,tr=get(groups,label);w=float(W.mean())
        assert len(W)==24*231 and prior['time']==span and prior['label']==label
        floor=float(np.mean([x['intrinsic2'] for x in tr])-np.mean(W**2))
        H=float(np.mean([x['H'] for x in tr]))
        assert H==prior['H'] and floor>=0.
        meta.extend(tr)
        for q in ([128] if shuffle else (8,128)):
            arr=[]
            row=dict(arm=label,q=q,H=H,w=w,full_var=W.var(),floor=floor,n=len(W),draws=M*len(W))
            for design,kind in enumerate(('U','A')):
                mat=source(groups,q,int(t),design)
                off=mat-W[:,None]
                mse=(off**2).mean(0);total=((mat-w)**2).mean(0)
                bias=off.mean(0)
                arr.append((mse,total))
                for j in range(M):
                    details.append(dict(arm=label,q=q,design=kind,batch=j,mask_mse=mse[j],total_risk=total[j],bias=bias[j]))
                row[kind],row[kind+'_lo'],row[kind+'_hi']=band(mse)
                row[kind+'_risk']=total.mean()
                row[kind+'_bias'],row[kind+'_b_lo'],row[kind+'_b_hi']=band(bias)
            row['share']=floor/row['A']
            if row['A_hi']<floor:raise ValueError('impossible one-cell MSE, audit')
            row['ratio'],row['lo'],row['hi'],_=ratio(arr[0][0],arr[1][0])
            row['total_ratio']=row['U_risk']/row['A_risk']
            lt=q==128 and label=='cold'
            row['direction']='<' if lt else '>'
            target=4 if q==8 else .5 if lt else 1.
            row['goal']=target
            status='unresolved'
            if row['hi']<target:status='cleared' if lt else 'miss'
            if row['lo']>target:status='miss' if lt else 'cleared'
            row['verdict']=status
            rows.append(row)
            print(label,q,*(f"{row[k]:.6f}" for k in ('w','floor','U','A','ratio','lo','hi')),status,flush=True)
            if q==128:
                trg='yes' if row['U_hi']<floor else 'no' if row['U_lo']>floor else 'unresolved'
                checks.append(dict(arm=label,w0=prior['cal'],w1=w,U_pred=prior['U'],U=row['U'],
                    err_U=row['U']/prior['U']-1,check_U=hit(row['U_lo'],row['U_hi'],prior['U']),
                    floor_pred=prior['floor'],floor=floor,err_F=floor/prior['floor']-1,
                    check_floor=hit(floor,floor,prior['floor']),trigger_pred='yes' if prior['trigger'] else 'no',trigger=trg))
    assert len(rows)==5 and len(checks)==3 and len(meta)==72
    for f,values in [('decisions',rows),('calibration',checks),('batches',details),('starts',meta)]:
        with (out/(f+'.csv')).open("w",newline="") as wr:
            wri=csv.DictWriter(wr,list(values[0]),lineterminator="\n")
            wri.writeheader();wri.writerows(values)
if __name__=='__main__':
    assert M==64
    if sys.argv[1]=='first':first()
    else:
        assert sys.argv[1]=='last';last()

