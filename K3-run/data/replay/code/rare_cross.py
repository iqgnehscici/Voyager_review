"""T44 post-outcome diagnostic requested by both reviewers after looking at the decisions.
No new tests, no change to the registered classification. Only saved histories."""
from rare_score import *
from palette_score import TURNS,IDX,subtract
def run():
    z=np.fromfile(ROOT/'build/rare_paths.bin',dtype='<i4').reshape(40,4096,9,4,4)
    geom={(r['q'],r['kappa'],r['code']):r for r in check()}
    rows=[];pairs=[]
    for d,H in zip(cases(),z,strict=True):
        l='S' if d['law']=='H' else d['law']
        q=d['q'];g=d['kappa']
        for experiment,t in [('actual',0),('additive',4)]:
            Xs={}
            for i,c in enumerate(['G','R','P','C']):
                x=H[:,i+t].astype(np.int64)
                a0=decision(x,c,geom[q,g,c],d)
                bad=a0[2]
                A=x-np.einsum('ni,ijk->njk',x[:,[0,2],[2,0]],TURNS[:2])
                for mode,r in [('all4',subtract(x)),('only2',A[:,IDX][:,:,IDX])]:
                    X=r[:,0,1]-r[:,1,0]
                    Y=r[:,0,1]+r[:,1,0]-r[:,2,1]-r[:,1,2]
                    j,k=metric(r)[1:3]
                    # R and P see no outer color 3. 'only2' uses just their external
                    # rainbow 012 orientations. G needs both 012 and 312.
                    if mode=='all4':
                        assert (Y==x[:,0,3]+x[:,3,0]-x[:,1,3]-x[:,3,1]+x[:,2,3]+x[:,3,2]).all()
                    for rule,h,v in [('JA',j<=sqrt(q),k<=2*sqrt(q)),('XY',X==0,Y==0),
                                  ('XYband',X**2<=sqrt(q),Y**2<=4*sqrt(q))]:
                        tag=mode+'_'+rule
                        loc=np.where(h&~v,'U',np.where(~h&v,'D','B'))
                        full=np.where(bad,'S',loc)
                        if (c=='G' and tag=='all4_JA') or (c!='G' and tag=='only2_XY'):
                            assert (loc==a0[1]).all() and (full==a0[0]).all()
                        Xs[c,tag]=full,loc
                        rows.append(dict(**d,experiment=experiment,code=c,rule=tag,
                            success=int(sum(full==l)),local=int(sum(loc==l)) if l!='S' else None,
                            rejected=int(sum(bad))))
            for key,a,b in [('JA fixed',('R','all4_JA'),('G','all4_JA')),
                        ('XY fixed',('R','all4_XY'),('G','all4_XY')),
                        ('G fixed',('G','all4_XY'),('G','all4_JA')),
                        ('R fixed',('R','all4_XY'),('R','all4_JA')),
                        ('R omit 32+23',('R','only2_XY'),('R','all4_XY')),
                        ('R threshold',('R','only2_XY'),('R','only2_XYband'))]:
                for j,r in enumerate(['full','local']):
                    if l=='S' and j:continue
                    pairs.append(contrast(dict(**d,experiment=experiment,method=r),key,Xs[a][j],Xs[b][j],l))
    save('crossed',rows);save('crossed_pairs',pairs)
    for r in rows:
        if r['q']==8 and r['kappa']==3 and r['law']=='D' and r['code'] in 'GR':
            print(*(r[k] for k in ('experiment','code','rule','success','local')))
if __name__=='__main__':run()

