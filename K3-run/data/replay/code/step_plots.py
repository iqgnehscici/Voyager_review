"""G7 diagnostic plots for all 13 time points. Reads the frozen reduced scores.
No selection of times or models, extrapolation or fitted exponent.
--test uses deterministic placeholder arrays only in build/fixture.
"""
from mixing_figures import plt, grid, title, np, pd, ink, sea, warm, purple, white, mute, gold, faint
import mixing_figures as mf
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
import sys
from pathlib import Path
COLD,WARM=4685,56
PALETTE={COLD:sea,WARM:warm}
LAB={COLD:'Cold',WARM:'Warm'}
TIMES=.003*np.array([10,30,50,100,200,400,550,1200,2400,3600,7200,14400,24400])
def input_tables(test=False):
    if not test:
        # Read only after scoring. No raw trajectory files are touched.
        assert Path("results/step/decision.json").exists()
        x=pd.read_csv("results/step/curve.csv")
        x=x[x.arm>=0].copy()
        y=pd.read_csv("results/step/paired.csv")
    else:
        mf.F=Path("build/fixture");mf.F.mkdir(exist_ok=True,parents=True)
        x=[];y=[]
        for t in [COLD,WARM]:
            for j,u in enumerate(TIMES):
                for a in (0,1):
                    q=(1.1+j/10)*(1+.1*a)
                    x.append(dict(T=t,arm=a,time=u,Xi=q,cap=q*.99,iid_Xi=.67,clip=0.02*j,
                                    msd=u**.7*(1+.1*a),path=u*u*1.e-5,overlap=1-(j/15)**2))
                y.append(dict(T=t,time=u,cap=.05*j/13,D=-j,W=j**2,cap_jack=.026,
                              W_jack=j,D_jack=j/10))
        x=pd.DataFrame(x);y=pd.DataFrame(y)
    assert set(x['T'])==set(y['T'])==set(PALETTE)
    for t in PALETTE:
        for a in (0,1):
            sub=x[(x['T']==t)&(x.arm==a)]
            assert len(sub)==13 and np.allclose(sub.time,TIMES)
            assert np.isfinite(sub.Xi).all() and np.all(sub.Xi+1e-12>=sub.cap)
        assert len(y[y['T']==t])==13 and np.allclose(y[y['T']==t].time,TIMES)
    return x,y
def axes(a):
    a.set(xscale='log',xlim=(.023,92),xticks=[.03,.3,3,30],xticklabels=['.03','.3','3','30'])
    a.xaxis.set_minor_locator(NullLocator());grid(a)
def series(a,d,k,step,color):
    a.plot(d.time,d[k],marker='o' if step else 's',ms=3.3 if step else 3.7,
           lw=1.13,ls='-' if step else (0,(4,2)),color=color,mew=.65,
           mec=color,mfc=color if step else white,zorder=4 if step else 3)
def overview(x):
    fig,aa=plt.subplots(2,3,figsize=(7.06,3.68))
    fig.subplots_adjust(left=.092,right=.99,bottom=.12,top=.815,wspace=.475,hspace=.58)
    for j,(ax,k,h,lab) in enumerate(zip(aa.flat,
        ['Xi','cap','clip','overlap','msd','path'],
        ['Full rank scores','Capped scores','Numerator clipped','Self-overlap','Displacement','Step mismatch'],
        [r'$\Xi$',r'$\Xi_{\rm cap}$','Fraction','Fraction','Mean square','Mean square'])):
        title(ax,"abcdef"[j],h,8.0)
        axes(ax);ax.set_ylabel(lab)
        if j>=3:ax.set_xlabel('Lag')
        for t,c in PALETTE.items():
            for b in ((0,1) if k!='path' else (1,)):
                d=x[(x['T']==t)&(x.arm==b)]
                series(ax,d,k,b,c)
                if j==0 and b==1:ax.axhline(d.iid_Xi.iloc[0],color=c,lw=.84,ls=(0,(1.2,1.8)))
        if k=='clip':ax.set_ylim(bottom=-.006,top=max(.03,1.05*float(x['clip'].max())))
        if k=='overlap':ax.set_ylim(-.04,1.04)
        if k in ('path','msd'):
            if float(x[k].min())>0:ax.set_yscale('log')
            else:ax.set_yscale('symlog',linthresh=1e-15)
    handles=[Line2D([],[],color=PALETTE[t],lw=2,label=LAB[t]) for t in PALETTE]
    handles.extend([Line2D([],[],color=mute,lw=1,ls='--',marker='s',ms=3,mfc=white,label='Step .003'),
                    Line2D([],[],color=mute,lw=1,marker='o',ms=3,label='Step .0015'),
                    Line2D([],[],color=mute,lw=1,ls=':',label='Speed baseline')])
    fig.legend(handles=handles,ncol=5,loc='upper center',bbox_to_anchor=(.526,1.01),fontsize=7.6)
    mf.save(fig,'rank_lags')
def shift(y):
    fig,aa=plt.subplots(1,3,figsize=(7.06,2.04))
    fig.subplots_adjust(left=.085,right=.99,bottom=.21,top=.80,wspace=.475)
    for j,(ax,k,h,lab) in enumerate(zip(aa,['W','D','cap'],
        ['Regional variance','Order changes','Capped ratio'],
        [r'Change in $W$',r'Change in $D_{\rm ord}$',r'Change in $\Xi_{\rm cap}$'])):
        title(ax,"abc"[j],h,8.0)
        axes(ax);ax.set_ylabel(lab);ax.set_xlabel('Lag')
        ax.axhline(0,color=ink,lw=.65)
        for t,c in PALETTE.items():
            d=y[y['T']==t].copy()
            ax.errorbar(d.time,d[k],yerr=d[k+'_jack'],color=c,marker='o' if t==COLD else 's',
                        mfc=c if t==COLD else white,mew=.7,lw=1.0,elinewidth=.65,capsize=1.4,ms=3.4)
        if k=='cap':
            ax.axhline(-.15,color=mute,lw=.72,ls='--')
            ax.axhline(.15,color=mute,lw=.72,ls='--')
    mf.save(fig,'rank_shift')
if __name__=='__main__':
    data,diff=input_tables('--test' in sys.argv);overview(data);shift(diff)

