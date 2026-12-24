"""Rebuild the Letter, SM, guide and overview figures from the compact record.
Run from the release root. Source data are either named tables or elementary
formulae. The empirical supports and all categorical scales are fixed.
"""
import numpy as np
import pandas as pd
from pathlib import Path
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Polygon, Circle
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter, NullLocator, FixedLocator, ScalarFormatter
from matplotlib.colors import to_rgb
from regional_returns import log_e
OUT=Path('figures');OUT.mkdir(exist_ok=True)
R=Path('results'); A=R/'replay'; L=R/'ladder'; S=R/'summary'
P=R/'visual';P.mkdir(exist_ok=True)
G2='#006A76'; G4='#B4481A'; wave='#6D4A91'; iid='#5D7181'; ink='#102D40';muted='#536676'
white='white'; grid='#CFDCE0';H=8.25
mpl.rcParams.update({
'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans','font.size':H,
'axes.spines.right':False,'axes.spines.top':False,'axes.linewidth':.65,
'axes.edgecolor':muted,'axes.labelcolor':ink,'axes.titlelocation':'left',
'xtick.color':ink,'ytick.color':ink,'text.color':ink,'xtick.major.width':.65,
'ytick.major.width':.65,'xtick.major.size':2.5,'ytick.major.size':2.5,
'axes.labelpad':2.6,'xtick.major.pad':2,'ytick.major.pad':2,
'lines.linewidth':1.35,'pdf.fonttype':42,'ps.fonttype':42,'pdf.compression':9,
'legend.frameon':False,'legend.borderaxespad':.25,'legend.borderpad':.2,
'legend.handlelength':1.4,'legend.columnspacing':.9,'legend.handletextpad':.35})
X=np.arange(5)
D=[1,2,4,8,-1];labels=['1','8','64','512','sites']
def save(fig,name):
    fig.savefig(OUT/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(OUT/(name+'.png'),dpi=240,facecolor='white')
    plt.close(fig)
def title(ax,t,shift=0.05):
    ax.text(0.,1+shift,t,transform=ax.transAxes,fontsize=8.9,fontweight='semibold',va='bottom',ha='left')
def rule(ax,y=1):
    ax.axhline(y,color=muted,lw=.85,ls=(0,(3,2)),zorder=0)
def arm(ax,axis='y'):
    ax.grid(True,axis=axis,color=grid,lw=.52,zorder=0);ax.set_axisbelow(True)
def stats():
    cage=pd.read_csv(R/'exploratory/cage.csv')
    curves=cage[(cage['shuffle']==0)&(cage['cage']==0)]
    return {(g,source):r.set_index('d').loc[D].ratio.to_numpy() for (g,source),r in curves.groupby(['g','source'])}
def scale_meta():
    starts=[]
    for g in (2,4):
        with np.load(A/f'G{g}_binary.npz',allow_pickle=False) as f:
            for z,d in enumerate([2,4,8]):
                n=np.array([np.bincount(a,minlength=d**3) for a in f['cells'][:,z]])
                q=(n*n).sum(1)
                starts.append(dict(g=g,d=d,cells=d**3,min_count=n.min(),max_count=n.max(),
                    mean_m=np.mean(q/4096),min_m=q.min()/4096,max_m=q.max()/4096,
                    max_share=np.max(n.max(1)**2/q)))
    pd.DataFrame(starts).to_csv(P/'occupancies.csv',index=False)
def main_one():
    pair=pd.read_csv(A/'first_pair.csv')
    curves=stats()
    cert=json.loads(Path('checks/pooled_exact.json').read_text())
    f=plt.figure(figsize=(7.04,2.50))
    a=f.add_axes([.013,.263,.275,.617]); b=f.add_axes([.371,.263,.267,.617]); c=f.add_axes([.739,.263,.246,.617])
    a.set_axis_off();title(a,'(a)  One pair of runs')
    z=pair[(pair.g==2)&(pair.d==2)]
    a.set_xlim(-.07,4.46);a.set_ylim(-.69,2.92)
    def tint(h,alpha):return tuple(1-alpha*(1-t) for t in to_rgb(h))
    for t in z.itertuples():
        v=t.xdiff
        i=t.x+t.z*2.27; j=t.y
        col=tint(G4 if v>0 else G2,.13+.86*(abs(v)/73)**.72)
        a.add_patch(Rectangle((i,j),.98,.98,fc=col,ec=white,lw=.75))
        a.text(i+.49,j+.49,f'{v:+d}'.replace('-','−'),ha='center',va='center',color=white if v<=-38 else ink,fontsize=9.1)
    for j in [0,1]:
        a.text(.99+2.27*j,2.23,['Lower half','Upper half'][j],ha='center',va='center')
    a.text(2.12,-.36,r'$1704-1882=-178$',ha='center',va='center',fontsize=9.25)
    a.text(2.12,2.73,'Changes in returns',fontweight='medium',color=muted,ha='center',va='center')
    title(b,'(b)  Spatial resolution')
    rule(b);b.set_ylim(-.09,2.24);b.set_xlim(-.24,4.24);b.set_yticks([0,.5,1,1.5,2])
    for key,h,m,style,name,off in [((2,'raw'),G2,'o','-','G2',-.042),((4,'raw'),G4,'s','-','G4',.042),((4,'iid'),iid,'D',':','iid',-.085),((4,'waves'),wave,'^','--','wave',.085)]:
        b.plot(X+off,curves[key],color=h,linestyle=style,lw=1.08,marker=m,markersize=3.8,mfc=white if style!='-' else h,markeredgewidth=.78,label=name)
    b.set_ylabel('Ratio of sums, '+r'$D/S$')
    b.set_xticks(X,labels);b.set_xlabel('Number of cells')
    b.legend(loc='lower center',ncol=4,bbox_to_anchor=(.5,-.009),bbox_transform=f.transFigure)
    title(c,'(c)  What survives')
    y0=np.log10(380)
    c.set_xlim(.996,1.302);c.set_xticks([1.,1.1,1.2,1.3]);c.set_ylim(-1.8,10.2)
    c.set_ylabel(r'$\log_{10}$ evidence');c.set_xlabel(r'Tested bound $u$')
    rule(c,y0);c.set_yticks([0,3,6,9])
    c.text(1.006,y0-.34,'cutoff 380',color=muted,fontsize=8.1,va='top')
    vals=[]
    for g,h,m,p in [(2,G2,'o',.66),(4,G4,'s',.87)]:
        with np.load(R/'depth'/f'G{g}_stat.npz',allow_pickle=False) as tab:
            stat=tab['obs'][:,0]
        t=cert[str(g)]['380']['low_num']/10**6
        U=np.sort(np.r_[np.linspace(1,1.30,81),t])
        ys=np.array([log_e(stat,u)/np.log(10) for u in U])
        assert abs(ys[0]-[8.70420144,9.50987258][g==4])<1.e-6
        vals.extend(dict(g=g,u=u,log10_e=y) for u,y in zip(U,ys))
        c.plot(U,ys,color=h,lw=1.45,linestyle='-' if g==2 else (0,(4,1)))
        c.plot(t,y0,marker=m,color=h,ms=4.2,mec=white,mew=.55)
        xy=(t,y0);t2=100*(1-1/t)
        c.annotate(r'$\geq$'+f'{int(10*t2)/10:.1f}%',xy=xy,xytext=((1.22,7.5) if g==4 else (1.115,.25)),
                   color=h,ha='center',va='center',fontsize=8.45,fontweight='semibold',
                   arrowprops=dict(arrowstyle='-',color=h,lw=.76,shrinkA=1.5,shrinkB=3))
    pd.DataFrame(vals).to_csv(P/'e_curves.csv',index=False)
    save(f,'regions')
def main_two():
    f=plt.figure(figsize=(7.04,2.22))
    a=f.add_axes([.013,.21,.285,.65]); b=f.add_axes([.386,.21,.245,.65]); c=f.add_axes([.733,.21,.252,.65])
    title(a,'(a)  Same levels, different signs',.09)
    a.set_axis_off();a.set_xlim(-.08,4.51);a.set_ylim(-.4,3.9)
    # M=3 probabilities in 16ths, one row for each launch branch.
    a.text(1.05,3.47,'Ordered',ha='center',color=G2,fontweight='bold')
    a.text(3.50,3.47,'Redrawn',ha='center',color=G4,fontweight='bold')
    lev=[10,11,13,14]
    for origin in [.29,2.75]:
        for i in range(3):
            y=2.66-i
            for j in range(2):
                q=lev[i+j]
                a.text(origin+1.48*j,y,str(q),color=ink,ha='center',va='center',fontsize=8.7)
            if origin<1:
                u,v=[origin+.3,origin+1.17][::(-1)**i]
                a.annotate('',(v,y),(u,y),arrowprops=dict(arrowstyle='-|>',lw=1.25,color=G2,shrinkA=0,shrinkB=0))
            else:
                a.annotate('',(origin+1.17,y),(origin+.3,y),arrowprops=dict(arrowstyle='<|-|>',lw=1.14,color=G4,shrinkA=0,shrinkB=0))
    a.text(2.26,-.17,'Return probabilities in sixteenths',ha='center',va='center')
    title(b,'(b)  Global count',.09)
    from scipy.stats import binom
    n=2048; lev=np.array(lev)/16.
    cuts=np.arange(2*n+1)
    from scipy.signal import fftconvolve
    bins=binom.pmf(cuts[:n+1],n,lev[:,None])
    pmf=sum(fftconvolve(x,y) for x,y in zip(bins,bins[1:]))/3
    b.plot(cuts/(2*n),np.maximum(0.,pmf),color=G2,lw=2,label='Ordered')
    b.plot(cuts/(2*n),np.maximum(0.,pmf),color=G4,lw=1.13,ls='--',label='Redrawn')
    b.set_ylabel('Probability per count');b.set_xlim(.60,.90);b.set_xticks([.6,.7,.8,.9])
    b.set_ylim(-.00042,.0061);b.set_yticks([0,.002,.004,.006])
    b.set_xlabel('Fraction returned')
    b.text(.75,.00575,'Both laws',ha='center',va='center',fontsize=8.1,color=muted)
    pd.DataFrame(dict(k=2*n,count=cuts,pmf_both=np.maximum(0.,pmf))).to_csv(P/'global.csv',index=False)
    v=pd.read_csv(L/'vertical.csv').query('M == 3')
    title(c,'(c)  Named halves',.09)
    c.set_xscale('log',base=2);c.set_yscale('log')
    for z,h,m,s in [('ordered',G2,'o','-'),('unordered',G4,'s','--')]:
        c.plot(v.n,v[z],marker=m,color=h,linestyle=s,ms=3.15,lw=1.05)
    c.set_ylim(.073,43);c.set_xlim(12,22000)
    c.set_yticks([.1,1,10],['0.1','1','10'])
    c.set_xticks([16,256,2048,16384],['16','256','2048','16384'])
    c.yaxis.set_minor_locator(NullLocator())
    c.set_ylabel(r'Two-region $\delta$');c.set_xlabel('Homes per half, '+r'$n$')
    c.text(740,.21,'Ordered',ha='left',color=G2);c.text(61,6.6,'Redrawn',ha='left',color=G4)
    c.scatter([n,n],[v[v.n==n][x].iloc[0] for x in ['ordered','unordered']],s=26,facecolor='none',edgecolor=ink,lw=.62)
    rule(c)
    c.set_xlim(12,33500)
    save(f,'ladder')
if __name__=='__main__':
    scale_meta()
    main_one()
    main_two()

