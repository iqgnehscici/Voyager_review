"""All exchange figures from source CSVs. Run at Voyager-R2 root.
The nine-site diagram is a deterministic teaching example. Summed probabilities
use the unmodified signed computations. No smoothing, clipping or curve fitting.
"""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle, FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter
F=Path("figures")
F.mkdir(exist_ok=True)
R=Path("results")
C=R/"channels"
B=R/"repeats"
O=R/"flow"
sea="#007477"; warm="#B83F1D"; purple="#624693"; ink="#112E40"
mute="#486172"; faint="#DBE5EA"; pale="#EEF5F5"; gold="#CD8514"; white="#FFFFFF"
mpl.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
    'font.size':7.6,'axes.spines.right':False,'axes.spines.top':False,
    'axes.linewidth':.6,'axes.edgecolor':mute,'axes.labelcolor':ink,
    'xtick.color':ink,'ytick.color':ink,'text.color':ink,
    'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.5,'ytick.major.size':2.5,
    'axes.labelpad':2.3,'xtick.major.pad':2.1,'ytick.major.pad':2.2,
    'lines.linewidth':1.25,'pdf.fonttype':42,'ps.fonttype':42,'pdf.compression':9,
    'legend.frameon':False,'legend.borderaxespad':.23,'legend.borderpad':.2,
    'legend.handlelength':1.0,'legend.columnspacing':.75,'legend.handletextpad':.27})
def save(fig,name):
    fig.savefig(F/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(F/(name+'.png'),dpi=260,metadata={'Software':'Voyager-R2'})
    plt.close(fig)
def title(ax,label,msg,sz=8.4):
    ax.text(-.015,1.068,'('+label+')',transform=ax.transAxes,fontweight='bold',fontsize=sz)
    ax.text(.121,1.068,msg,transform=ax.transAxes,fontweight='bold',fontsize=sz)
def label(ax,x,y,t,c,ha='left',size=7.1,va='center',**kw):
    ax.text(x,y,t,ha=ha,va=va,fontsize=size,color=c,**kw)
def grid(ax):
    ax.set_axisbelow(True);ax.grid(axis='y',color=faint,lw=.52)
def arrow(ax,begin,end,color,**kw):
    ax.add_patch(FancyArrowPatch(begin,end,arrowstyle='-|>',mutation_scale=8,
        shrinkA=0,shrinkB=0,lw=1,color=color,**kw))
def tv(rho):
    r=np.asarray(rho)
    z=np.clip(r,1e-12,1-1e-12)
    return np.where(r<=0,0,np.where(r>=1,1,z*(1+z)/2*np.exp((1-z)/z*np.log1p(-z*z))))
def setup1():
    fig=plt.figure(figsize=(7.02,2.33))
    return fig,[fig.add_axes([x,.218,w,.640]) for x,w in [(.013,.285),(.385,.247),(.73,.26)]]
def dye(ax):
    ax.set_xlim(0,10.4);ax.set_ylim(0,7.7);ax.set_aspect('auto')
    ax.axis('off');title(ax,'a','One turn on nine sites')
    for view,xc in enumerate((2.1,8.15)):
        label(ax,xc,7.07,['Dye rows','Read columns'][view],ink,'center',7.6)
        for i in range(3):
            if view==0:r=(xc-1.94,4.52+(1-i)*1.28-.565,3.88,1.13)
            else:r=(xc+(i-1)*1.28-.565,4.52-1.94,1.13,3.88)
            ax.add_patch(FancyBboxPatch(r[:2],*r[2:],boxstyle='round,pad=.018,rounding_size=.22',
                facecolor=pale,edgecolor='#BFCFD0',lw=.53))
        if not view:
            ax.plot([xc-1.28,xc+1.28],[5.80,3.24],color=ink,lw=.96,zorder=.9)
        for i in range(3):
            for j in range(3):
                c=(i-int(view and i==j))%3; x=xc+1.28*(j-1);y=4.52+(1-i)*1.28
                if i==j:ax.add_patch(Circle((x,y),.503,ec=ink,fc='white',lw=.85))
                ax.add_patch(Circle((x,y),.405,ec='none',fc=[sea,warm,purple][c]))
                label(ax,x,y,'ABC'[c],white,'center',6.0,fontweight='bold')
    arrow(ax,(4.37,4.52),(5.94,4.52),ink)
    label(ax,5.13,5.25,'pulse',ink,'center',6.75)
    label(ax,5.1,1.58,'Optional for these counts',mute,'center',7.0)
    label(ax,5.1,.66,'row and column shuffles',ink,'center',7.0)
def crossing():
    fig,axes=setup1();a,b,c=axes;dye(a)
    df=pd.read_csv(C/'corner.csv'); t=df[(df.n==48)&(df.d==0)]
    s=t[t.g==0].sort_values('q',ascending=False)
    z=t[t.g==1].sort_values('q',ascending=False)
    assert len(s)==len(z)==14
    title(b,'b','Distance to uniform')
    b.set(xlim=(-.025,1.025),ylim=(.0059,1.38),yscale='log',
          xlabel=r'Pulse length proxy $1-e^{-3wT}$',ylabel='Total variation')
    b.set_yticks([.01,.1,1],['0.01','0.1','1']);b.minorticks_off()
    b.set_xticks([0,.5,1],['0','0.5','1'])
    grid(b);b.axvline(1-3**-.5,color=mute,lw=.8,ls=(0,(2,2)))
    for y,col,m,tab in [('TVuniform',warm,'s',z),('TVuniform',sea,'o',s),('TVrow',purple,'^',s)]:
        b.plot(1-tab.q,tab[y],marker=m,color=col,ms=3.5,mew=.39,mec=white)
    label(b,.94,.625,'Turns',warm,'right');label(b,.98,.306,'Swaps',sea,'right')
    label(b,.988,.042,'One dyed row',purple,'right');label(b,.44,.49,r'$q_*$',mute)
    label(b,.025,.012,'Tracer TV = 0',ink,size=6.35)
    title(c,'c','Which mechanism?')
    c.set(xlim=(-.035,1.03),ylim=(-.015,.546),xlabel=r'Turn fraction $g/w$',ylabel='Equal-prior error')
    c.set_xticks([0,.25,.5,.75,1],['0','.25','.5','.75','1'])
    c.set_yticks([0,.1,.2,.3,.4,.5],['0','.1','.2','.3','.4','.5']);grid(c)
    c.axhline(.5,color=purple,ls=(0,(4,2)),lw=1.3)
    s=t[np.isclose(t.q,3**-.5)].sort_values('g')
    g=np.linspace(0,1,240)
    c.plot(g,(1-tv((3**g-1)/2))/2,color=sea,lw=1.7)
    c.scatter(s.g,s.error,marker='o',s=22,fc='white',ec=sea,lw=1.15,zorder=3)
    label(c,1,.457,'Binary movie',purple,'right')
    label(c,.04,.259,'Three colors',sea);label(c,.04,.208,r'$\circ$  144 sites',sea)
    label(c,.04,.157,r'$\mathregular{—}$  large system',sea)
    arrow(c,(.67,.065),(.938,.019),ink);label(c,.64,.066,'.00861',ink,'right')
    save(fig,'crossing')
def measuring():
    fig=plt.figure(figsize=(7.02,2.46))
    a,b,c=[fig.add_axes([x,.24,w,.62]) for x,w in [(.059,.292),(.44,.219),(.735,.251)]]
    title(a,'a','Repeat the program');grid(a)
    df=pd.read_csv(B/'finite.csv')
    top=df[(df.n==192)&((df.sigma==.15)|((df.id==18)&(df.sigma==0)))].set_index('id')
    p=top.loc[[0,14,15,16,17,1,13,18]]; assert len(p)==8
    a.axvspan(5.55,7.49,color='#FBEEE6',zorder=-2)
    for name,off,color,m,lab in [('e',-.12,sea,'o','Finite'),('normal',.12,warm,'^','Asymptotic')]:
        y=p[name+'_rate'].values
        a.errorbar(np.arange(8)+off,y,yerr=np.maximum(0,[y-p[name+'_lo'].values,p[name+'_hi'].values-y]),
            color=color,ls='none',lw=.85,capsize=1.05,fmt=m,ms=4.6,mec=white,mew=.48,label=lab)
    a.set(xlim=(-.38,7.45),ylim=(-.058,1.067),ylabel='Rejection rate')
    a.set_yticks([0,.25,.5,.75,1],['0','.25','.5','.75','1'])
    a.set_xticks(np.arange(8),['0','.25','.5','.9','.95','1','D','C'],fontsize=7.0)
    label(a,2.56,-.346,r'Turn fraction $g/w$',ink,'center',7.3)
    label(a,6.53,-.346,'Swaps',warm,'center',7.3)
    a.legend(loc='center right',fontsize=6.85,bbox_to_anchor=(.71,.46),handletextpad=.22,frameon=True,facecolor='white',edgecolor=faint,framealpha=.98,borderpad=.39)
    title(b,'b','Signed area',8.2);grid(b)
    d=pd.read_csv(O/'mean_shift.csv');d=d[d.n==162]
    b.plot([-.42,1.06],[-.42,1.06],lw=1.02,color=ink)
    b.axvline(0,color=mute,lw=.67,ls=(0,(2,2)))
    for x in d.itertuples():
        b.errorbar(x.rho,x.det_half_diff,yerr=[[x.det_half_diff-x.lower],[x.upper-x.det_half_diff]],
            color=warm if x.rho<0 else sea,fmt='s' if x.rho<0 else 'o',capsize=2.5,
            ms=3.95,mec='white',mew=.45,lw=1.2)
    b.set(xlim=(-.43,1.07),ylim=(-.43,1.07),xlabel=r'Predicted $\det(M|_W)$',ylabel=r'Change in $\langle\det Z/2\rangle$')
    b.set_yticks([-1/3,0,.5,1],[r'$-\frac{1}{3}$','0','.5','1'])
    b.set_xticks([-1/3,0,.5,1],[r'$-\frac{1}{3}$','0','.5','1'])
    label(b,.11,.919,'Sign flips',warm,'left',7.0)
    arrow(b,(.095,.818),(-.321,-.247),warm,connectionstyle='arc3,rad=.25')
    title(c,'c','Read original cells',8.2)
    df=pd.read_csv(O/'marked.csv');sel=df[(df.n==45)&(df.h==1)]
    c.set_yscale('log');c.set_ylim(1.1e-9,.10)
    c.set_xlim((.65,6.35));c.set_ylabel('TV between mechanisms');c.set_xticks(range(1,7));grid(c)
    c.set_yticks([1e-8,1e-6,1e-4,1e-2]);c.minorticks_off()
    c.set_xlabel(r'Sampled carriers $k$')
    for col,key,lab,m in [(sea,'preTV','Columns','o'),(warm,'postTV','Rows','s')]:
        d=sel[sel[key]>0]
        c.plot(d.k,d[key],color=col,marker=m,ms=4.4,mec='white',mew=.5)
        for x in sel[sel[key]==0].itertuples():
            # Dots below the ruled break denote exact zeros, outside the log scale.
            c.scatter(x.k+(-.09 if col==sea else .09),1.82e-9,s=14.8,marker=m,fc='white',ec=col,linewidths=1)
    c.axhline(3.5e-9,color=mute,lw=.62,ls=(0,(2,2)))
    label(c,.93,.051,'Columns',sea);label(c,4.93,3.8e-7,'Rows',warm,'center')
    label(c,6.08,1.83e-9,'exact 0',ink,'right',6.6)
    save(fig,'measuring')
if __name__=='__main__':
    crossing();measuring()

