"""All G9 decisions and both forecasts without fitting to test pairs."""
from mixing_figures import (R,plt,save,title,np,pd,grid,sea,warm,ink,purple,white,faint,mute,pale,gold,Line2D)
from matplotlib.ticker import NullLocator
src=R/'address'
d=pd.read_csv(src/'decisions.csv')
t=pd.read_csv(src/'calibration.csv')
labels=['Cold','Warm','Shuffled']
cc=[sea,warm,purple]
assert list(d.q)==[8,128,8,128,128] and list(t.arm)==['cold','warm','reassigned']
fig,(a,b,c)=plt.subplots(1,3,figsize=(7.05,2.42))
fig.subplots_adjust(left=.074,right=.995,bottom=.29,top=.83,wspace=.41)
for k,(ax,name) in enumerate(zip([a,b,c],['Where to look','One-cell limit','Calibration errors'])):
    grid(ax); title(ax,'abc'[k],name,7.7)
    ax.tick_params(axis='x',labelsize=6.65)
    if k<2:
        ax.set_yscale('log',base=2)
        ax.yaxis.set_minor_locator(NullLocator())
a.set_xticks([0,1],['8 names','128 names']); a.set_ylim(.155,7.8);a.set_xlim(-.23,1.24)
a.set_yticks([.25,.5,1,2,4],['¼','½','1','2','4'])
a.set_ylabel('MSE ratio  U / A')
a.axhspan(.14,1,color=pale,zorder=-2)
a.axhline(1,ls='--',lw=.65,c=mute)
a.text(-.17,.39,'Uniform\nwins',color=mute,va='center',fontsize=7)
b.set_xticks(range(3),labels);b.set_xlim(-.54,2.54)
b.set_yticks([.05,.2,.8,3.2],['.05','.2','.8','3.2']);b.set_ylim(.021,4.1)
b.set_ylabel('MSE at 128 names')
c.set_xticks(range(3),labels);c.set_xlim(-.54,2.54)
c.set_ylabel('Observed / forecast − 1 (%)');c.set_ylim(-45,34)
c.set_yticks([-40,-25,0,25]); c.axhspan(-25,25,color=pale,zorder=-2)
for y in (-25,25):c.axhline(y,ls='--',color=mute,lw=.7)
c.axhline(0,c=mute,lw=.7)
for j,(color,arm) in enumerate(zip(cc,t.arm)):
    r=d[d.arm==arm]
    x=(r.q.to_numpy()==128).astype(float)
    a.errorbar(x,r.ratio,yerr=[r.ratio-r.lo,r.hi-r.ratio],lw=1,ms=4.4,marker='o',color=color,mec=white,mew=.45,capsize=1)
    row=r.iloc[-1]
    b.vlines(j,row['floor'],row.A,color=color,lw=1.2)
    for key,mk in [('floor','D'),('U','o'),('A','s')]:
        b.plot(j,row[key],marker=mk,mfc=white if mk=='s' else color,mec=color,ms=4.3,ls='none')
    for k,key in enumerate(['err_U','err_F']):
        dx=[-.1,.1][k]
        h=100*t.loc[j,key]
        c.plot(j+dx,h,marker=['o','D'][k],c=color,ms=4.3,ls='none')
    c.text(.81,-35.95,('' if j!=2 else 'One miss'),fontsize=6,va='center',ha='center',color=mute)
h=[Line2D([],[],color=col,lw=1.5,label=lab) for col,lab in zip(cc,labels)]
h.extend(Line2D([],[],color=ink,marker=mk,mfc=white if mk=='s' else ink,ms=4.1,ls='none',label=lab)
         for mk,lab in [('o','Uniform'),('s','Focal'),('D','Cell-choice floor')])
fig.legend(handles=h,loc='lower center',ncol=6,fontsize=7,bbox_to_anchor=(.5,.004))
save(fig,'rank_transfer')
