"""Plot the two transfer checks with the selection adjustment shown explicitly."""
import json
from fractions import Fraction as F
from decimal import Decimal,ROUND_FLOOR
def endpoint(x,percent=False):
    q=Decimal(str(x))*(100 if percent else 1)
    return str(q.quantize(Decimal("0.1" if percent else "0.01"),rounding=ROUND_FLOOR))+("%" if percent else "")
from mixing_figures import R,plt,np,pd,save,grid,title,sea,ink,mute,warm,purple,gold,white,faint,pale
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
from matplotlib.patches import Patch
src=R/'reserved'
data=json.loads((src/'inference.json').read_text())
a=pd.read_csv(src/'starts.csv',dtype={'T':str})
fig,axs=plt.subplots(1,3,figsize=(7.06,2.40))
fig.subplots_adjust(wspace=.37,left=.063,bottom=.28,right=.985,top=.82)
x,y,z=axs
title(x,'a','Regional ratio',8);title(y,'b','Net disjoint share',8);title(z,'c','Cost of choosing time',7.85)
for ax,lbl,unit in [(x,r'$\Xi$',1),(y,r'$F$',100)]:
    grid(ax);ax.set_xlim(-.60,1.46);ax.set_xticks([0,1],['0.44','0.56'])
    ax.set_xlabel('Temperature',fontsize=7.5,labelpad=1)
    ax.set_ylabel(lbl,rotation=0,labelpad=3,fontsize=9)
x.set_ylim(0,7.55);x.set_yticks([0,2,4,6])
y.set_ylim(0,1.02);y.set_yticks([0,.25,.50,.75,1]);y.yaxis.set_major_formatter(PercentFormatter(1,0))
grid(z);z.set_ylim(0,1.02);z.set_yticks([0,.25,.50,.75,1])
z.set_ylabel('Lower bound on $F$',fontsize=7.4)
z.set_xlim(-.52,1.52);z.set_xticks([0,1],['0.44','0.56']);z.set_xlabel('Temperature',fontsize=7.5,labelpad=1)
for j,(s,c) in enumerate(zip(data,[sea,warm])):
    t=s['summary']['t']
    b=a[a['T']==t]
    assert len(b)==40
    for k,ax in enumerate([x,y]):
        u=s['tests'][k]
        assert u['kind']==['Xi','F'][k]
        h=float(F(u['goal']));v=s['summary'][u['kind']]
        l=u['G1']['lo']
        pos=j+np.sin(np.arange(40)*2.4)*.155
        ax.plot(pos,b[['Xi','net4'][k]],'.',color=c,ms=2.1,alpha=.74)
        ax.plot(j,v,marker='o',ms=4.4,mec=white,mew=.62,color=ink)
        ax.plot([j-.27,j+.27],[h,h],lw=.95,ls='--',color=purple)
        ax.plot([j-.26,j+.26],[l,l],lw=1.4,color=c)
        ax.text(j,l-.017*(ax.get_ylim()[1]),endpoint(l,k!=0),color=c,
          va='top',ha='center',fontsize=6.9,weight='bold',bbox=dict(facecolor=white,pad=.25,edgecolor='none'))
    u=s['tests'][1]
    a0,a1,a2=[u[key]['lo'] for key in ['uniform','G1','unadjusted']]
    z.plot([j,j],[a0,a2],color=mute,lw=1.2)
    z.scatter(j,a0,marker='s',s=17,edgecolors=c,facecolors=white,lw=1,zorder=5)
    z.scatter(j,a1,marker='_',s=150,color=c,lw=2,zorder=5)
    z.scatter(j,a2,marker='^',s=20,edgecolors=mute,facecolors=white,lw=.8,zorder=5)
    z.text(j,a0-.046,endpoint(a0,True),color=c,va='top',ha='center',fontsize=6.9)
hs=[Line2D([],[],color=mute,marker='.',ls='',ms=3,label='One structure'),
    Line2D([],[],color=ink,marker='o',ls='',ms=3.8,label='Pooled'),
    Line2D([],[],color=purple,ls='--',label='Test threshold'),
    Line2D([],[],color=mute,lw=1.7,label='Bound (G1)'),
    Line2D([],[],color=mute,marker='s',ls='',mfc=white,ms=3.8,label='Uniform'),
    Line2D([],[],color=mute,marker='^',ls='',mfc=white,ms=3.8,label='Unadjusted')]
fig.legend(handles=hs,loc='lower center',bbox_to_anchor=(.5,.007),ncol=6,fontsize=7.0,columnspacing=1.0)
save(fig,'rank_external')

