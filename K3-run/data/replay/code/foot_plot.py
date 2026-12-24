"""The comparisons, two ensemble ratios and the consequence on the archive.
The diagram is combinatorial. No geometrical length is encoded by symbol placement.
"""
from mixing_figures import R,plt,np,sea,warm,ink,mute,gold,white,faint,pale,purple,save
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D
import json
g6=json.loads((R/'disjoint/summary.json').read_text())[0]
g8=json.loads((R/'reserved/inference.json').read_text())[0]
g=json.loads((R/'footprint.json').read_text())['G8_044']
f1,f2=g6['disjoint'],g8['summary']['F']
l1,l2=g6['confidence_lower']['120'],g8['tests'][1]['G1']['lo']
q=float(g['G1']['endpoint'])
assert g8['tests'][0]['G1']['lo']==q
fig=plt.figure(figsize=(7.06,2.28))
a,b,c=[fig.add_axes(r) for r in [[.017,.194,.218,.65],[.307,.194,.226,.65],[.615,.194,.365,.65]]]
for ax,msg in zip([a,b,c],['(a)   Two comparisons','(b)   Disjoint share, $F$','(c)   How many scores can change?']):
    ax.text(-.018,1.09,msg,weight='bold',size=8.4,transform=ax.transAxes)
a.axis('off');a.set(xlim=(0,3.4),ylim=(0,3.1))
for i,(y,caption,u,v) in enumerate([(2.21,'Same comparison',0,1),(1.16,'One particle in common',1,2),(.11,'Four different particles',2,3)]):
    xs=np.array([.15,1.16,2.17,3.18])
    a.text(.0,y+.5,caption,size=7.1)
    for half,(j,k,clr) in enumerate([(0,1,purple),(u,v,sea)]):
        h=y+.24*(1-half)
        a.plot(xs[[j,k]],[h,h],'-',color=clr,lw=1.9)
        a.scatter(xs,[h]*4,s=19,fc=white,ec=faint,lw=.8,zorder=3)
        a.scatter(xs[[j,k]],[h]*2,s=23,fc=clr,ec=white,lw=.45,zorder=4)
for ax in (b,c):
    ax.grid(axis='y',color=faint,lw=.53)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=7.35)
b.set(xlim=(-.62,1.62),ylim=(0,1.02),yticks=[0,.25,.50,.75,1])
b.set_xticks([0,1],['New runs','Archive'],fontsize=7.25)
b.yaxis.set_major_formatter(PercentFormatter(1,0))
for i,(f,l) in enumerate([(f1,l1),(f2,l2)]):
    b.bar(i,l,width=.59,color=pale,linewidth=0)
    b.plot([i-.3,i+.3],[l,l],color=sea,lw=1.8)
    b.plot(i,f,'o',ms=4,color=ink)
    b.text(i,l-.042,f'>{np.floor(1000*l)/10:.1f}%',color=sea,fontsize=7,ha='center',va='top',weight='bold')
    b.text(i,f+.042,f'{100*f:.1f}%',color=ink,fontsize=7,ha='center')
c.set(ylim=(0,5.15),xlim=(0,65),xticks=[0,16,32,48,64],yticks=range(6))
c.set_ylabel(r'Upper bound on $\Xi$',fontsize=7.5)
c.set_xlabel('Total affected particles, $h$',fontsize=7.5,labelpad=1)
c.axhline(q,color=warm,ls=(0,(3,2)),lw=1.12)
c.text(1,q+.41,f'Archive >{np.floor(q*100)/100:.2f}',color=warm,fontsize=6.95,ha='left')
for r,clr in zip((3,2,1),[sea,purple,ink]):
    vals=np.array(g['coefficients'][str(r)][:64],float)
    n=g['G1']['max_excluded_s'][r-1]
    assert (vals[:n]<=q).all() and (n==64 or vals[n]>q)
    c.plot(range(1,65),vals,color=clr,lw=1.55)
    if n<64:
        c.plot(n+1,vals[n],marker='o',color=clr,mec=white,mew=.55,ms=4.6)
        c.text(n+1,q-.15,str(n+1),ha='center',va='top',color=clr,fontsize=7.1,weight='bold')
    x,y={3:(35,4.70),2:(33,2.54),1:(32,1.36)}[r]
    c.text(x,y,f'{r} per cell',fontsize=7.15,color=clr,weight='bold',ha='center',va='center')
fig.text(.017,.027,'Each column labels the same particle in both rows.',size=6.5,color=mute)
save(fig,'rank_result')
