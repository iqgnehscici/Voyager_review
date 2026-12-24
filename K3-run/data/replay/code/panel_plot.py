"""T50 risk and measured finite-panel limits."""
from mixing_figures import (R,plt,save,title,np,pd,grid,sea,warm,ink,purple,white,faint,mute,pale,gold,Line2D)
from matplotlib.ticker import NullLocator
a=R/'aperture'
r=pd.read_csv(a/'risk.csv')
p=pd.read_csv(a/'population.csv').set_index('task')
out=[]
for key,row in p.iterrows():
    t=r[r.task==key]
    assert (t.q.to_numpy()==[4,8,16,32,64,128]).all()
    load=row.intrinsic2-t.iloc[0].full_var-row.w**2
    assert load>=0
    out.append(dict(task=key,H=row.H,floor=load,floor_share_128=load/t.iloc[-1].A_mse,ceiling_128=t.iloc[-1].U_mse/load))
g=pd.DataFrame(out).set_index('task')
g.to_csv(a/'floor.csv')
fig,aa=plt.subplots(1,3,figsize=(7.05,2.32))
fig.subplots_adjust(wspace=.40,left=.074,right=.987,bottom=.27,top=.82)
titles=['Numerical models','Same read budget','One-cell limit']
for i,ax in enumerate(aa):
    title(ax,'abc'[i],titles[i],7.9);grid(ax)
    ax.set_xscale('log',base=2);ax.set_xticks([4,8,16,32,64,128],['4','8','16','32','64','128'])
    ax.tick_params(axis='x',labelsize=6.6);ax.set_xlim(3.55,149)
    ax.set_xlabel('Names per launch')
    ax.set_yscale('log',base=2);ax.yaxis.set_minor_locator(NullLocator())
    if i<2:
        ax.axhline(1,c=ink,lw=.75,ls='--');ax.set_ylim(.27,15)
        ax.set_yticks([.5,1,2,4,8],['0.5','1','2','4','8'])
        ax.set_ylabel('MSE ratio  U / A')
a,b,c=aa
for j,(task,label,color) in enumerate([('balanced','Equal',purple),('uneven','Unequal',gold),('giant','Giant cell',mute)]):
    for k in [0,1]:
        rows=r[r.task==(task+('_rare' if k else ''))]
        a.plot(rows.q,rows.mask_ratio,marker=['o','s','^'][j] if k==0 else None,ls='-' if k==0 else ':',
             color=color,ms=3,lw=1 if not k else 1.3,label=label if not k else None)
a.legend(loc='lower left',fontsize=6.5,ncol=2,columnspacing=.6,handlelength=.8,labelspacing=.16)
b.fill_between([2,149],.1,1,color=pale)
b.text(4,.43,'Uniform wins',va='center',color=mute,fontsize=6.8)
for task,col,marker,label in [('G6_04685',sea,'o','G6 cold'),('G6_056',warm,'s','G6 warm')]:
    rows=r[r.task==task]
    b.fill_between(rows.q.to_numpy(),rows.mask_lo.to_numpy(),rows.mask_hi.to_numpy(),color=col,alpha=.4)
    b.plot(rows.q,rows.mask_ratio,color=col,marker=marker,ms=3,mec=white,mew=.3)
    c.plot(rows.q,rows.A_mse,color=col,marker=marker,label=label,ms=3,mec=white,mew=.3)
    c.axhline(g.loc[task,'floor'],color=col,linestyle=':',lw=1.0)
c.set_yscale('log',base=10)
c.set_ylim(.195,540);c.set_yticks([.3,1,10,100],['0.3','1','10','100'])
c.set_ylabel('MSE, focal design')
l=[Line2D([],[],color=sea,marker='o',ms=3,label='G6 cold'),Line2D([],[],color=warm,marker='s',ms=3,label='G6 warm'),
   Line2D([],[],color=ink,ls=':',label='Rare events (a) or cell-choice floor (c)')]
fig.legend(handles=l,loc='lower center',ncol=3,fontsize=7,bbox_to_anchor=(.5,.005))
save(fig,"rank_panel")

