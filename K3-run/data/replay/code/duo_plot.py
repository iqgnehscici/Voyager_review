"""G10. A score table, performance at the locked grid and dependence on observation scale."""
from mixing_figures import plt,np,pd,save,grid,sea,warm,mute,purple,ink,gold,faint,white,R
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
f=R/'duo'
df=pd.read_csv(f/'summary.csv',dtype={'T':str})
with np.load(f/'tables.npz',allow_pickle=False) as a:
    assert a['T'][0]=='044' and a['id'][0]==10007
    j=a['layout'].tolist().index(['last','4','none'])
    M=a['S'][0,j][:,np.argsort(a['order'][0])]/(30**2*3277*819)
assert np.all(M.argmax(1)==np.arange(30))
fig=plt.figure(figsize=(7.06,4.78))
A=fig.add_axes([.098,.625,.221,.290])
bar=fig.add_axes([.337,.625,.012,.290])
B=fig.add_axes([.564,.625,.400,.290])
C=fig.add_axes([.094,.148,.355,.303])
D=fig.add_axes([.576,.148,.388,.303])
for letter,s,x,y in [('a','Which two maps belong together?',.045,.953),
    ('b','Same 64 cells, different readouts',.529,.953),
    ('c','Correct launch among 30',.045,.492),('d','Contribution to regional variance',.529,.492)]:
    fig.text(x,y,f'({letter})   {s}',ha='left',fontweight='bold',fontsize=8.6)
colors=[sea,warm]
mp=LinearSegmentedColormap.from_list('BlueRed',[purple,'#F6F7F7',sea])
mm=A.imshow(M,interpolation='none',aspect='auto',norm=TwoSlopeNorm(vmin=M.min(),vcenter=0,vmax=M.max()),cmap=mp)
for k in 'xy':
    getattr(A,'set_'+k+'ticks')([0,9,19,29],[1,10,20,30])
A.set_xlabel('B launch after scoring',fontsize=7.4)
A.set_ylabel('A launch',fontsize=7.4)
cb=fig.colorbar(mm,cax=bar,ticks=[round(M.min()/50)*50 if round(M.min()/50)*50>M.min() else (int(M.min()/50))*50,0,round(M.max()/200-.5)*200])
cb.outline.set_visible(False)
cb.ax.tick_params(labelsize=6.9)
cb.set_label('Raw score',fontsize=7.1)
for ax in (B,C):
    ax.axhline(1/30,lw=.9,ls=(0,(3,2)),color=mute,zorder=1)
    ax.set_ylim(-.018,1.071)
    ax.set_yticks([0,.25,.5,.75,1])
    ax.yaxis.set_major_formatter(PercentFormatter(1,0))
    grid(ax)
B.set_xticks(range(4),['Same','One cell','Half box','Speed'])
B.set_xlim(-.46,3.46)
def subset(t,m=None,shift='none',view='last'):
    ss=df[(df['T']==t)&(df['view']==view)&(df['shift']==shift)]
    if m:return ss[ss['m']==m].iloc[0]
    return ss
for i,(t,col,mk) in enumerate(zip(['044','056'],colors,['o','s'])):
    y=[subset(t,4,d,v)['p'] for d,v in [('none','last'),('near','last'),('far','last'),('none','speed')]]
    x=np.arange(4)+(i-.5)*.24
    B.vlines(x,0,y,color=col,lw=1)
    B.scatter(x,y,s=22,marker=mk,fc=col if not i else white,ec=col,zorder=4,lw=1.1)
    p=subset(t)
    q=subset(t,shift='near')
    xx=np.arange(7)
    for ax in (C,D):
        ax.set_xticks(xx,['1','2','4','8','16','32','64'])
        ax.set_xlim(-.20,6.20);ax.set_xlabel('Cells per side',fontsize=7.4)
        if i==0:ax.axvspan(1.80,2.20,fc=faint,alpha=.72,zorder=0,lw=0)
    C.plot(xx,p.p,lw=1.2,marker=mk,ms=4,mec=col,mfc=col if not i else white,color=col)
    D.plot(xx[1:],100*p.fraction.iloc[1:],lw=1.2,marker=mk,ms=4,mec=col,mfc=col if not i else white,color=col)
    C.plot(xx[1:],q.p,color=col,ls=(0,(1,2)),lw=1.2)
    D.plot(xx[1:],100*q.fraction,color=col,ls=(0,(1,2)),lw=1.2)
D.set_ylim(-3.6,32);D.set_yticks([0,10,20,30],['0%','10%','20%','30%'])
grid(D)
B.set_ylabel('Correct launch',fontsize=7.4)
C.set_ylabel('Correct launch',fontsize=7.4)
D.set_ylabel('Lost on reassignment',fontsize=7.4)
handles=[Line2D([],[],color=col,marker=mk,ls='',mfc=col if i==0 else white,ms=4.6,label=t)
   for i,(col,mk,t) in enumerate([(sea,'o','0.44'),(warm,'s','0.56')])]
handles.extend([Line2D([],[],color=mute,lw=1.25,ls=ls,label=name) for ls,name in
    [('-','Same cell'),((0,(1,2)),'One-cell translation'),((0,(3,2)),'Chance (1/30)')]])
fig.legend(handles=handles,ncol=5,loc='lower center',bbox_to_anchor=(.5,-.002),fontsize=7.2,columnspacing=1.45,handlelength=1.65)
save(fig,'rank_duo')

