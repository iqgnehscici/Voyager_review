"""Supplementary detector diagnostics, no fitting. Source columns as named in S14."""
from mixing_figures import *
from scipy.special import ndtr
def mark(ax,k,m):
    ax.text(-.006,1.09,k,transform=ax.transAxes,fontweight='bold',fontsize=8.3)
    ax.text(.101,1.09,m,transform=ax.transAxes,fontweight='bold',fontsize=8.3)
def assays():
    fig=plt.figure(figsize=(6.63,4.45))
    a,b,c,d=[fig.add_axes([x,y,.382,.314]) for x,y in [( .091,.600),(.601,.600),(.091,.112),(.601,.112)]]
    for ax in (a,b,c,d):grid(ax)
    df=pd.read_csv(B/'two.csv')
    for i,(cc,ms) in enumerate(((warm,'s'),(sea,'o'))):
        u=df[df.id==i]
        for ky,ls in [('','-'),('moving_','--')]:
            y=u[ky+'rate']
            a.errorbar(u.n,y,yerr=np.stack([y-u[ky+'lo'],u[ky+'hi']-y]),color=cc,
                       marker=ms,ls=ls,ms=4,mfc=cc if not ky else 'white',elinewidth=.9,capsize=2)
    a.set(xlabel='Sites per cell  n',ylabel='Rejection probability',xscale='log',ylim=(-.045,1.04),xlim=(8,1120))
    a.set_xticks([12,48,192,768],['12','48','192','768']);a.minorticks_off()
    mark(a,'a','Two independent releases')
    label(a,11,.58,'Pure turns',sea,size=7.4);label(a,11,.304,'Swaps',warm,size=7.4)
    label(a,930,.55,'Solid   fixed cuts',ink,ha='right')
    label(a,930,.433,'Dashed   shrinking cuts',ink,ha='right')
    t=pd.read_csv(B/'weak.csv');ts=pd.read_csv(B/'sparse_student.csv')
    w=t[(t.n==192)&(t.L==512)];q=ts[ts.n==192];x=np.linspace(0,3.16,100)
    b.plot(x,ndtr(np.sqrt(2)*x-1.64485362695),color=ink,zorder=1)
    for i,(tab,cc,ms,lab) in enumerate([(w,sea,'o','All carriers'),(q,purple,'s','Two carriers')]):
        b.errorbar(tab.j+.048*(2*i-1),tab.rate,yerr=np.stack([tab.rate-tab.lo,tab.hi-tab.rate]),label=lab,
             marker=ms,color=cc,mec=cc,mfc='white',mew=.85,ls='',ms=3.6,elinewidth=.85,capsize=1.7,zorder=2)
    mark(b,'b','Weak signals')
    b.set(xlabel='Target information amplitude  u',ylabel='Rejection probability',xlim=(-.15,3.2),ylim=(-.045,1.045));b.set_xticks([0,1,2,3])
    b.legend(loc='lower right',fontsize=7.2)
    h=pd.read_csv(C/'rule.csv');h=h[h.n==192]
    cs=[sea,sea,ink,purple,purple,ink,ink]
    c.set(xlim=(-.55,6.55),ylim=(-.05,.62),ylabel='Separation',xlabel='Detector condition')
    c.set_xticks(range(7),['50%','80%','I+O','½ flip','¾ flip','×2','×4'])
    mark(c,'c','Detector errors')
    for i,u in enumerate(h.itertuples()):
        c.errorbar(i,u.sep,yerr=1.96*u.SE,color=cs[i],marker='o',ms=3.7,elinewidth=.92,capsize=2)
        c.hlines(u.limit,i-.32,i+.32,color=ink,lw=1)
    label(c,6.25,.565,'Bar   limit',ink,'right')
    label(c,6.25,.478,'Point   simulation',ink,'right')
    z=pd.read_csv(C/'baths.csv')
    d.set(xlim=(-.4,4.4),ylim=(-.045,1.05),ylabel='Total variation',xlabel='Shuffle duration at each end')
    d.set_xticks(np.arange(len(z)),['0','.25','1','3','10'])
    for key,clr,m in [('TVref',sea,'o'),('TValt',warm,'s'),('TVK',purple,'^')]:
        d.plot(np.arange(len(z)),z[key],color=clr,marker=m,mec='white',mew=.4,ms=4.2)
    label(d,4.22,.868,'Turns vs. uniform',warm,'right')
    label(d,4.22,.546,'Arms by table',purple,'right')
    label(d,4.22,.318,'Swaps vs. uniform',sea,'right')
    mark(d,'d','Nine-site permutation law')
    save(fig,'assays')
def partition():
    fig=plt.figure(figsize=(6.7,4.02))
    a,b,c=[fig.add_axes([x,.616,.269,.231]) for x in (.036,.366,.695)]
    fs=8.5
    def scheme(ax,idx,M,txt,small):
        ax.set(xlim=(0,3.18),ylim=(0,3.18));ax.set_axis_off()
        for i in range(3):
            for j in range(3):
                v=M[i,j]
                X=j*1.06; Y=(2-i)*1.06
                ax.add_patch(Rectangle((X,Y),1,1,fc={0:faint,1:sea,.5:'#8BC6BF',1/3:'#B2D9CF'}[v],ec='none'))
                label(ax,X+.5,Y+.5,{0:'0',1:'1',.5:'½',1/3:'⅓'}[v],white if v==1 else ink,'center',fs)
        ax.text(.5,1.385,idx,transform=ax.transAxes,fontsize=7.7,fontweight='bold',ha='center',color=mute)
        ax.text(.5,1.137,txt,transform=ax.transAxes,fontsize=9,fontweight='bold',ha='center',color=ink)
        ax.text(.5,-.204,small,transform=ax.transAxes,fontsize=8.1,ha='center',color=ink)
    scheme(a,'RANK  2',np.eye(3),'Read columns',r'2 marks   /   $O(1)$ releases')
    scheme(b,'RANK  1',np.array([[1,0,0],[0,.5,.5],[0,.5,.5]]),'Keep one column',r'4 marks   /   $\Theta(n^2)$ releases')
    scheme(c,'RANK  0',np.ones((3,3))/3,'Read rows',r'4 marks   /   $\Theta(n^4)$ releases')
    d=fig.add_axes([.089,.122,.379,.325]);e=fig.add_axes([.588,.122,.382,.325])
    for ax in [d,e]:grid(ax)
    u=pd.read_csv(R/'singular'/'keep.csv')
    lim=np.sqrt(np.pi/2)/(2*np.e)
    d.axhline(lim,color=ink,ls='--',lw=.8)
    for g,cc,m in [(.5,purple,'s'),(1,sea,'o')]:
        s=u[u.g==g];d.plot(s.n,s.norm,color=cc,marker=m,ms=4,mec='white',mew=.43)
    label(d,58,.405,'Half replacement',purple,'right',7.3);label(d,58,.363,'Pure turns',sea,'right',7.3)
    mark(d,'a','One intact cell')
    d.set(xlim=(2,64),ylim=(.208,.458),xlabel='Sites per cell  n',ylabel=r'$n\,\mathrm{TV}/\rho^2$')
    d.set_xticks([6,18,30,42,54]);d.set_yticks([.23,.3,.37,.44])
    t=pd.read_csv(O/'orthogonal.csv')
    mark(e,'b','Uniform overlap')
    e.axhline(2*lim,color=ink,ls='--',lw=.8)
    for j,cc,m in [(2,warm,'^'),(1,sea,'o')]:
        s=t[(t.h==j)&(t.g==1)&(np.isclose(t.q,3**-.5))]
        e.plot(s.n,s.rescaled,color=cc,marker=m,ms=4,mec='white',mew=.45)
    e.set(xlim=(1,47),ylim=(.225,1.335),xlabel='Sites per cell  n',ylabel=r'$\mathrm{TV}/\ell_n^h$')
    e.set_xticks([3,12,21,36,45]);e.set_yticks([.31,.46,.72,.98,1.24])
    label(e,45,1.123,'Two crossings',warm,'right',7.3);label(e,45,.943,'One crossing',sea,'right',7.3)
    save(fig,'readout')
if __name__=='__main__':
    assays();partition()

