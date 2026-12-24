"""The two independent time windows in protocol 16."""
from mixing_figures import (F,R,sea,warm,purple,ink,mute,faint,pale,gold,white,
    plt,save,np,pd,grid)
def plot():
    a=pd.read_csv(R/'orbits/amplitude.csv')
    p=pd.read_csv(R/'orbits/profiles.csv')
    fig=plt.figure(figsize=(7.0,2.72))
    l=fig.add_axes([.097,.20,.35,.64])
    r=fig.add_axes([.553,.20,.42,.64])
    for ax,n,t in [(l,'a','Initial force predicts the sign channel'),
                   (r,'b','Loss of additive structure')]:
        ax.set_xscale('log'); grid(ax)
        ax.text(-.12,1.115,'('+n+')',transform=ax.transAxes,weight='bold',size=8.4)
        ax.text(.01,1.115,t,transform=ax.transAxes,weight='bold',size=8.1)
    for lag,c,m,name in [(7.5e-5,sea,'o','Step $h$'),(3.75e-5,warm,'s','Half step')]:
        use=a[(a.channel=='sites')&(a.model=='smooth')&np.isclose(a.step,lag)]
        t=use.t*1e3
        theory=use.R0/(1-4/use.m**2)**2
        if c==sea:
            l.loglog(t,theory,'-',lw=1.05,color=ink,label=r'$t^6$ prediction')
        l.loglog(t,use.corrected_R,ls='',marker=m,mew=.85,color=c,ms=5.7 if c==sea else 3.3,
                      mfc='none' if c==sea else c,label=name)
    l.set_xticks([1.5,3,6,12,24],['1.5','3','6','12','24']);l.minorticks_off()
    l.set_xlabel(r'Lag $t$  ($10^{-3}$)');l.set_ylabel(r'Corrected energy ratio')
    l.set_ylim(8e-16,4e-7);l.set_yticks(10.**np.arange(-15,-6,2))
    l.legend(loc='upper left',fontsize=6.8)
    r.axhline(.2,ls=(0,(3,2)),c=mute,lw=1.)
    r.text(.035,.205,'Random assignment of names',size=6.8,color=mute)
    for arm,shell,name,c,m in [('main','near','Near',sea,'o'),('main','far','Far',warm,'s')]:
        g=p[(p.channel=='all')&(p.arm==arm)&(p.shell==shell)]
        r.plot(g.t,g.mean_R,color=c,label=name,marker=m,ms=3.9,mec='white',mew=.5)
    r.set_xticks([.03,.1,.3,1,3,10],['0.03','0.1','0.3','1','3','10']);r.minorticks_off()
    r.set_ylim(-.009,.235);r.set_ylabel(r'Mean variance fraction $R$')
    r.set_yticks([0,.05,.10,.15,.20]);r.set_xlabel(r'Lag $t$  (reduced units)')
    r.legend(loc=(.02,.38),fontsize=7.2)
    save(fig,'assignment')
if __name__=='__main__':plot()

