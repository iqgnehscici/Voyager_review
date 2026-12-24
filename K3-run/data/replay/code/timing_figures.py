"""T40. Exact arithmetic at extra display locations, not extra trials."""
from mixing_figures import R, plt, save, grid,title, np,pd,sea,ink,warm,mute,white
from cubic_peak import bound,F
import json
def plot():
    O=R/'cubic'
    a,b=plt.subplots(ncols=2,figsize=(6.4,2.52))[1]
    fig=a.figure
    a.set_position([.079,.193,.39,.67]);b.set_position([.566,.193,.422,.67])
    d=pd.read_csv(O/'contrasts.csv')
    y=d[d.kind=='primary'].set_index('key')
    x=np.arange(1,241)/100
    v=np.array([float(bound(F(i,100))[0]) for i in range(1,241)])
    g=x/(256*(1+4*x*x))
    p=json.load((O/'peak.json').open())
    grid(a);grid(b)
    title(a,'a','One-launch coefficient')
    title(b,'b','Direct checks of the signal')
    a.plot(x,v*1000,color=sea,label='All table counts')
    a.plot(x,g*1000,color=warm,ls='--',label='Covariance')
    a.scatter([p['best_z']['decimal']],[p['peak_lower']['decimal']*1000],s=24,c=ink,edgecolor=white,linewidth=.4,zorder=4)
    a.set(xlim=(0,2.4),xticks=[0,.5,1,1.5,2],ylim=(0,2.42),xlabel=r'Exposure  $z=x\sqrt{n}$',ylabel='Coefficient × 1,000')
    a.legend(fontsize=7.2,loc='upper right')
    a.annotate('Peak',(.388,1.749),(.074,2.07),fontsize=7.2,arrowprops=dict(arrowstyle='-',color=mute,lw=.6))
    for i,(k,s,c) in enumerate([('efficient','Score',sea),('cov','Covariance',warm),('skew','Skewness',mute)]):
        t=y.loc[k]
        b.errorbar(i,t.eff*1000,yerr=[[1000*(t.eff-t.eff_lo)],[1000*(t.eff_hi-t.eff)]],
                color=c,fmt='o',capsize=4,mec=white,mew=.7,ms=5.8)
    b.plot([-.26,.26],[float(bound(F(1,2))[0])*1000]*2,lw=1.2,color=ink,label='Large-array limit')
    b.plot([.74,1.26],[1000/1024]*2,lw=1.2,color=ink)
    b.plot([1.74,2.26],[0]*2,lw=1.2,color=ink)
    b.set(xticks=range(3),xticklabels=['Score','Covariance','Skewness'],ylim=(-.15,2.4),xlim=(-.45,2.45),
          xlabel=r'Side 768, $z=1/2$',ylabel='Efficiency × 1,000')
    b.legend(loc='upper right',fontsize=7.2)
    save(fig,'clock_constant')
if __name__=='__main__':plot()

