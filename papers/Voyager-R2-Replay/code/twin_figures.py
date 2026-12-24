"""Paired-release design and decision frequencies. Use T30 results only."""
from mixing_figures import (F,R,sea,warm,ink,mute,faint,pale,white,purple,
    plt,save,np,pd,grid,Line2D,FancyBboxPatch)
def plot():
    df=pd.read_csv(R/'twin/cameras.csv')
    fig=plt.figure(figsize=(7.05,2.55))
    a=fig.add_axes([.009,.052,.397,.84]);a.set_axis_off();a.set(xlim=(0,1),ylim=(0,1))
    a.text(0,.968,'(a)   Two releases under one schedule',weight='bold',size=8.35)
    def edge(x,y,u,v,col=mute):
        a.annotate('',xy=(u,v),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',
                        lw=.75,color=col,shrinkA=.8,shrinkB=.5,mutation_scale=7))
    def box(x,y,m,t,face=sea,fg=white,h=.127):
        a.add_patch(FancyBboxPatch((x-m/2,y-h/2),m,h,boxstyle='round,pad=.005,rounding_size=.023',
                                 edgecolor='none',facecolor=face))
        a.text(x,y,t,color=fg,ha='center',va='center',fontsize=7.6)
    a.text(.084,.827,'Endpoint',ha='center',size=6.75,color=mute)
    a.text(.4,.827,'Two views',ha='center',size=6.75,color=mute)
    a.text(.70,.827,'Difference',ha='center',size=6.75,color=mute)
    for k,(y,c) in enumerate([(.617,sea),(.221,warm)]):
        box(.092,y,.16,'$Z^{(%d)}$'%(k+1),c)
        for j,t in enumerate([y+.093,y-.093]):
            edge(.172,y,.30,t,c);box(.385,t,.16,r'$X_{%d%d}$'%(k+1,j+1),pale,ink,.126)
            d=.615-.395*j
            edge(.468,t,.62,d,sea if not j else warm)
        box(.70,y,.15,'$D_%d$'%(k+1),pale,ink)
        edge(.78,y,.864,.42,c)
    box(.922,.42,.116,'$S$',ink)
    a.text(.50,.004,'Independent events. Independent errors across views.',ha='center',fontsize=7.05)
    ax=fig.add_axes([.495,.215,.477,.64]);grid(ax)
    ax.text(-.085,1.078,'(b)   Chance to reject swaps,  n = 192',weight='bold',size=8.35,transform=ax.transAxes)
    for name,l,c,ms in [('exact_50','50% direct',sea,'o'),('photon_50','50% photons',warm,'s'),
                        ('photon_75','75% photons',purple,'^')]:
        d=df[(df.n==192)&(df.name==name)]
        ax.plot(d.L,d.cross_rate,marker=ms,c=c,label=l,ms=4.1,mec=white,mew=.5)
    ax.set_xscale('log',base=2);ax.set(ylim=(-.04,1.055),xlim=(14,592))
    ax.set_xticks(d.L,[str(k) for k in d.L])
    ax.set_yticks([0,.25,.5,.75,1])
    ax.set_xlabel('Independent releases (two per block)')
    ax.legend(fontsize=6.9,loc='upper left',handlelength=1.6)
    save(fig,'twins')
if __name__=='__main__':plot()

