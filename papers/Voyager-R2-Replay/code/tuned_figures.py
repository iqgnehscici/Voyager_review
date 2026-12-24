"""Reading-cell design, finite costs, independent weak-mark and interval checks."""
from mixing_figures import (F,R,sea,warm,ink,mute,faint,pale,white,purple,
    plt,save,np,pd,grid,Line2D,FancyBboxPatch,Rectangle)
from matplotlib.ticker import FuncFormatter
import json,sys
O=R/'tuned'
def head(a,s,x=-.01):
    a.text(x,1.07,s,weight='bold',size=8.55,transform=a.transAxes)
def masks():
    fig=plt.figure(figsize=(7.05,2.71))
    a=fig.add_axes([.008,.092,.434,.79])
    a.set_axis_off();a.set(xlim=(-.54,7.70),ylim=(-1.2,4.33))
    head(a,'(a)   Two choices of terminal partition',.01)
    for idx,(x,ttl,col) in enumerate([(0,'A   Read all 171',mute),(4.,'B   Sample 2 to 5',sea)]):
        A=np.array([[23,17,17],[17,20,20],[17,20,20]])
        A+=idx*np.array([[0,0,0],[0,1,-1],[0,-1,1]])
        a.text(x+1.5,3.87,ttl,size=7.5,ha='center',color=col,weight='bold')
        for i in range(3):
            a.text(x+i+.5,3.18,'Old '+str(i+1),size=6.2,ha='center',color=mute)
            a.text(x-.1,2.5-i,str(i+1),size=6.8,va='center',ha='right',color=mute)
            for j in range(3):
                alt=(i*j and idx)
                f=sea if i==j else warm
                a.add_patch(Rectangle((x+j,2-i),1,1,facecolor=f if alt else pale,edgecolor='white',linewidth=1.2))
                a.text(x+j+.5,2.5-i,str(A[i,j]),ha='center',va='center',color=white if alt else ink,size=9.2,weight='bold' if alt else 'normal')
    a.text(3.5,-.44,'Rows are new cells. Every margin remains 57.',ha='center',fontsize=7.25)
    a.text(3.5,-.98,'Two entries gain a site',color=sea,ha='right',size=7)
    a.text(3.5,-.98,'   Two lose a site',color=warm,ha='left',size=7)
    b=fig.add_axes([.558,.216,.418,.664]);grid(b)
    head(b,'(b)   At fixed sites per cell, m = 1',-.055)
    r=pd.read_csv(O/'boundary_compare.csv')
    for k,c,t in [(5,sea,'o'),(2,purple,'s')]:
        d=r[r.k==k].sort_values('n')
        b.plot(d.n,d.ratio,marker=t,color=c,label=str(k)+' sampled',mec=white,mew=.55,ms=4.3)
    b.set_yscale('log')
    b.axhline(1,color=ink,linestyle='--',lw=.75)
    b.set(ylabel=r'$H_B^2\,/\,H_A^2$',xlabel='Sites per cell, n',xlim=(4,62),ylim=(.008,26000))
    b.set_xticks([6,18,30,42,54,60])
    b.text(6,1.65,'B larger',color=mute,size=6.8)
    b.text(35,.105,'A larger',color=mute,size=6.8)
    b.legend(loc='upper left',fontsize=7)
    save(fig,'moving')
def moments():
    fig=plt.figure(figsize=(7.05,2.63))
    a=fig.add_axes([.08,.212,.367,.649]);grid(a)
    d=pd.read_csv(O/'marks.csv');d=d[d.rho=='1/n']
    for t,c,m,s in [('tuned',sea,'o',r'$54m^2 + 3m$'),('offset',warm,'s',r'$54m^2$')]:
        x=d[d.series==t].sort_values('n')
        a.plot(x.n,x.ratio,marker=m,color=c,label=s,ms=4.3,mec=white,mew=.45)
    a.set(xscale='log',yscale='log',ylabel=r'$H^2(k=5)\,/\,H^2(k=4)$',xlabel='Sites per cell, n',ylim=(2,3.5e6))
    a.set_xticks([100,10000,1e6]);a.legend(title='Size sequence',loc='upper left',fontsize=7,title_fontsize=7.2)
    head(a,r'(a)   Adding one mark when $\rho=1/n$',-.09)
    b=fig.add_axes([.589,.212,.385,.649]);grid(b)
    r=pd.read_csv(O/'residuals.csv')
    r=r[(r.rho==1)&(r.a==0)&(r.b==0)].sort_values('m')
    for t,m,c,z in [('raw1','^',mute,'Raw'),('res1','o',sea,'Fourth removed')]:
        b.plot(r.m,r[t],color=c,marker=m,label=z,ms=4.2,mec=white,mew=.55)
    b.axhline(float(r.target.iloc[0]),color=ink,ls='--',lw=.75)
    b.set(xscale='log',ylabel=r'$n^3 \Delta E\, J_1$',xlabel='Overlap parameter, m',ylim=(-1.55,1.65))
    b.set_xticks([1,4,16,64,256]);b.xaxis.set_major_formatter(FuncFormatter(lambda x,i:'%d'%x))
    b.legend(loc='lower right',fontsize=7.05)
    head(b,r'(b)   Off tune at $\rho=1$,  $n=54m^2$',-.11)
    save(fig,'fifth')
def finite():
    fig=plt.figure(figsize=(7.05,2.87))
    d=pd.read_csv(O/'finite_intervals.csv')
    for j,(g,ttl,L) in enumerate([(1,'Only turns',64),(.5,'Partial substitution',1024)]):
        a=fig.add_axes([.078+.495*j,.19,.39,.665]);grid(a)
        x=d[(d.g==g)&(d.L==L)]
        a.axhline(.1,color=mute,ls=':',lw=1.2)
        for v,c,m,s in [(0,warm,'s','Even split'),(1,sea,'o','Two sites changed')]:
            y=x[x.r==v].sort_values('k')
            a.plot(y.k,(y.lo+y.hi)/2,color=c,marker=m,ms=3.65,mec=white,mew=.4,label=s)
            a.vlines(y.k,y.lo,y.hi,color=ink,lw=.8)
            if v==0:a.axhline(float(y.hi.iloc[-1]),ls='--',color=warm,lw=.8)
        a.set(xlabel='Uniformly sampled marks, k',ylim=(-.017,.52),xlim=(.6,18.5))
        a.set_xticks([1,3,6,9,12,15,18])
        a.set_yticks([0,.1,.2,.3,.4,.5])
        a.text(1.35,.11,'10%',fontsize=6.5,color=mute)
        if j==0:a.set_ylabel('Optimal error')
        if j==1:a.legend(fontsize=6.7,loc='upper right',bbox_to_anchor=(1.02,1.015))
        head(a,'('+('ab'[j])+')   '+ttl+'   /   '+str(L)+' runs',-.07)
    save(fig,'eighteen')
if __name__=='__main__':
    for t in sys.argv[1:] or ['masks','moments','finite']:
        {'masks':masks,'moments':moments,'finite':finite}[t]()

