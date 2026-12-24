"""Plots for the palette experiment. Inputs are scored tables, plus exact small lattices.
No cell exclusions in the full launch confusion and reporting tables. Panels
focus on the largest registered size and specified laws, detailed in captions.
"""
from mixing_figures import (R, plt, grid, save, title, np, pd, ink, sea, warm, purple,
                            white, mute, gold, faint, Circle, label, Rectangle, arrow)
from matplotlib.patches import Polygon
DYE=[sea,"#D46D21","#35559A","#862D72"]
TONE=['#E5F5F1','#FDF2DE','#E5F0FF','#F5E8F6']
def xy(i,j):
    return np.array([i+j*.5, np.sqrt(3)*.5*j])
def dye(code,i,j):
    c=(i-j)%3
    d=(i+j-1-int(c==0))%3
    if code=='c':return c
    if code=='d':return d
    if 1<=i<5 and 1<=j<5:return [0,3,1][d]
    return c
def classes(ax,code,letter,heading):
    ax.set(aspect='equal',xlim=(-.54,8.04),ylim=(-.55,4.88))
    ax.axis('off')
    title(ax,letter,heading,8.25)
    if code=='R':
        ax.add_patch(Polygon([xy(*t) for t in [(.59,.59),(4.41,.59),(4.41,4.41),(.59,4.41)]],
                             fc=TONE[3],ec=DYE[3],lw=.8,ls=(0,(3,1.8))))
    for i in range(6):
        for j in range(6):
            for di,dj in [(1,0),(0,1),(-1,1)]:
                if 0<=i+di<6 and j+dj<6:
                    f=dye(code,i,j)
                    eq=(f==dye(code,i+di,j+dj)) and code!='R'
                    ax.plot(*np.stack([xy(i,j),xy(i+di,j+dj)]).T, lw=2 if eq else .61,
                            color=DYE[f] if eq else '#B4C5CD',zorder=1)
    if code!='R':
        for z,lis,col in [('U',[(1,1),(2,1),(1,2)],warm),
                          ('D',[(4,4),(4,3),(3,4)],ink)]:
            pts=np.stack([xy(*q) for q in lis])
            ax.add_patch(Polygon(pts,ec=col,fc='none',lw=1.25,zorder=1.5))
            t=pts.mean(axis=0)
            label(ax,*t,z,col,'center',6.1,weight='bold')
    else:
        rare=[(i,j) for i in range(6) for j in range(6) if dye(code,i,j)==3]
        assert set(rare)=={(2,3),(3,2),(3,3)}
        ax.add_patch(Polygon([xy(*t) for t in rare],ec=purple,fc=TONE[3],lw=1.6,zorder=1.5))
    for i in range(6):
        for j in range(6):
            f=dye(code,i,j)
            v=xy(i,j)
            ax.add_patch(Circle(v,.248,fc=DYE[f],ec=white,lw=.54,zorder=2))
            label(ax,*v,str(f),white,'center',5.85,weight='bold',zorder=3)
def geometry():
    fig=plt.figure(figsize=(7.05,1.995))
    for i,(c,desc,line) in enumerate([('c','Three colors, c','Every face has three colors'),
                              ('d',r'Trimer marking, $d_{\rm t}$','All up faces have two colors'),
                              ('R','A patch of color 3, R','Neighbors keep the local code')]):
        a=fig.add_axes([.023+.333*i,.183,.29,.70])
        classes(a,c,'abc'[i],desc)
        label(a,.5,-.12,line,ink,'center',7.2,transform=a.transAxes)
    save(fig,'color_geometry')
def whisk(a,x,y,low,high,col,fmt,ls='-',sz=4.5,lw=1.3,lbl=None):
    x=np.array(x);y=np.array(y)
    return a.errorbar(x,y,yerr=np.array([y-np.array(low),np.array(high)-y]),color=col,ls=ls,
                      marker=fmt,ms=sz,lw=lw,capsize=1.8,capthick=.9,label=lbl,
                      markeredgewidth=.42,markeredgecolor=white,elinewidth=.76,zorder=4)
def hot(a,d,letter='a'):
    grid(a)
    title(a,letter,'Same mean, different swaps')
    for s,col,marker,lab in [('F',warm,'s','Three (F)'),('R',sea,'o','Four (R)')]:
        m=d[(d.code==s)&(d.l==576)&(d.law=='H')&(d.d==0)&(d.relative_reset==0)&(d.rule!='known-zero')].sort_values('f')
        assert len(m)==6
        whisk(a,m.f,m.acc,m.lo,m.hi,col,marker,ls='--' if s=='F' else '-',lbl=lab)
    a.set(xticks=[0,.25,.5,.75,1],xticklabels=['0','¼','½','¾','1'],xlim=(-.035,1.04),
          yticks=[0,.25,.5,.75,1],ylim=(-.026,1.065),xlabel='Fraction of island packets',ylabel='Swap recall')
    a.legend(loc='center right',fontsize=7.1)
def rare(a,letter='b'):
    d=pd.read_csv(R/'rare'/'confusion.csv')
    v=d[(d.law=='D')&(d.kappa==3)&(d.experiment=='permutation')&(d.reading=='full')]
    grid(a)
    title(a,letter,'Downward turns')
    for s,col,marker,lab in [('G',mute,'s','Abundant G'),('R',sea,'o','Scarce R')]:
        m=v[v.code==s].sort_values('q')
        assert len(m)==4
        whisk(a,range(4),m.acc,m.lower,m.upper,col,marker,ls='--' if s=='G' else '-',lbl=lab)
    a.set(xticks=range(4),xticklabels=['16','256','1,296','4,096'],xlim=(-.18,3.21),yticks=[0,.25,.5,.75,1],ylim=(-.026,1.065),
          xlabel='Event scale, m',ylabel='Down recall')
    a.legend(loc='lower right',fontsize=7.1)
def palette():
    fig=plt.figure(figsize=(7.05,2.12))
    d=pd.read_csv(R/'stress'/'scores.csv')
    a=fig.add_axes([.066,.212,.259,.63]);b=fig.add_axes([.415,.212,.231,.63]);c=fig.add_axes([.739,.212,.241,.63])
    hot(a,d)
    rare(b)
    grid(c)
    s=d[(d.l==576)&(d.f==-1)&(d.code=='R')&(d.d==0)&(d.relative_reset==0)&(d.rule=='known-band')].set_index('law').loc[list('UDBS')]
    title(c,'c','A finite array')
    c.bar(range(4),s.acc,fc=sea,width=.78,zorder=3)
    c.errorbar(range(4),s.acc,yerr=[s.acc-s.lo,s.hi-s.acc],color=ink,ls='none',elinewidth=.9,capsize=2,capthick=.8,zorder=4)
    c.set(ylim=(-.026,1.065),xticks=range(4),xticklabels=['Up','Down','Both','Pair'],yticks=[0,.25,.5,.75,1],
          xlabel='Applied law',ylabel='Recall, R')
    for p,x in enumerate(s.acc):label(c,p,x-.124,f'{x:.3f}'[1:],white,'center',6.75,weight='bold',zorder=5)
    save(fig,'color_recall')
def effects():
    fig=plt.figure(figsize=(6.4,2.46))
    a=fig.add_axes([.084,.192,.37,.66]);b=fig.add_axes([.592,.192,.378,.66])
    d=pd.read_csv(R/'trimer'/'moments_mc.csv')
    d=d[(d.l==768)&(d.time==0)&(d.theta==0)]
    grid(a);grid(b)
    x=[-1,0,1]
    title(a,'a','Changing the spatial marking')
    for k,title0,c,j,off in [('c','Ordinary',ink,'s',-.04),('d','Trimer',sea,'o',0),('e','Reflected',warm,'^',.04)]:
        u=d[d.code==k].sort_values('u');assert len(u)==3
        xx=np.array(x)+off
        y=u.J2_over_m;e=2*u.J2_se/u.m
        whisk(a,xx,y,y-e,y+e,c,j,'-' if k!='c' else '--',lbl=title0)
    a.set(xlim=(-1.14,1.14),xticks=x,xticklabels=['Down','Both','Up'],ylim=(-.14,4.53),yticks=range(5),
          ylabel=r'$\langle J^2\rangle/m$',xlabel='Applied law')
    a.legend(loc='upper center',fontsize=6.7,ncol=2,handlelength=.88)
    title(b,'b','Changing the local rule')
    d=pd.read_csv(R/'rare'/'crossed.csv')
    d=d[(d.q==8)&(d.kappa==3)&(d.law=='D')&(d.experiment=='actual')&d.code.isin(['G','R'])]
    for i,k in enumerate(('G','R')):
        v=d[d.code==k].set_index('rule').loc[['all4_JA','all4_XY','all4_XYband']]
        px=np.arange(3)+.35*(i-.5);y=v.success/4096
        b.bar(px,y,width=.32,color=[mute,sea][i],label=['G, abundant','R, scarce'][i])
        for pos,h,s in zip(px,y,v.success):label(b,pos,h+.04,str(s),ink,'center',6.8)
    b.set(xlim=(-.54,2.54),xticks=range(3),xticklabels=['Norm','Zeros','Bands'],ylim=(0,1.14),yticks=[0,.25,.5,.75,1],ylabel='Down recall',xlabel='Local rule on the same paths')
    b.legend(loc='upper left',ncol=2,fontsize=6.9)
    save(fig,'color_compound')
def reporting():
    d=pd.read_csv(R/'stress'/'scores.csv')
    d=d[(d.l==576)&(d.f.isin([-1,1]))]
    fig=plt.figure(figsize=(6.4,2.4))
    for i in range(2):
        a=fig.add_axes([.082+.506*i,.20,.388,.65])
        title(a,'ab'[i],['Reporting losses','Replacing a color'][i]);grid(a)
        z=d[(d.code=='R')&(d.rule=='known-band')]
        z=z[z.d==0] if i else z[z.relative_reset==0]
        key='relative_reset' if i else 'd'
        for k,m,l,col in [('U','^','Up',ink),('D','v','Down',warm),('B','D','Both',purple),('S','s','Pair',mute),('H','o','Islands',sea)]:
            y=z[z.law==k].sort_values(key)
            whisk(a,range(len(y)),y.acc,y.lo,y.hi,col,m,'--' if k in 'SH' else '-',sz=4.2,lbl=l)
        a.set(xticks=range(len(y)),xticklabels=['0','.01','.05','.25','1'] if i else ['0','.01','.05','.20'],
              xlim=(-.12,len(y)-.88),yticks=[0,.25,.5,.75,1],ylim=(0,1.07),ylabel='Recall, R',
              xlabel=r'Reset probability divided by $x$' if i else 'Loss probability')
        if not i:a.legend(loc='lower left',ncol=3,fontsize=6.8)
    save(fig,'color_reporting')
if __name__=='__main__':
    geometry()
    palette()
    effects()
    reporting()

