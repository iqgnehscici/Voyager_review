"""Supplement figures. Uses recorded summaries only. No fitting or new tests."""
from paper_figures import (np,pd,plt,R,S,L,save,title,rule,X,D,labels,G2,G4,iid,wave,ink,grid,white,muted,Line2D)
def read(name):
    return pd.read_csv(S/(name+'.csv'),dtype={'T':str})
def layout(width=6.37,height=2.68):
    f=plt.figure(figsize=(width,height))
    axes=[f.add_axes([.069+i*.325,.258,.258,.598]) for i in range(3)]
    return f,axes
def weighted():
    f,(a,b,c)=layout()
    frame=read('cell_end').query('g in [2,4] and T=="050" and mode=="raw" and sub==0')
    for ax,t in zip([a,b,c],['(a)  Weighted sums','(b)  Difference','(c)  Squared distance']):
        title(ax,t,.085)
        ax.set_xticks(X,labels,fontsize=7.45);ax.set_xlim(-.36,4.37)
        ax.set_xlabel('Cells')
        ax.tick_params(axis='y',labelsize=7.5)
        rule(ax,0.)
    a.set_yscale('symlog',linthresh=1.,linscale=.65)
    a.set_ylim(-.22,3900)
    a.set_yticks([0,1,10,100,1000],['0','1','10','100','1000'])
    b.set_yscale('symlog',linthresh=1.,linscale=.68)
    b.set_ylim(-2300,23)
    b.set_yticks([-1000,-100,-10,-1,0,1,10],['−1k','−100','−10','−1','0','1','10'])
    c.set_ylim(-.07,.96);c.set_yticks([0,.2,.4,.6,.8])
    for g,h,m,dx in [(2,G2,'o',-.069),(4,G4,'s',.069)]:
        t=frame[frame.g==g]
        for ax,col,style in [(a,'Dw','-'),(a,'Bw','--'),(b,'gapw','-'),(c,'discordance_floor','-')]:
            u=t[t.measure==col].set_index('d').loc[D]
            ax.plot(X+dx,u['mean'],color=h,marker=m,mec=h,mfc=h if style=='-' else white,ms=3.5,ls=style,lw=.94)
            ax.vlines(X+dx,u.lo1,u.hi1,colors=h,lw=.94)
    f.legend([Line2D([0],[0],color=G2,marker='o',ms=3.4),Line2D([0],[0],color=G4,marker='s',ms=3.4),
        Line2D([0],[0],color=ink),Line2D([0],[0],ls='--',color=ink)],
        ['G2','G4',r'$D_w$',r'$B_w$'],loc='lower center',bbox_to_anchor=(.5,.008),ncol=4)
    save(f,'weighted')
def histories():
    f,(a,b,c)=layout()
    sub='g==2 and T=="050" and sub==0 and mode=="raw"'
    t=read('times').query(sub)
    z=read('cell_times').query(sub)
    for ax,tit in zip((a,b,c),['(a)  Mean overlap','(b)  Count variance','(c)  Opposing changes']):
        title(ax,tit,.085);rule(ax,0)
        ax.set_xscale('log')
        ax.set_xticks([.03,.1,.3,1,3,10],['.03','.1','.3','1','3','10'],fontsize=7.4)
        ax.set_xlim(.023,14);ax.set_xlabel('Delay')
        ax.tick_params(axis='y',labelsize=7.5)
    a.set_ylim(-.03,1.065);b.set_ylim(-.10,3.38);c.set_ylim(-.08,1.525)
    c.axhline(1,color=muted,ls=':',lw=.8)
    handles=[]
    def vals(x,col):return x[x.measure==col].sort_values('lag').reset_index(drop=True)
    delay=vals(t,'t')['mean']
    for ax,col,h,m,name in [(a,'Q',G2,'o',r'$Q$'),(b,'chi',G2,'o',r'$\chi$'),(b,'I',iid,'D',r'$i_0$')]:
        u=vals(t,col)
        ax.fill_between(delay,u.lo1,u.hi1,color=h,alpha=.17,lw=0)
        handles.extend(ax.plot(delay,u['mean'],color=h,marker=m,ms=3.2,lw=1.,label=name))
    for d,h,m in [(2,G2,'o'),(4,G4,'s'),(8,wave,'^')]:
        dz=vals(z[z.d==d],'D')['mean']
        y=dz/(2*4096*vals(t,'I')['mean'].replace(0,np.nan))
        handles.extend(c.plot(delay,y,color=h,marker=m,ms=3.25,lw=1.,label=str(d**3)+' cells'))
    f.legend(handles,[h.get_label() for h in handles],ncol=6,loc='lower center',bbox_to_anchor=(.5,.008))
    save(f,'history')
def envelope():
    f,(a,b,c)=layout()
    title(a,'(a)  Level probabilities',.085)
    title(b,'(b)  Equal-level signal',.085)
    title(c,'(c)  Finite bound',.085)
    q=pd.read_csv(L/'envelope.csv')
    for ax in [a,b,c]:
        ax.tick_params(axis='y',labelsize=7.5)
        ax.grid(True,axis='y',color=grid,lw=.52,zorder=0);ax.set_axisbelow(True)
    r=8;M=2*r+1;F=r//2+1
    x=(np.arange(M)+.5)/M
    w=F/M*(np.sinc(F*(x-.5))/np.sinc(x-.5))**2
    a.bar(np.arange(M),w,color=G2,width=.77)
    a.axhline(1/M,color=G4,ls='--',lw=1.)
    a.set_xlabel('Level index, r = 8');a.set_xticks([0,4,8,12,16]);a.set_ylim(0,.325)
    a.set_yticks([0,.1,.2,.3])
    rv=q.r.unique()
    def kernel(r,env):
        M=2*r+1 if env else r+1
        F=r//2+1 if env else 1
        x=(np.arange(M)+.5)/M
        w=F/M*(np.sinc(F*(x-.5))/np.sinc(x-.5))**2
        gap=np.sin(np.pi*x)*.25*np.sin(np.pi/(2*M))
        return r**2*(w*w)@(gap*gap)
    b.set_xscale('log',base=2);b.set_yscale('log')
    for env,h,m in [(True,G2,'o'),(False,G4,'s')]:
        b.plot(rv,[kernel(r,env) for r in rv],color=h,marker=m,markersize=2.5,lw=.95,linestyle='-' if env else '--')
    b.set_ylim(0.000008,.06)
    b.set_yticks([1.e-5,1.e-4,1.e-3,1.e-2])
    c.set_yscale('log');c.set_xscale('log',base=2)
    c.set_ylim(.8,2400)
    sel=q[q.n==2**31]
    c.fill_between(sel.r,sel.X_root_lower.clip(lower=.1),sel.X_root_upper,alpha=.2,color=G2)
    c.plot(sel.r,sel.X_root_lower.clip(lower=.1),color=G2,linewidth=1)
    c.plot(sel.r,sel.X_root_upper,color=G2,linewidth=1)
    c.axhline(sel.O_root_upper.iloc[0],color=G4,ls='--',lw=1.)
    for ax in [b,c]:
        ax.set_xticks([1,16,256,4096],['1','16','256','4096'],fontsize=7.35)
        ax.set_xlabel('Joint tags, r')
    f.legend([Line2D([0],[0],color=G2),Line2D([0],[0],ls='--',color=G4)],
        ['Weighted levels (a,b)  /  X (c)','Uniform (a,b)  /  O upper bound (c)'],
        loc='lower center',bbox_to_anchor=(.5,.008),ncol=2,fontsize=7.6)
    save(f,'envelope')
if __name__=='__main__':
    weighted()
    histories()
    envelope()
