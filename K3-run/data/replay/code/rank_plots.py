"""Rank paper. Rank-interval example and G6 results. No G7 file opened."""
from mixing_figures import (R, plt, grid, save, title, np, pd, ink, sea, warm,
                            purple,white, mute, gold, faint, pale, Rectangle, arrow)
from matplotlib.patches import Arc
import json
def example():
    proof=json.loads((R/'crosspairs/decision.json').read_text())['inversion']['120']
    fig=plt.figure(figsize=(7.06,2.18))
    a=fig.add_axes([.012,.197,.297,.658])
    b=fig.add_axes([.388,.197,.236,.658])
    c=fig.add_axes([.742,.197,.239,.658])
    title(a,'a','Nested rank pairs',8.3);title(b,'b','Regional effect',8.3);title(c,'c','Cold ensemble',8.3)
    # A and B are the two colors. Equal left/right choices are independent by row or common.
    a.set_xlim(.22,8.78);a.set_ylim(-1.18,5.4)
    for i,u in enumerate([1,0,0,1]):
        y=3.55-.92*i
        left=i+1;right=8-i
        a.plot([left,right],[y,y],color=mute,lw=.85,zorder=2)
        for j in [left,right]:
            a.plot([j,j],[-.04,y],color=faint,lw=.6,zorder=1)
            col=warm if ((j==left)==bool(u)) else sea
            a.plot([j],[y],'o',ms=11.5,mec=white,mew=.45,color=col,zorder=3)
            a.text(j,y,"A" if col==sea else "B",color=white,va='center',ha='center',fontsize=6.3,fontweight='bold')
            a.text(j,-.24,str(j),ha='center',va='center',fontsize=7.2)
    a.text(4.5,4.61,'Each pair can flip',fontsize=7.1,ha='center',color=mute)
    a.text(4.5,-1.02,'Rank within one species',fontsize=7.4,ha='center')
    a.set_axis_off()
    m=np.arange(2,11)
    for val,col,mrk in [(m,sea,'o'),((4*m*m-1)/(3*m*m),warm,'s')]:
        b.plot(m,val,color=col,marker=mrk,ms=3.5,mec=white,mew=.38)
    b.set(xlim=(1.6,10.4),ylim=(0,11),xticks=[2,4,6,8,10],yticks=[0,2,4,6,8,10],xlabel=r'Pairs $m$',ylabel=r'Variance ratio $\Xi$')
    b.text(2,9.35,'Shared flip',fontsize=7,color=sea)
    b.text(4.05,2.22,'Separate flips',fontsize=7,color=warm)
    grid(b)
    xall=np.linspace(0,1.84,120)
    lo=proof['lo'];slope=2/lo;delta=(lo-2)/(lo+2)
    c.fill_between(xall,0,slope*xall,color='#D8EEEB',zorder=0)
    c.plot(xall,slope*xall,lw=1.2,color=sea)
    c.add_patch(Rectangle((1-delta,1-delta),2*delta,2*delta,facecolor='none',edgecolor=warm,ls='--',lw=.95))
    c.plot(1.,1.,marker='*',ms=8.5,c=warm,zorder=3)
    c.plot(1+delta,1-delta,marker='o',ms=4,mew=.35,mec=white,c=ink,zorder=3)
    c.text(.18,1.43,'Error ≥ 30.4%',color=warm,fontsize=7.2,fontweight='bold')
    c.text(.58,.154,r'$a=2$ ceiling',fontsize=7,color=sea)
    c.set(xlim=(0,1.8),ylim=(0,1.7),xticks=[0,.5,1,1.5],yticks=[0,.5,1,1.5],xlabel=r'Order changes $j_Q/j_P$',ylabel=r'Regional variance $v_Q/v_P$')
    grid(c)
    save(fig,'rank_pairs')
def grids():
    f=R/'crosspairs'
    cross=pd.read_csv(f/'summary.csv')
    rank=pd.read_csv(R/'ranks/summary.csv')
    fig,aa=plt.subplots(1,3,figsize=(7.07,2.32))
    fig.subplots_adjust(wspace=.44,left=.064,bottom=.205,right=.98,top=.805)
    a,b,c=aa
    title(a,'a',r'Smooth ranks, $\Xi$',8);title(b,'b','Comparison energy',8);title(c,'c','Halving the step',8)
    xx=np.arange(3)
    for j,(t,col) in enumerate([(4685,sea),(56,warm)]):
        d=cross.query("T==@t").sort_values('d')
        assert d.d.tolist()==[2,4,8]
        lab=['Cold','Warm'][j]
        a.plot(xx,d.Xi,marker=['o','s'][j],ms=4,mew=.5,mec=white,color=col,label=lab)
        z=d[d.d==4].iloc[0]
        assert abs(z.energy-z.cell-z.within-z.cycle)<1e-8
        left=0
        for val,h in [(z.cell,sea),(z.within,'#56758C'),(z.cycle,'#D3DDE0')]:
            height=val/z.energy*100
            b.bar(j,height,width=.62,bottom=left,color=h,edgecolor=white,linewidth=.45)
            if left==0:b.text(j,left+height+4.3,('%0.2f'%height)+'%',color=white,ha='center',fontsize=6.4)
            left+=height
        arr=rank[(rank['T']==t)&(rank.d==4)].set_index('observable')
        shifts=[arr.loc[k,'shift'] for k in ('binary','smooth','relative')]+[z['shift']]
        c.bar(np.arange(4)+j*.34-.17,shifts,width=.32,color=col)
    a.legend(loc='upper right',fontsize=7,handlelength=1.)
    a.set(ylim=(0,9),yticks=[0,2,4,6,8],xticks=xx,xticklabels=['8','64','512'],ylabel=r'$\Xi$',xlabel='Cubes');grid(a)
    b.set(ylim=(0,100),yticks=[0,50,100],xticks=[0,1],xticklabels=['Cold','Warm'],ylabel='Share (%)')
    b.text(.5,84,'Cycles',color=ink,fontsize=7,ha='center',bbox=dict(color='#D3DDE0',pad=1.3))
    b.text(.5,38,'Within',color=white,fontsize=7,ha='center',bbox=dict(color='#56758C',pad=1.3))
    c.axhline(-.15,color=ink,ls='--',lw=.68)
    c.axhline(0,color=mute,lw=.45);c.set(ylim=(-.59,.075),yticks=np.arange(-.5,.01,.1),xticks=range(4),
            xticklabels=[r'$\Gamma_b$',r'$\Gamma_s$',r'$\Gamma_r$',r'$\Xi$'],ylabel='Fine minus coarse')
    grid(c)
    save(fig,'rank_grid')
if __name__=='__main__':
    example();grids()

