"""Plot frozen summaries. Presentation only, no model selection or endpoint fitting."""
from readout import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator,FormatStrFormatter
from matplotlib.patches import Rectangle
ink='#142e40';teal='#006e71';orange='#b34b22';blue='#425ba7';grey='#53697a';gold='#c78112'
fog='#e6edef';pale='#e4f3f1';rose='#faece5';ivory='#faf9f4'
out=Path('figures')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'axes.labelsize':8.6,'axes.labelcolor':ink,
    'text.color':ink,'axes.titleweight':'bold','axes.titlesize':9.4,'xtick.color':grey,'ytick.color':ink,
    'axes.spines.left':False,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#aec1c6',
    'xtick.labelsize':7.8,'ytick.labelsize':8.3,'xtick.major.size':2.4,'ytick.major.size':0,
    'figure.facecolor':'white','savefig.facecolor':'white','pdf.fonttype':42,'svg.fonttype':'none',
    'svg.hashsalt':'K3-frames','mathtext.default':'regular'})
def label(ax,s,l=0,y=1.07):
    ax.text(l,y,s,transform=ax.transAxes,color=ink,fontsize=9.5,weight='bold',ha='left',va='baseline')
def axis(ax,g='x'):
    ax.set_axisbelow(True);ax.grid(True,axis=g,color=fog,lw=.7)
def save(fig,name):
    out.mkdir(exist_ok=True)
    for suffix in ('png','svg','pdf'):
        fig.savefig(out/(name+'.'+suffix),dpi=310)
    plt.close(fig)
    print(name,flush=True)
def legend(fig,items,base=.02,n=None):
    marks=[Line2D([0],[0],color=c,lw=(1.4 if m=='-'else 0),marker=('None' if m=='-'else m),ms=5.7,markeredgewidth=1.35,
                   markerfacecolor=('white'if empty else c),label=lab) for m,c,lab,empty in items]
    fig.legend(handles=marks,loc='lower center',bbox_to_anchor=(.51,base),ncol=n or len(marks),
               frameon=False,borderaxespad=0,columnspacing=1.35,handletextpad=.45,handlelength=1.2,fontsize=7.9)
def exclusions():
    fig,ax=plt.subplots(1,2,figsize=(7.22,2.56))
    fig.subplots_adjust(top=.85,bottom=.31,left=.19,right=.978,wspace=.23)
    tags=['HS58','HS55','HS4700']
    for k,v in enumerate(['raw','group']):
        a=ax[k]
        label(a,('a   Raw ranks','b   Projected group ranks')[k])
        a.set_ylim(-.55,2.61)
        a.set_yticks([2,1,0],['0.58   /   2,000','0.55   /   2,000','0.58   /   4,700'] if k==0 else ['','',''])
        if k==0:
            a.text(-.45,1.075,'η   /   particles',fontsize=8.3,weight='bold',transform=a.transAxes,ha='left',color=grey)
        axis(a)
        a.axhline(.5,ls='--',color='#b2c3c9',lw=.75)
        for j,t in enumerate(tags):
            z=limit(t,v);y=2-j;mid=z['Xi'];low=z['lower'];bound=z['criterion']
            a.plot([0,6.5],[y,y],color=fog,lw=.6,zorder=0)
            a.plot([bound,bound],[y-.22,y+.22],color=orange,lw=1.6,zorder=1)
            a.plot([low,mid],[y,y],c=ink,lw=1.6)
            a.plot(low,y,marker='|',color=ink,ms=8,mew=1.3)
            a.plot(mid,y,'o',color=teal if mid>bound else grey,ms=5.5,zorder=4)
            a.plot(point(t,'private',v),y,'o',ms=4.6,mfc='white',mec=grey,mew=1.2,zorder=3)
            a.annotate(f'{mid:.2f}',(mid,y),xytext=(0,7),textcoords='offset points',ha='center',fontsize=8.1,weight='bold')
            a.annotate(f'{bound:.2f}',(bound,y),xytext=(0,-14),textcoords='offset points',ha='center',fontsize=7.6,color=orange)
        if k==0:
            a.set_xlim(0,max(5.25,max(limit(t,v)['Xi']for t in tags)+.46));a.xaxis.set_major_locator(MaxNLocator(integer=True,nbins=6))
        else:
            a.set_xlim(.49,max(1.36,max(limit(t,v)['Xi']for t in tags)+.105));a.xaxis.set_major_locator(MaxNLocator(nbins=6))
        a.set_xlabel('Aggregate W / D',labelpad=2)
    legend(fig,[('o',teal,'MD over threshold',False),('o',grey,'MD below',False),('o',grey,'Site shuffle',True),
                ('|',ink,'Lower limit',False),('|',orange,'Threshold',False)],base=.005)
    save(fig,'1-exclusions')
def totals():
    t='HS58'
    fig,(a,b)=plt.subplots(1,2,figsize=(7.22,3.09),gridspec_kw={'width_ratios':[1.03,1]})
    fig.subplots_adjust(left=.089,right=.981,top=.865,bottom=.19,wspace=.46)
    label(a,'a   Dense liquid, raw ranks')
    label(b,'b   L divided by MD')
    d0=point(t,'MD','raw','D');w0=point(t,'MD','raw','W')
    lim=limit(t,'raw')
    x=np.linspace(.86,1.185,320);y=lim['a1']*x*d0/w0
    a.fill_between(x,0,y,color='#e5edf3',zorder=-1)
    a.plot(x,y,color='#758b9f',lw=1.05)
    a.text(.869,.432,'Allowed by the\nraw bound',size=7.7,color='#35546e',va='center')
    a.add_patch(Rectangle((.9,.9),.20,.20,fc=pale,ec=teal,lw=.85,zorder=-1))
    a.text(.905,.915,'±10%',color=teal,fontsize=7.7)
    a.set_xlim(.86,1.18)
    axis(a,'both')
    a.set_xlabel('Order change  D / D(MD)')
    a.set_ylabel('Regional variance  W / W(MD)',labelpad=3)
    a.set_xticks([.9,1,1.1]);a.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
    for arm,color,m,offset in [('MD',ink,'o',(-23,6)),('P',grey,'s',(12,-9)),('S',blue,'D',(-26,-10)),
            ('E2',orange,'^',(-31,7)),('E4',gold,'v',(12,12)),('L',teal,'o',(8,7))]:
        x,y=point(t,arm,'raw','D')/d0,point(t,arm,'raw','W')/w0
        if arm!='MD':
            _,lo,hi=bounds(t,'raw','D',arm);_,bot,top=bounds(t,'raw','W',arm)
            a.errorbar(x,y,xerr=[[x-lo],[hi-x]],yerr=[[y-bot],[top-y]],c=color,capsize=1.8,lw=1.,zorder=2)
        a.plot(x,y,marker=m,mec='white',mew=.6,color=color,ms=6.3,zorder=3)
        a.annotate(arm,(x,y),xytext=offset,textcoords='offset points',ha='left',color=color,
            arrowprops=dict(arrowstyle='-',lw=.6,color=color,shrinkA=1,shrinkB=4),fontsize=8.2,weight='bold')
    a.set_ylim(0,max(1.33,bounds(t,'raw','W')[-1]+.17))
    a.set_yticks(np.arange(0,a.get_ylim()[1],.25))
    titles=[];extra=[]
    for j,v in enumerate(['raw','cage','transfer']):
        for k,stat in enumerate(['W','D']):
            m,l,h=bounds(t,v,stat)
            y=5-(j*2+k)
            eps=.15 if j==2 else .1
            color=teal if l>=1-eps and h<=1+eps else orange
            b.add_patch(Rectangle((1-eps,y-.47),2*eps,.94,fc=pale,ec='none',zorder=-1))
            b.plot([l,h],[y,y],color=color,lw=1.6,solid_capstyle='round')
            b.plot(m,y,'o',color=color,ms=4.7)
            b.annotate(f'{m:.3f}',(m,y),xytext=(0,6),textcoords='offset points',ha='center',size=7.5,color=color)
            titles.append(['Raw','Cage','4³ cells'][j]+'   '+stat)
            extra.extend([l,h])
    b.axvline(1,color='#688486',lw=.85,ls='--')
    b.set_yticks(range(5,-1,-1),titles)
    b.set_xlim(min(.79,min(extra)-.05),max(1.19,max(extra)+.055))
    b.set_ylim(-.59,5.74);b.set_xlabel('Ratio of aggregate means')
    axis(b)
    b.xaxis.set_major_locator(MaxNLocator(nbins=6))
    for y in [1.5,3.5]:b.axhline(y,color=fog,lw=.8)
    save(fig,'2-totals')
def controls():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.22,2.98),gridspec_kw={'width_ratios':[1.,1.]})
    fig.subplots_adjust(left=.173,right=.978,top=.86,bottom=.285,wspace=.29)
    label(a,'a   Cage-relative ranks, η = 0.58')
    label(b,'b   What projection removes')
    names=['Dynamics','Site shuffle','Fitted E2','Fitted E4','Local L','Assigned vectors']
    f=folder('HS58')
    vals=[point('HS58',k,'cage')for k in ('MD','private','E2','E4','L')]
    vals.append(float(pick(tab(f/'transport/summary.csv'),view='cage')['Xi']))
    a.set_yticks(range(5,-1,-1),names)
    for j,v in enumerate(vals):
        color=[ink,grey,orange,orange,teal,grey][j]
        a.barh(5-j,v,height=.47,color=color)
        a.text(v+.10,5-j,f'{v:.2f}',va='center',fontsize=7.8,color=color)
    a.set_xlim(0,max(vals)*1.20)
    a.set_xlabel('Aggregate W / D');axis(a)
    labels=['Private','First axial','Diagonal','2nd axial','2nd, 99%','Jumps']
    arms=['private','half_n2_1','half_n2_2','half_n2_4','strong_n2_4','jump_4.0']
    b.set_yticks(range(5,-1,-1),labels)
    for k,v in enumerate(['raw','cage','group']):
        numbers=np.array([float(summary('HS58',name,v,'injected/summary.csv')['Xi'])for name in arms])
        y=np.arange(5,-1,-1)+(1-k)*.18
        b.plot(numbers,y,marker=['s','^','o'][k],ms=4.3,lw=0,mec='white',mew=.3,color=[ink,orange,teal][k])
    b.axvline(1,color='#617980',ls='--',lw=.8)
    b.set_xscale('log');axis(b)
    b.set_xlabel('Synthetic W / D, log scale')
    b.set_xticks([.5,1,2,5,10,20],['0.5','1','2','5','10','20'])
    b.minorticks_off()
    legend(fig,[('s',ink,'Raw',False),('^',orange,'Cage',False),('o',teal,'Projected groups',False)],base=.005)
    save(fig,'3-controls')

def scales():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.22,2.86))
    fig.subplots_adjust(left=.198,right=.981,top=.85,bottom=.29,wspace=.42)
    label(a,'a   Raw W / D and spatial scale')
    label(b,'b   Turnover and residual score')
    titles=['0.58  ·  3³  ·  2,000','0.58  ·  4³  ·  2,000','0.58  ·  4³  ·  4,700','0.55  ·  3³  ·  2,000','0.55  ·  4³  ·  2,000']
    for j,(t,v) in enumerate([('HS58','raw'),('HS58','transfer'),('HS4700','raw'),('HS55','raw'),('HS55','transfer')]):
        for k,arm in enumerate(['MD','L']):
            if arm=='L'and t=='HS4700':continue
            m=point(t,arm,v);y=4-j
            a.plot([0,m],[y,y],c=fog,lw=1.5,zorder=0)
            a.plot(m,y,marker='o' if arm=='MD'else 'D',mfc=ink if k==0 else 'white',mec=ink if k==0 else teal,ms=5.2,mew=1.15)
            a.annotate(f'{m:.2f}',(m,y),xytext=(0,5 if not k else -11),textcoords='offset points',ha='center',size=7.2,color=ink if not k else teal)
    a.set_yticks(range(4,-1,-1),titles)
    a.set_ylim(-.53,4.58);a.xaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
    a.axhline(1.5,color='#b7c8ce',lw=.75,ls='--')
    a.set_xlim(1.3,max(point(t,arm)for t in den for arm in ('L','MD'))+.62)
    a.set_xlabel('Aggregate W / D')
    axis(a)
    for j,arm in enumerate(['MD','L','P','E2','E4']):
        for ix,t in enumerate(den):
            y=4-j+.125-ix*.25
            r=turn(t,arm,'association')
            val,l,h=values(r,'mean','lo95','hi95')
            col=ink if ix==0 else grey
            b.plot([l,h],[y,y],color=col,lw=1.4)
            b.plot(val,y,marker='o'if ix==0 else 's',ms=4.8,mfc=col if ix==0 else 'white',mew=1.2,mec=col)
    b.set_yticks(range(4,-1,-1),['MD','L','P','E2','E4'])
    b.set_xlabel('Mean within-start correlation')
    b.set_ylim(-.53,4.58)
    b.set_xlim(.26,.9);b.xaxis.set_major_locator(MaxNLocator(nbins=5))
    axis(b)
    legend(fig,[('o',ink,'a   Molecular dynamics',False),('D',teal,'a   Local L',True),
                ('o',ink,'b   η = 0.58',False),('s',grey,'b   η = 0.55',True)],base=.005)
    save(fig,'4-scales')
def lagplot():
    fig,axes=plt.subplots(1,2,figsize=(7.22,2.68))
    fig.subplots_adjust(left=.093,right=.975,top=.855,bottom=.30,wspace=.20)
    for j,(a,t) in enumerate(zip(axes,den)):
        label(a,['a   Packing fraction 0.58','b   Packing fraction 0.55'][j])
        a.set_xscale('log')
        a.set_xticks([.01,.1,1,3],['0.01','0.1','1','3']);a.set_xlim(.0072,4.5);a.minorticks_off()
        a.axvline(1,ls='--',color=grey,lw=.8)
        for v,c,m in zip(views,[ink,orange,teal],['s','^','o']):
            d=[float(summary(t,'MD',v,'stages/summary.csv',stage=k)['Xi'])for k in range(4)]
            a.plot([.01,.1,1.,3.],d,color=c,lw=1.25,marker=m,mew=.45,mec='white',ms=4.9)
        if not j:a.set_ylabel('Aggregate W / D')
        a.set_xlabel('Elapsed time / fixed lag')
        axis(a,'y')
    top=max(a.get_ylim()[-1]for a in axes)
    for a in axes:a.set_ylim(0,top)
    legend(fig,[('s',ink,'Raw',False),('^',orange,'Cage',False),('o',teal,'Projected groups',False)],base=.005)
    save(fig,'5-lags')
def glass():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.22,2.91))
    fig.subplots_adjust(left=.204,right=.973,top=.85,bottom=.27,wspace=.15)
    a.set_yticks(range(5,-1,-1),['New HS    0.58','New HS    0.55','G8    0.44','Public HS    0.58','KA2D    0.23','KA2D    0.30'])
    cohorts=[('G8','044'),('HSpub','10000'),('GB','23-40-test'),('GB','30-05-test')]
    for j,(ax,v) in enumerate(zip([a,b],['raw','cage'])):
        vals=[[point(t,k,v)for k in ('MD','private')]for t in den]+[values(getarchive(t,h,v),'Xi','private')for t,h in cohorts]
        label(ax,['a   Original displacements','b   Initial-neighbor subtraction'][j])
        for y,(m,p)in zip(range(5,-1,-1),vals):
            ax.plot([p,m],[y,y],color='#bbccd1',lw=1.4)
            ax.plot(p,y,'o',ms=4.2,mfc='white',mec=grey,mew=1.1)
            ax.plot(m,y,'o',ms=5,c=teal if y>=4 else ink)
            ax.annotate(f'{m:.2f}',(m,y),xytext=(5,0),textcoords='offset points',va='center',size=7.7)
        ax.axhline(3.5,color='#a5b8c0',ls='--',lw=.8)
        ax.set_ylim(-.59,5.54);ax.set_xlim(0,16.4)
        ax.set_xticks([0,4,8,12,16]);ax.set_xlabel('Aggregate W / D')
        if j:ax.set_yticks([])
        axis(ax)
    legend(fig,[('o',teal,'New MD',False),('o',ink,'Earlier or public MD',False),('o',grey,'Within-site shuffle',True)],base=.001)
    save(fig,'6-liquids')
def assignment():
    fig,ax=plt.subplots(1,2,figsize=(7.22,2.96))
    fig.subplots_adjust(left=.213,right=.976,top=.85,bottom=.28,wspace=.20)
    labels=['Length, 24','Length, 240','Vector, raw','Vector, cage','Vector, group']
    keys=[('rank24','raw'),('rank240','raw'),('vector24','raw'),('vector24','cage'),('vector24','group')]
    for i,(a,t) in enumerate(zip(ax,den)):
        label(a,['a   Packing fraction 0.58','b   Packing fraction 0.55'][i])
        a.set_yticks(range(4,-1,-1),labels if not i else ['']*5)
        a.set_xlim(.40,1.06)
        a.set_ylim(-.55,4.58)
        a.axvline(1,color=ink,ls='--',lw=.85)
        a.axhline(2.50,color= '#b2c3c9',ls='--',lw=.7)
        for j,(key,v) in enumerate(keys):
            for k,(a0,clr,m) in enumerate([('L',teal,'o'),('P',grey,'s'),('MD',orange,'^')]):
                if key=='rank240' and a0=='MD':continue
                q=pick(tab(R/'assignment'/t/'summary.csv'),library=a0,method=key,view=v)
                y=4-j+.22-k*.22
                value,l,h=values(q,'Xi_ratio','Xi_low','Xi_high')
                a.plot([l,h],[y,y],color=clr,lw=1.3)
                a.plot(value,y,marker=m,mfc=clr if k!=1 else 'white',mec=clr,ms=4.0,mew=.85)
        a.set_xticks([.4,.6,.8,1]);a.xaxis.set_major_formatter(FormatStrFormatter('%.1f'))
        a.set_xlabel('Assigned ratio / original L ratio')
        axis(a)
    legend(fig,[('o',teal,'Independent L library',False),('s',grey,'Independent P library',True),
        ('^',orange,'MD library, validation',False)],base=.006)
    save(fig,'7-assignment')
if __name__=='__main__':
    work={'bounds':exclusions,'totals':totals,'controls':controls,'scales':scales,'lags':lagplot,'glass':glass}
    work['assignment']=assignment
    for key in sys.argv[1:]or work:work[key]()

