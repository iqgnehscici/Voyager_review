"""Collect completed pilots with no pooling across sources or observation protocols."""
import csv,json,sys
from pathlib import Path
from pilot import csvout
import matplotlib
matplotlib.use('agg')
import matplotlib.pyplot as plt
import numpy as np
cases=[
 ('G6','04685','G6   0.4685',24),('G6','056','G6   0.56',24),
 ('G8','044','G8   0.44',30),('G8','056','G8   0.56',30),
 ('G10','044','G10   0.44',30),('G10','056','G10   0.56',30),
 ('GB','23-40-test','2D   0.23   late',20),('GB','23-05-test','2D   0.23   early',20),
 ('GB','30-05-test','2D   0.30   late',20),('GB','30-01-test','2D   0.30   early',20),
 ('HSpub','1','HS   1',50),('HSpub','10000','HS   10,000',50),('HSpub','100000','HS   100,000',50)]
def rows(path):
    with Path(path).open(encoding='utf8')as f:return list(csv.DictReader(f))
def lookup(records,**sel):
    t=[r for r in records if all(r[k]==v for k,v in sel.items())]
    assert len(t)==1,sel
    return t[0]
def info():
    out=[]
    for group,sub,label,ell in cases:
        folder=Path('results')/group/sub
        if not (folder/'contrast.csv').exists():continue
        d=rows(folder/'summary.csv');est=rows(folder/'contrast.csv')
        for view in ('raw','cage','group'):
            main=lookup(d,view=view)
            rec=dict(source=group,cohort=sub,label=label,ell=ell,starts=int(main['starts']),view=view)
            for key in ('W','D','Xi','Q','F','frac','retrieval','loss','a1'):
                if main.get(key):rec[key]=float(main[key])
            rec['private']=float(lookup(d,view='private_'+view)['Xi'])
            if view=='cage':
                rec['unpaired']=float(lookup(d,view='unpaired_cage')['Xi'])
                rec['unpaired_hit']=float(lookup(d,view='unpaired_cage')['retrieval'])
                rec['private_hit']=float(lookup(d,view='private_cage')['retrieval'])
            r=lookup(est,view=view)
            for col in ('ratio','lower','upper','loo_min','loo_max'):
                if r.get(col):rec[col]=float(r[col])
            for kind in ('elastic','phases','transport'):
                f=folder/kind/'summary.csv'
                if not f.exists():continue
                for row in rows(f):
                    if row['view']==view:
                        arm=row.get('arm',kind)
                        rec[arm]=float(row['Xi'])
                        if row.get('power_ratio'):rec[arm+'_power']=float(row['power_ratio'])
                        if row.get('retrieval'):rec[arm+'_hit']=float(row['retrieval'])
            out.append(rec)
    return out
def style():
    ink='#183b50';muted='#465e6c'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':muted,
     'xtick.color':muted,'ytick.color':ink,'mathtext.fontset':'dejavusans','axes.spines.top':False,'axes.spines.right':False,
     'axes.spines.left':False,'axes.spines.bottom':False,'svg.fonttype':'none','pdf.fonttype':42})
    return ink,muted
def save(fig,out):
    for e in ('svg','png','pdf'):fig.savefig(out.with_suffix('.'+e),dpi=190,facecolor='white')
    plt.close(fig)
def overview(data,out):
    r=[v for v in data if v['view']=='cage']
    n=len(r);ink,muted=style()
    h=2.4+.405*n
    fig,ax=plt.subplots(figsize=(11.0,h))
    fig.subplots_adjust(top=1-1.5/h,bottom=.95/h,left=.224,right=.788)
    xlim=max(3.3,np.ceil(max(max(t['Xi'],t.get('E4',0),t['private'])for t in r)+.5))
    ax.set_xlim(0,xlim);ax.set_ylim(n-.48,-.58)
    ax.set_yticks(np.arange(n),[s['label']for s in r])
    ax.tick_params(axis='both',length=0,pad=7)
    ax.set_axisbelow(True);ax.grid(axis='x',color='#dde7ea',lw=.7)
    for j,t in enumerate(r):
        if j>0 and (r[j-1]['source']!=t['source'] or (t['source']=='GB' and t['cohort'][:2]!=r[j-1]['cohort'][:2])):
            ax.axhline(j-.50,clip_on=False,xmin=-.31,xmax=1.32,color='#cad6dd',lw=.85)
        ax.hlines(j,t['private'],t['Xi'],lw=1,color='#bbd3da')
        ax.text(1.046,j,str(t['starts']),ha='right',va='center',fontsize=9.8,transform=ax.get_yaxis_transform())
        ax.text(1.182,j,'%.2f'%t['ratio'],ha='right',va='center',fontsize=9.8,transform=ax.get_yaxis_transform())
        ax.text(1.313,j,'%.2f'%t['lower'] if 'lower'in t else '—',ha='right',va='center',fontsize=9.8,transform=ax.get_yaxis_transform())
    for col,mark,color,label,offset in [('Xi','o','#00587a','Recorded dynamics',-.02),('private','s','#b96023','Private reshuffle',.16),('E4','D','#007b66','Fitted waves, cutoff 4',-.19)]:
        ix=[j for j,t in enumerate(r)if col in t]
        ax.scatter([r[j][col] for j in ix],np.array(ix)+offset,color=color,marker=mark,s=36,edgecolor='white',linewidth=.6,label=label,zorder=4)
    for x,label in [(1.046,'Starts'),(1.182,'Ratio'),(1.313,'Lower')]:
        ax.text(x,1+.13/(h-2.45),label,ha='right',va='baseline',weight='bold',fontsize=9.6,transform=ax.transAxes)
    fig.text(.042,1-.28/h,'K3    /    ARCHIVE TESTS',fontsize=10.5,color='#126766',weight='bold')
    fig.text(.042,1-.65/h,'How much variability survives neighbor subtraction?',fontsize=17.6,weight='bold')
    fig.text(.044,1-.91/h,'Cage-relative Ξ at each recorded lag. Higher values indicate greater regional variance per unit of reordering.',fontsize=10.4,color=muted)
    fig.legend(*ax.get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.031,1-1.01/h),ncol=3,fontsize=9.75,frameon=False,handletextpad=.3,columnspacing=1.35)
    fig.text(.044,.39/h,'Ratios divide the observed Ξ by its private control. Lower limits use paired 95% one-sided resampling of whole structures.',fontsize=9.2,color=muted)
    fig.text(.044,.18/h,'Intervals are descriptive for archived preparations. HS labels give elapsed time. Each HS row uses the same single structure.',fontsize=9.2,color=muted)
    save(fig,out)
if __name__=='__main__':
    data=info();out=Path('results/archive')
    csvout(out/'pilots.csv',data)
    overview(data,out/'pilots')
    print('Panels',len(data)//3,'separate protocols')
