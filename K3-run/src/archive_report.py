"""Recreate the retrospective original-glass figure and audit table."""
import csv,sys,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pilot import csvout
def readcsv(p):return list(csv.DictReader(open(p,encoding='utf8')))
def rows(groups):
    data=[]
    for g in groups:
        for t in (['04685','056'] if g=='G6' else ['044','056']):
            d=Path('results')/g/t
            emp=readcsv(d/'summary.csv');wave=readcsv(d/'elastic/summary.csv');perm=readcsv(d/'transport/summary.csv')
            for m in ['MD','private','E2','E4','transport','half']:
                r=dict(cohort=g,state=t,model=m,structures=int(emp[0]['starts']))
                for view in ('raw','cage','group'):
                    row=next(q for q in (wave if m in ['E2','E4','half'] else perm if m=='transport' else emp)
                        if q['view']==('private_'if m=='private'else '')+view and q.get('arm',m)==m)
                    for key in ('W','D','Xi','F','retrieval','frac'):
                        if row.get(key,''):r[view+'_'+key]=float(row[key])
                    for key in ('power_ratio','spectral_err','wave_fraction','oversupply'):
                        if row.get(key,''):r[key]=float(row[key])
                data.append(r)
    return data
def main(groups):
    data=rows(groups)
    out=Path('results/archive');out.mkdir(exist_ok=True)
    csvout(out/'archive.csv',data)
    dark='#132e45';muted='#50667a'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':dark,'axes.labelcolor':muted,'xtick.color':muted,
        'ytick.color':dark,'mathtext.fontset':'dejavusans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
        'axes.spines.bottom':False,'svg.fonttype':'none','pdf.fonttype':42})
    fig=plt.figure(figsize=(12.,5.9))
    fig.subplots_adjust(top=.71,bottom=.21,left=.195,right=.977,wspace=.20)
    axes=fig.subplots(1,3)
    order=['MD','private','E2','E4','transport','half']
    names=['Molecular dynamics','Independent reshuffle','Fitted waves, cutoff 2','Fitted waves, cutoff 4','Exact vector marginals','Half-variance waves']
    colors=['#005879','#c15815','#108574']
    for h,(axis,key,title) in enumerate(zip(axes,['raw_Xi','cage_Xi','cage_retrieval'],[r'Raw $\Xi$',r'Cage-relative $\Xi$','Filtered partner retrieval'])):
        axis.set_yticks(np.arange(6),names if h==0 else [])
        axis.set_ylim(5.53,-.53)
        axis.tick_params(axis='both',length=0,pad=8)
        axis.set_axisbelow(True);axis.grid(axis='x',color='#e1e7eb',lw=.8)
        axis.set_title(title,loc='left',fontweight='bold',fontsize=11,pad=11,color=dark)
        for row in range(6):
            axis.axhline(row,color='#eff2f5',lw=1,zorder=0)
        if h==2:
            axis.set_xlim(-.03,1.04);axis.set_xticks([0,.25,.50,.75,1],['0','25','50','75','100%'])
            if len(groups)==2:axis.axvline(1/30,ls='--',lw=.9,color='#a5b4bf')
        else:
            xmax=max(q[key] for q in data if q['state']!='056')
            top=np.ceil(xmax/2)*2+.4
            axis.set_xlim(0,top);axis.set_xticks(np.arange(0,top,2))
        for j,g in enumerate(groups):
            v=[next(q for q in data if q['state']!='056' and q['cohort']==g and q['model']==m)[key] for m in order]
            axis.scatter(v,np.arange(6)+(j-(len(groups)-1)/2)*.23,marker=['o','D','s'][j],s=40,color=colors[j],edgecolors='white',lw=.7,label=g,zorder=3)
    fig.text(.03,.925,'Cold liquid    /    Repeated launches from the same structure',color='#126766',size=11,weight='bold')
    fig.text(.03,.845,'Regional fluctuations survive neighbor subtraction',size=20,weight='bold',color=dark)
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,[g+'   '+str(next(q['structures'] for q in data if q['cohort']==g))+' starts'for g in groups],ncol=len(groups),loc='upper right',bbox_to_anchor=(.984,.974),frameon=False,handletextpad=.3,columnspacing=1.)
    fig.text(.03,.095,'Each marker summarizes a separate cohort. The exact-marginal control reassigns vectors by fitting the wave spectrum.',color=muted,size=9.7)
    fig.text(.03,.050,'Half-variance waves are a stress test. Overlapping neighborhoods can produce above-chance retrieval even after independent reshuffling.',color=muted,size=9.7)
    for ext in ['png','svg']:fig.savefig(out/('cold-comparison.'+ext),dpi=165,facecolor='white')
    plt.close(fig)
if __name__=='__main__':main(sys.argv[1:] or ['G8','G10'])
