"""Plot a coupling diagnostic and a constructed example on separate axes."""
from overview import *
from pathlib import Path
def figure():
    ink,muted=style()
    fig=plt.figure(figsize=(10.9,5.6),facecolor='white')
    fig.text(.046,.938,'K3    /    MEASUREMENT CHECK',fontsize=10.3,color='#126766',weight='bold')
    fig.text(.046,.853,'Neighbor subtraction can make independent inputs look paired',fontsize=16.4,weight='bold')
    fig.text(.046,.796,'After shuffling each particle’s launch labels, the only shared information comes from the filter.',fontsize=10.5,color=muted)
    ax=fig.add_axes([.154,.245,.373,.432])
    ax2=fig.add_axes([.647,.245,.294,.432])
    entries=[]
    for p,label in [('G8/044','Cold G8'),('HSpub/10000','HS archive'),('HS55/test','HS  0.55'),('HS58/test','HS  0.58')]:
        file=Path('results',p,'pairing-filter/summary.csv')
        if file.exists():entries.append((label,rows(file)))
    n=len(entries)
    ax.set_xlim(-2,102);ax.set_ylim(-.51,n-.49);ax.invert_yaxis()
    ax.set_yticks(range(n),[a for a,b in entries])
    ax.set_xticks([0,25,50,75,100],['0','25','50','75','100%'])
    ax.set_axisbelow(True);ax.grid(axis='x',color='#dce6ec')
    ax.tick_params(axis='both',length=0,pad=6)
    ax.set_title('A    Species partner retrieval',loc='left',fontsize=11.5,weight='bold',pad=13,x=-.29)
    for j,(label,b) in enumerate(entries):
        ax.axhline(j+.5,color='#dae4e8',lw=.7)
        xp=100*float(b[0]['chance'])
        ax.vlines(xp,j-.36,j+.36,color='#637682',ls='--',lw=.8)
        for offset,t,color,marker,name in [(-.22,'raw','#245e81','o','Raw'),(0,'cage','#b85516','D','Mixed neighbors'),(.22,'copy','#13786d','s','Independent copies')]:
            row=lookup(b,view=t)
            x,lo,hi=(100*float(row[k]) for k in ['retrieval','retrieval_min','retrieval_max'])
            ax.hlines(j+offset,lo,hi,color=color,linewidth=1.4,zorder=4)
            ax.scatter([x],[j+offset],s=33,color=color,marker=marker,zorder=5,label=name if j==0 else None)
            ax.text(lo-3 if x>80 else hi+3,j+offset,f'{x:.1f}%',va='center',ha='right' if x>80 else 'left',color=color,fontsize=9.)
    ax.legend(frameon=False,ncol=3,loc='upper left',bbox_to_anchor=(-.32,-.147),handlelength=1.0,handletextpad=.35,columnspacing=1.,fontsize=8.9)
    ax2.set_title('B    Private Gaussian example',loc='left',fontsize=11.5,weight='bold',pad=13,x=-.10)
    results=rows('results/measurement/synthetic-means.csv')
    x=[int(r['cells']) for r in results]
    ax2.set_xscale('log');ax2.set_xlim(18,40000)
    ax2.set_xticks(x,[f'{a:,}' for a in x]);ax2.set_ylim(-3,103)
    ax2.set_yticks([0,25,50,75,100],['0','25','50','75','100%'])
    ax2.tick_params(which='both',length=0,pad=6,labelsize=8.8);ax2.grid(axis='y',color='#dce6ec')
    for k,col,lab,mark in [('retrieval','#b85516','Retrieval','D'),('fraction','#245e81','Loss / W','o')]:
        y=np.array([float(r[k]) for r in results])*100
        ax2.plot(x,y,color=col,lw=1.55,marker=mark,ms=5.7,mec='white',mew=.5)
        ax2.text(25000 if k=='fraction'else 5000,12 if k=='fraction'else 77,lab,ha='right',color=col,fontsize=9.2,weight='bold')
    ax2.set_xlabel('Number of cells, 13 sites per cell',fontsize=9.5,labelpad=8)
    fig.text(.046,.067,'A  Dashes show chance. Lines span repeat shuffles of the same records. Independent copies preserve each species’ map law.',fontsize=8.7,color=muted)
    fig.text(.046,.029,'B  Each launch contains independent Gaussian vectors. Subtracting the other 12 vectors in each cluster creates the pairing.',fontsize=8.7,color=muted)
    save(fig,Path('results/measurement/mixing'))
if __name__=='__main__':figure()
