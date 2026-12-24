"""Return witness and losses. Direct plots of predeclared measurements (T38/T39)."""
from mixing_figures import R,plt,grid,save,title,np,pd,ink,sea,warm,mute,white,label
def draw():
    fig=plt.figure(figsize=(6.4,2.46))
    a=fig.add_axes([.082,.20,.36,.64]);b=fig.add_axes([.593,.20,.375,.64])
    grid(a);grid(b)
    title(a,'a','Return against replay')
    t=pd.read_csv(R/'echo'/'sweep.csv')
    y=t[(t.L==16)&(t.g==1)]
    for key,nm,f,c in [('F','Forward, F','o-',sea),('U','Returned, U','s--',warm),('gap','Difference','^:',ink)]:
        a.plot(np.arange(7),y[key],f,color=c,ms=4,mec=white,mew=.4,label=nm)
    a.set(xticks=np.arange(7),xticklabels=['.05','.15','.4','.8','1.6','3.2','6.4'],xlabel='Forward exposure',ylabel='Mean',ylim=(-.055,1.11),yticks=[0,.25,.5,.75,1])
    a.legend(fontsize=6.8,loc='upper right')
    title(b,'b','One exposure, lost labels')
    x=pd.read_csv(R/'photo'/'thin.csv')
    data=x[(x.l==768)&(x.theta==0)&(x['mode']=='reconstruct')].sort_values('EU')
    assert len(data)==6
    z=np.arange(6)
    b.bar(z,data.rate,width=.7,color=sea)
    b.errorbar(z,data.rate,yerr=[data.rate-data.lower,data.upper-data.rate],color=ink,fmt='none',lw=.8,capsize=2)
    for j,row in enumerate(data.itertuples()):label(b,j,row.rate+.065,str(row.hits),ink,'center',6.65)
    b.set(ylim=(-.01,1.02),xticks=z,xticklabels=['25','50','90','95.25','99','100'],yticks=[0,.25,.5,.75,1],xlabel='Pairs sampled (%)',ylabel='Detection fraction')
    save(fig,'return_compare')
if __name__=='__main__':draw()

