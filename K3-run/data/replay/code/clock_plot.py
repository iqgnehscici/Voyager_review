"""D15-D16. Distances and finite decision costs in different settings."""
from mixing_figures import plt,grid,save,pd,np,ink,sea,warm,mute,white,purple,title,R
O=R/'tuned'
def picture():
    fig=plt.figure(figsize=(7,2.34))
    a=fig.add_axes([.068,.185,.377,.672]);b=fig.add_axes([.582,.185,.394,.672])
    d=pd.read_csv(O/'split_cross.csv')
    grid(a);grid(b)
    title(a,'a','Half split at contrast 1/n')
    a.plot(d.n,d.k,'o-',color=sea,ms=5.5,mec=white,mew=.4,label='Integer comparison')
    a.plot(d.n,d.smallest_predicted,'s--',color=warm,ms=3.2,mec=white,mew=.3,label='Leading distances')
    a.set(xticks=[6,24,48,72,96,120],xlabel='Sites per cell, n',ylabel='First k beating A',ylim=(2.75,8.35))
    a.legend(loc='lower right',fontsize=7.2)
    title(b,'b','Clock changes at each launch')
    d=pd.read_csv(O/'clock_cost.csv').groupby('L').first().reset_index()
    x=np.arange(5)
    for v,lab,sty,col in [(d.upper,'9, changing clock','o-',sea),(d.A_high,'18, calibrated','s--',ink),
                          (d.B_oracle,'9, calibrated','^:',warm)]:
        b.plot(x,v,sty,ms=4.5,color=col,label=lab,mec=white,mew=.5,lw=1.3)
    b.set(ylabel='Mean error, upper end',xticks=x,xticklabels=['1','16','64','256','1,024'],
          xlabel='Launches with 18 sites',ylim=(.02,.54))
    b.legend(loc='lower left',fontsize=7)
    save(fig,'splitclock')
if __name__=='__main__':picture()
