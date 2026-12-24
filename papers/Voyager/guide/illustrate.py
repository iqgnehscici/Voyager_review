"""Teaching example from fixed public rows, after the primary analysis.
Run from the release root. No scientific end point is selected by this script.
The three panels are derived from the data, not photographs of the apparatus.
"""
import csv, os, sys
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Circle
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'code'))
from slot_rank import ht,frames
mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.titleweight':600})
OUT=root/'guide'
ink='#123550';teal='#086b68';red='#b24525';gray='#738596';pale='#c6d2d7'
key,raw=next(iter(ht()))
assert key=='A'
v,outer,inner,mu,axes,theta,_=frames(raw)
psi=axes['dimer'][0]
ids=outer[0];m=len(ids);assert m==7
order=np.argsort((theta-psi[:,None])%(2*np.pi),axis=1)
conform=v*np.exp(-1j*psi[:,None])
fig,aa=plt.subplots(1,3,figsize=(9.1,2.87),gridspec_kw={'width_ratios':[1,1,1.27]})
values=[]
for ax,t in zip(aa[:2],[0,120]):
    ax.set_aspect('equal')
    ax.set(xlim=(-.665,.665),ylim=(-.665,.665))
    ax.axis('off')
    ax.add_patch(Circle((0,0),.505,facecolor='#f4f8f8',edgecolor=pale,lw=1,ls=(0,(4,2))))
    for k in inner[0]:
        z=conform[t,k]
        ax.plot([z.real,-z.real],[z.imag,-z.imag],alpha=.34,color=red,lw=.8)
        ax.scatter(z.real,z.imag,s=43,fc=red,ec='white',zorder=3)
    ax.annotate('',xy=(.64,0),xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color=ink,linewidth=1.2))
    for offset,k in enumerate(ids[order[t]]):
        z=conform[t,k]
        ax.scatter(z.real,z.imag,s=224,fc=teal if k else red,ec='white',lw=.95,zorder=3)
        ax.text(z.real,z.imag,str(k),color='white',weight='bold',size=8.3,va='center',ha='center',zorder=4)
        values.append([key,t,int(k),offset,raw[t,k].real,raw[t,k].imag,z.real,z.imag,psi[t]])
    ax.set_title('Frame '+str(t),color=ink,fontsize=10,pad=2)
    ax.text(.5,-.055,'   '.join(map(str,ids[order[t]])),ha='center',va='top',transform=ax.transAxes,color=ink,fontsize=9)
ax=aa[2]
ang=(theta-psi[:,None])%(2*np.pi)
for u,k in enumerate(ids):
    hue=red if k==0 else teal
    y=np.rad2deg(np.unwrap(ang[:121,u]))
    ax.plot(np.arange(121),y,color=hue,lw=1.85 if k==0 else 1.1)
    ax.text(126,y[-1],str(k),ha='left',va='center',fontsize=7.5,color=hue)
ax.set(xlim=(0,139),ylim=(-5,462),xticks=[0,30,60,90,120],yticks=[0,90,180,270,360,450],xlabel='Frame')
ax.spines[['bottom','left']].set_color(gray)
ax.tick_params(colors=ink,labelsize=8,length=2.4)
ax.set_title('Relative angle (degrees)',color=ink,fontsize=10,pad=9)
ax.axhline(360,color=ink,lw=.85,ls=(0,(3,2)),zorder=0)
ax.grid(axis='x',color=pale,ls=':',lw=.65)
fig.subplots_adjust(left=.012,right=.99,top=.84,bottom=.17,wspace=.24)
fig.savefig(OUT/'cluster.pdf',metadata={'CreationDate':None,'ModDate':None})
with (OUT/'cluster_rows.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['series','frame','local_column_0based','rank_0based','raw_x','raw_y','centered_rotating_x','centered_rotating_y','axis_advance_rad']);w.writerows(values)
print([list(map(int,ids[order[t]])) for t in (0,120)])
print('unwrapped maximum',np.rad2deg(np.unwrap(ang[:121],axis=0)).max())
