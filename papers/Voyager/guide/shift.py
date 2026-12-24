"""Teaching graphic. First prespecified gate-0 held window and every pure negative shift.
No fits, hypothesis tests or selection by effect size. Source: Cereceda-Lopez et al.
Figure 1d second array. Re-run with python guide/shift.py after code/soliton.py.
"""
from pathlib import Path
import sys,csv
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/"code"))
import soliton as src
x,valid,_=src.read("second")
ranks,_=src.rank(x)
h=148
starts=src.events(valid,h,"hold")
assert len(starts)==352
a=starts[0]
assert a==300
assert np.all((ranks[a+h]-ranks[a])%28==27)
def times(xx):
    v=-(xx[a:a+h+1]-xx[a])>=np.pi/27
    j=v.any(0)
    return np.sort(v[:,j].argmax(axis=0))
true=times(x)
ctrl=times(x[:1]+(x.mean(1)-x[0].mean())[:,None])
assert len(set(ctrl))==1 and len(true)==28
with open(out.parent/'results/soliton_cross.csv') as f:
    rows=[d for d in csv.DictReader(f) if d['key']=='second' and d['part']=='hold']
obs=np.array([float(v['spread']) for v in rows if v['tag']=='gate0'])
rigid=np.array([float(v['spread']) for v in rows if v['tag']=='rigid'])
assert (len(obs),len(rigid))==(164,161)
assert abs(np.diff(np.percentile(true,[10,90]))[0]/h-obs[0])<1e-10
assert (rigid==0).all()
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':8.6,
'axes.spines.right':False,'axes.spines.top':False})
ink,red,teal,pale='#10324C','#AE4A31','#066D6A','#C9DADC'
fig,(left,right)=plt.subplots(1,2,figsize=(7.2,2.86),gridspec_kw={'width_ratios':[1.08,1]})
def col(frame,levels,x,y):
    colr=np.where((levels>=x)&(levels<=y),teal,ink)
    left.scatter(frame/h,levels,color=colr,s=14,edgecolor='none',zorder=3)
qs=np.percentile(true,[10,90])/h
left.axvspan(*qs,color=pale,alpha=.56)
left.axvline(ctrl[0]/h,color=red,lw=1.5,ls='--')
left.text(ctrl[0]/h+.018,25,"Rigid",color=red,va='center')
col(true,np.arange(1,29),4,25)
left.set(xlim=(0,1),ylim=(0,29),yticks=[1,7,14,21,28],xlabel='Fraction of interval',ylabel='Arrival order')
left.set_title('Frames 300 to 448',loc='left',fontsize=10.4,weight='bold',color=ink,pad=10)
right.step(np.sort(obs),np.arange(1,165)/164,where='post',lw=1.75,color=teal)
right.plot([0,0,1],[0,1,1],ls='--',lw=1.2,color=red)
right.text(.05,.91,"Rigid control (161)",color=red,va='center')
right.text(.05,.77,"Recorded (164)",color=teal,va='center')
right.plot([0,np.median(obs),np.median(obs)],[.5,.5,0],color=ink,lw=.9,ls=(0,(2,3)))
right.text(.067,.44,"Median 0.728",color=ink)
right.set(xlim=(-.025,1),ylim=(-.03,1.055),yticks=[0,.25,.5,.75,1],xlabel='Central spread / interval',ylabel='Fraction at or below')
right.set_title('All negative one-slot shifts',loc='left',fontsize=10.4,weight='bold',color=ink,pad=10)
for panel in (left,right):
    panel.spines[['bottom','left']].set_color('#69818B')
    panel.xaxis.label.set_color(ink);panel.yaxis.label.set_color(ink)
    panel.tick_params(labelsize=8,colors=ink,length=2.5)
    panel.set_xticks([0,.25,.5,.75,1],['0','.25','.50','.75','1'])
fig.subplots_adjust(left=.074,right=.98,bottom=.19,top=.835,wspace=.37)
fig.savefig(out/'shift.pdf',metadata={'CreationDate':None,'ModDate':None})
with open(out/'shift_rows.csv','w') as f:
    w=csv.writer(f);w.writerow(['start','end','arrival_rank','first_passage_frames','rigid_passage_frames'])
    w.writerows([a,a+h,i+1,int(t),int(ctrl[i])] for i,t in enumerate(true))
print("first sorted half-pitch passages",true,"rigid",ctrl[0],"percentiles",qs,"spread",obs[0],"median",np.median(obs))
