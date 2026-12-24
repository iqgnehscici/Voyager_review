"""Screen implementation variants with unchanged comparisons, arithmetic and ordering."""
from release import *
from pilot import csvout
import shutil,os

def build():
    source=Path('src/hs.cpp').read_text()
    assert 'a3=ids[min(m-1,k+3)]' in source
    same=source.replace('struct Neigh { int ids[cap];};','struct alignas(64) Neigh { int ids[cap];};')
    same=same.replace('const int *ids=nn[i].ids;','''int *ids=nn[i].ids;
    if(m&3)for(int h=m;h<((m+3)&~3);h++)ids[h]=ids[m-1];''')
    same=same.replace('int a0=ids[k],a1=ids[min(m-1,k+1)],a2=ids[min(m-1,k+2)],a3=ids[min(m-1,k+3)];',
                      'int a0=ids[k],a1=ids[k+1],a2=ids[k+2],a3=ids[k+3];')
    same=same.replace('_mm256_set_pd(a3,a2,a1,a0)','_mm256_cvtepi32_pd(_mm_load_si128((const __m128i*)(ids+k)))')
    skip=same.replace('A denom=q+', 'if(!_mm256_movemask_pd(valid)) continue;\n      A denom=q+')
    mask=same.replace('A denom=q+', '''if(!_mm256_movemask_pd(_mm256_and_pd(valid,_mm256_cmp_pd(g,(q+q)*best,_CMP_LT_OQ)))) continue;
      A denom=q+''')
    # In the extra early-out g/(q+sqrt(disc)) cannot beat best if g>=2q*best for positive gaps.
    # Use a strict widened interval if within a few rounding units of the threshold.
    mask=mask.replace('g,(q+q)*best','g,spl(2.0000000001)*q*best')
    for name,s in [('pt-index',same),('pt-skip',skip),('pt-mask',mask)]:
        p=Path('src')/(name+'.cpp')
        p.write_text(s)
        subprocess.run([sys.executable,'src/build.py',name],check=True)
def test(names,duration,passes,token):
    scores=[];rows=[]
    cases=[0,1,2,4]
    for j in range(passes):
        i=cases[j%4];d,x,z,L=setup(.58,'dev',i)
        v=velocities(len(x),'exact-speed',token,i,j)
        t=np.array([.03,1.,duration*.5,duration])
        order=names[j%len(names):]+names[:j%len(names)]
        if j>=4:order=order[::-1]
        out={};elapsed={}
        for name in order:
            start=time.perf_counter()
            a=simulate(x,z,L,v,t,skin=.36,mode=1,factor=56.,lib=name)
            elapsed[name]=time.perf_counter()-start
            out[name]=a
        for name in names:
            same=all(np.array_equal(a,b)for a,b in zip(out['hs'],out[name]))
            rows.append(dict(name=name,id=i,trial=j,token=token,duration=duration,seconds=elapsed[name],
                         relative=elapsed[name]/elapsed['hs'],exact=bool(same),
                         hash=hashlib.sha256(b''.join(x.tobytes() for x in out[name])).hexdigest()))
        print(now(),token,j,'ref',round(elapsed['hs'],2),'ratio,exact',[(v['name'],round(v['relative'],4),v['exact'])for v in rows[-len(names):]],flush=True)
        csvout(f'results/screen-{token}.csv',rows)
    for name in names:
        r=[s for s in rows if s['name']==name]
        med=float(np.median([v['relative']for v in r]))
        scores.append(dict(kernel=name,median=med,all_exact=all(v['exact']for v in r)))
    print(token,scores,flush=True)
    return sorted(scores,key=lambda v:v['median'])
def main():
    if sys.platform=='win32':
        import psutil
        psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    build()
    names=['hs','pt-index','pt-skip','pt-mask']
    short=test(names,30.,8,'short')
    res=dict(screen=short,production='hs')
    cand=next((v['kernel'] for v in short if v['all_exact'] and v['median']<.95 and v['kernel']!='pt-mask'),None)
    # No change to valid-candidate arithmetic is eligible. pt-mask is benchmark-only.
    if cand:
        check=test(['hs',cand],500.,4,'long')
        res['long']=check
        if check[0]['kernel']==cand and check[0]['median']<.95 and check[0]['all_exact']:
            res['eligible']=cand
    res.update(utc=now(),digests={q:digest('env/'+q+'.dll')for q in names})
    asjson(Path('results/kernel-timing.json'),res)
if __name__=='__main__':main()
