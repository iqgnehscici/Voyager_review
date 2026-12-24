"""Non-executing decoder for numeric protocol-3 data in the public DeepMind glass archive.
No general-purpose deserialization. The restricted stack machine treats names as symbols.
No dynamic imports, calls or object arrays. Run from R2.
"""
import pickletools
from pathlib import Path
from io import BytesIO
from functools import lru_cache
import json,base64,hashlib
import numpy as np
from scipy.spatial import cKDTree
TEMPS=['044','04685','050','056']
def check(condition):
    if not condition: raise ValueError("Unexpected schema in numeric input")
def decode(data):
    check(len(data)<40000000)
    stack=[]; memo={}; marker=object()
    stream=BytesIO(data)
    for inst,(op,arg,_) in enumerate(pickletools.genops(stream)):
        code=op.name
        check(len(stack)<5000 and inst<200000 and len(memo)<20000)
        if code=='PROTO':check(inst==0 and arg==3)
        elif code=='MARK':stack.append(marker)
        elif code=='EMPTY_DICT':stack.append({})
        elif code=='EMPTY_LIST':stack.append([])
        elif code in ('BINPUT','LONG_BINPUT'):memo[arg]=stack[-1]
        elif code in ('BINGET','LONG_BINGET'):stack.append(memo[arg])
        elif code=='GLOBAL':
            check(arg in ('numpy.core.multiarray _reconstruct','numpy ndarray','numpy dtype','numpy.core.multiarray scalar'))
            stack.append(('sym',arg))
        elif code in ('BINBYTES','SHORT_BINBYTES','BINUNICODE','BINFLOAT','BININT','BININT1','BININT2'):stack.append(arg)
        elif code=='NONE':stack.append(None)
        elif code in ('NEWFALSE','NEWTRUE'):stack.append(code=='NEWTRUE')
        elif code in ('TUPLE1','TUPLE2','TUPLE3'):
            n=int(code[-1]);a=tuple(stack[-n:]);del stack[-n:];stack.append(a)
        elif code in ('TUPLE','SETITEMS','APPENDS'):
            k=next(j for j in range(len(stack)-1,-1,-1) if stack[j] is marker)
            a=stack[k+1:];del stack[k:]
            if code=='TUPLE':stack.append(tuple(a))
            elif code=='APPENDS':check(type(stack[-1]) is list);stack[-1].extend(a)
            else:
                check(type(stack[-1]) is dict and len(a)%2==0 and all(type(x) is str for x in a[::2]))
                stack[-1].update(zip(a[::2],a[1::2]))
        elif code=='REDUCE':
            args=stack.pop();tag=stack.pop()
            check(type(tag) is tuple and tag[0]=='sym' and type(args) is tuple)
            if tag[1]=='numpy dtype':
                dt=args[0];check(dt in ('i8','i4','i2','i1','f4','f8','u1','u2','u4','b1'))
                stack.append(np.dtype(dt))
            elif tag[1]=='numpy.core.multiarray _reconstruct':
                check(args[0]==('sym','numpy ndarray'));stack.append(('pending',))
            elif tag[1]=='numpy.core.multiarray scalar':
                check(isinstance(args[0],np.dtype) and type(args[1]) is bytes and len(args[1])==args[0].itemsize)
                stack.append(np.frombuffer(args[1],dtype=args[0])[0].item())
            else:raise ValueError(tag[1])
        elif code=='BUILD':
            state=stack.pop();target=stack.pop()
            if isinstance(target,np.dtype):
                check(state[1] in ('<','|','=') and np.little_endian)
                stack.append(target)
            else:
                check(type(target) is tuple and target==('pending',))
                ver,shape,dt,fortran,raw=state
                check(ver==1 and type(shape) is tuple and len(shape)<=5 and all(type(x) is int and 0<=x<2000000 for x in shape))
                check(isinstance(dt,np.dtype) and not dt.hasobject and type(raw) is bytes)
                stack.append(np.frombuffer(raw,dtype=dt).reshape(shape,order='F' if fortran else 'C'))
        elif code=='STOP':
            check(stream.tell()==len(data) and len(stack)==1 and type(stack[0]) is dict)
            return stack[0]
        else: raise ValueError(code)
    raise ValueError('missing terminator')
@lru_cache(None)
def listing(T):
    r=json.loads(Path(f'literature/KA_{T}.json').read_text())
    return {x['name']:x for x in r['items']}
def entry(T,k):
    name=f'public_dataset/temperature_{T}/'+('train' if k<10000 else 'test')+f'/aggregated_data_{k}.pickle'
    return listing(T)[name]
def checked(data,e):
    check(len(data)==int(e['size']))
    check(base64.b64encode(hashlib.md5(data).digest()).decode()==e['md5Hash'])
    return decode(data)
def geom(a):
    X=np.asarray(a['positions']).reshape(-1,3)
    L=np.asarray(a['box'])
    if L.shape==(3,2):L=L[:,1]-L[:,0]
    if L.shape==(2,3):L=L[1]-L[0]
    if L.shape==(3,3) and np.all(L==np.diag(np.diag(L))):L=np.diag(L)
    L=np.broadcast_to(L,(3,)).astype(float)
    check(np.all(L>0))
    minsep=cKDTree(X%L,boxsize=L).query(X%L,k=2)[0][:,1].min()
    V=np.asarray(a['trajectory_start_velocities'])
    check(V.ndim==3 and V.shape[1:]==X.shape)
    hashes=[hashlib.sha256(np.ascontiguousarray(x)).hexdigest() for x in V]
    ke=.5*np.square(V).sum(axis=(1,2))
    ind=np.asarray(a['time_indices']).astype(int)
    ret=dict(N=len(X),labels=np.unique(a['types'],return_counts=True)[1].tolist(),box=L.tolist(),
        meta=str(a['metadata'])[:300],minsep=minsep,replicates=len(V),n_unique=len(set(hashes)),
        vcom_max=np.linalg.norm(V.mean(1),axis=1).max(),kini=ke.mean(),ksd=ke.std(),nt=len(a['time']),
        indices=ind.tolist(),times=np.asarray(a['time'])[ind].tolist(),is_values=np.asarray(a['is_values']).tolist(),
        target_shape=list(np.shape(a['trajectory_target_positions'])),vhash=hashes)
    return ret
def main():
    info=[];seen=set();overlap=0
    for T in TEMPS:
        for k in range(1,4):
            p=Path(f'data/KAmeta/T{T}_{k}.bin');e=entry(T,k)
            data=p.read_bytes()
            a=checked(data,e)
            r=geom(a)
            r.update(T=T,ID=k,sha256=hashlib.sha256(data).hexdigest())
            vh=r.pop('vhash');overlap+=len(seen.intersection(vh));seen.update(vh)
            info.append(r)
            if k==1:print(T,r['target_shape'],r['meta'],r['indices'],r['times'],str(r['is_values'])[:210])
    print('same times within T?',{T:len({tuple(r['times']) for r in info if r['T']==T}) for T in TEMPS})
    print('minsep',min(r['minsep'] for r in info),'max vcom',max(r['vcom_max'] for r in info),
          'ksd',min(r['ksd'] for r in info),max(r['ksd'] for r in info),'repeated velocities',overlap)
    Path('checks/KA_format.json').write_text(json.dumps(dict(rows=info,repeated=overlap),indent=2,default=lambda x:x.item())+'\n')
if __name__=='__main__':main()

