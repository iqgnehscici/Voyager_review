"""Small public-file inspections. Run from K3-study with Python 3.11+ and curl. No pickle execution."""
from pathlib import Path
import tarfile, zipfile,io,subprocess,pickletools,hashlib,zlib,struct,collections
class Remote(io.RawIOBase):
 def __init__(self,url,n):
    self.url=url
    self.n=n
    self.p=0
    self.cache=[]
    self.budget=14500000
 def seek(self,i,whence=0):
    self.p=[0,self.p,self.n][whence]+i
    return self.p
 def tell(self):
    return self.p
 def seekable(self):
    return True
 def read(self,n=-1):
    start=self.p
    end=self.n if n<0 else min(self.n,start+n)
    if end<=start:return b''
    for i,data in self.cache:
        if i<=start and end<=i+len(data):
            self.p=end
            return data[start-i:end-i]
    a,b=(self.n-256000,self.n) if start>self.n-256000 else (start,min(max(end,start+16000),self.n))
    if b-a>self.budget: raise ValueError(b-a)
    self.budget-=b-a
    data=subprocess.check_output(['curl','-fsSL','--max-time','40','--max-filesize',str(b-a),'-r',f'{a}-{b-1}',self.url])
    assert len(data)==b-a,(a,b,len(data))
    self.cache.append((a,data))
    self.p=end
    return data[start-a:end-a]

root='https://zenodo.org/records/'
def sodium():
    z=zipfile.ZipFile(Remote(root+'10975591/files/dataset_800.zip',4839944847))
    velocity=[]
    for id in [1,2,3]:
        a=z.getinfo(f'dataset_800/30Na_{id}.pickle')
        z.fp.seek(a.header_offset)
        head=z.fp.read(30)
        x,y=struct.unpack_from('<HH',head,26)
        z.fp.seek(a.header_offset+30+x+y)
        data=zlib.decompressobj(-15).decompress(z.fp.read(350000),600000)
        vlist=[]; velocity.append(vlist)
        try:
            start=False
            for op,arg,pos in pickletools.genops(data):
                if op.name=='SHORT_BINUNICODE' and arg=='start_velocities': start=True
                if start and op.name in ('BYTEARRAY8','BINBYTES','BINBYTES8') and len(arg)==72000:
                    vlist.append(hashlib.sha256(arg).hexdigest()[:16])
        except ValueError: pass
        print(id,'first velocity hashes',vlist,flush=True)
def glassbench():
    z=zipfile.ZipFile(Remote(root+'10118191/files/GlassBench.zip',6042260027))
    infos=z.infolist()
    print(len(infos),flush=True)
    ka=[a for a in infos if a.filename.startswith('GlassBench/KA2D_trajectories/')]
    print([a.filename for a in ka[:14]])
    print(z.read('GlassBench/KA2D_trajectories/README').decode(),flush=True)
    for t in ['T0.30']:
    
        a=z.getinfo('GlassBench/KA2D_trajectories/'+t+'.tar.xz')
        with z.open(a) as part,tarfile.open(fileobj=part,mode='r|xz') as stream:
            for file in stream:
                if not file.isfile() or not file.name.endswith('.npz') or '/train/N1290' not in '/'+file.name: continue
                print(file.name)
                assert file.size<2000000
                q=zipfile.ZipFile(io.BytesIO(stream.extractfile(file).read()))
                print(q.namelist(),flush=True)
                with zipfile.ZipFile('training_geometry_'+t+'.npz','w') as out:
                    for k in q.namelist():
                        if k in ['types.npy','initial_positions.npy','box.npy','type.npy']:
                            out.writestr(k,q.read(k))
                break
    

def hard_spheres():
    import json
    meta=json.loads(subprocess.check_output(['curl','-fsSL','--max-time','30','--max-filesize','500000',root.replace('/records/', '/api/records/')+'16947949']))
    a=next(f for f in meta['files'] if f['key']=='DATA_PACKAGE.zip')
    print(a['size'],flush=True)
    z=zipfile.ZipFile(Remote(root+'16947949/files/DATA_PACKAGE.zip',a['size']))
    print('members',len(z.infolist()))
    counts=collections.Counter('/'.join(i.filename.split('/')[:-1]) for i in z.infolist() if 'DATA/' in i.filename and not i.is_dir() and '__MACOSX' not in i.filename)
    paths=[i.filename for i in z.infolist() if not i.is_dir() and '__MACOSX' not in i.filename]
    print('categories',collections.Counter('/'.join(p.split('/')[:4]) for p in paths if 'DATA/' in p).most_common(35))
    print('README files',[p for p in paths if 'read' in p.lower()][:50])
    print('small system examples',[p for p in paths if '_2000/' in p][:10])
    print('example trajectory',[p for p in paths if 'Prun1_fcom/snapshots/' in p][:4])
    print('codes',[p for p in paths if 'CODES/' in p][:30])
    for size in ['_2000/', '_100000/']:
        data=[p for p in paths if size in p and '/snapshots/' in p]
        runs=collections.Counter(p.rsplit('/snapshots/',1)[0] for p in data)
        print(size,'count of folders by number of snapshots',collections.Counter(runs.values()))
        print('launch counts by start',collections.Counter(p.rsplit('/',1)[0] for p in runs))
        print(data[:2])
    print('examples at N=2000', [p for p in paths if '_2000/data_propensity' in p][:5])
    for i in z.infolist():
        if i.filename in ['DATA_PACKAGE/CODES/READ_ME', 'DATA_PACKAGE/DATA/READ_ME']:
            print(i.filename,z.read(i).decode('utf-8',errors='replace')[:5000])

if __name__=='__main__':
    import sys
    names={'sodium':sodium,'glassbench':glassbench,'hard_spheres':hard_spheres}
    for k in sys.argv[1:] or names:
        names[k]()

