from pathlib import Path
import zipfile,io,subprocess,bisect,sys,pickletools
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
    data=subprocess.check_output(['curl.exe','-fsSL','--max-time','40','--max-filesize',str(b-a),'-r',f'{a}-{b-1}',self.url])
    assert len(data)==b-a,(a,b,len(data))
    self.cache.append((a,data))
    self.p=end
    return data[start-a:end-a]
for k,name,n in [('10118191','GlassBench.zip',6042260027),('10975591','dataset_800.zip',4839944847)]:
 if k=='10118191': continue
 try:
    z=zipfile.ZipFile(Remote('https://zenodo.org/records/'+k+'/files/'+name,n))
    infos=z.infolist()
    print(k,len(infos),[a.filename for a in infos[:9]],flush=True)
    Path(k+'.txt').write_text('\n'.join(f'{a.filename} {a.file_size} {a.compress_size}' for a in infos),encoding='utf8')
    for a in infos:
        path=a.filename
        if 'README' in path and 'traj' in path and a.file_size<20000:
            print(path,z.read(a).decode('utf-8',errors='replace'),flush=True)
    if k=='10975591':
        a=next(a for a in infos if 0<a.file_size<30000000 and a.compress_size>500000)
        data=z.read(a)
        print(a.filename,[(op.name,arg if isinstance(arg,int) else str(arg)[:80]) for op,arg,pos in pickletools.genops(data) if 'INT' in op.name or 'UNICODE' in op.name][:90])
 except Exception as e:print(k,type(e),e)


