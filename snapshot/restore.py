"""Restore a selected part of the private Voyager snapshot or verify a local copy."""
import argparse, csv, hashlib, os, subprocess, tarfile, tempfile
from pathlib import Path

here=Path(__file__).resolve().parent
project=here.parent
repository='iqgnehscici/Voyager_review'
tag='k3-paused-20261224'
chunk=1024*1024

def manifest(name,field):
    with (here/name).open(encoding='utf8',newline='')as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    data={r[field]:r for r in rows}
    if len(data)!=len(rows):raise ValueError('Duplicate entry in '+name)
    return data

def checked(root,name):
    if '\\' in name or ':' in name or name.startswith('/') or '..' in name.split('/'):
        raise ValueError('Unsafe path '+name)
    dest=root/name
    if dest.is_symlink() or not dest.resolve().is_relative_to(root.resolve()):
        raise ValueError('Path outside destination '+name)
    return dest

def verify(p,r):
    if not p.is_file() or p.stat().st_size!=int(r['bytes']):
        raise ValueError('Missing or different file '+str(p))
    with p.open('rb')as f:
        if hashlib.file_digest(f,'sha256').hexdigest()!=r['sha256']:
            raise ValueError('SHA-256 mismatch '+str(p))

def store_file(path,r,blocks):
    # Existing data must be identical. Never replace a file from another run.
    if path.exists():
        verify(path,r)
        for _ in blocks:pass
        return
    path.parent.mkdir(parents=True,exist_ok=True)
    name=None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as tmp:
            name=Path(tmp.name)
            for data in blocks:tmp.write(data)
        verify(name,r)
        if path.exists():verify(path,r)
        elif os.name=='nt':os.rename(name,path)
        else:os.link(name,path)
    finally:
        if name is not None:name.unlink(missing_ok=True)

def chunks(reader):
    while True:
        data=reader.read(chunk)
        if not data:break
        yield data

def unpack(archive,expected,out):
    try:import zstandard
    except ImportError:raise SystemExit('Install the zstandard package to restore .tar.zst files.')
    remaining=set(expected)
    with archive.open('rb')as fp,zstandard.ZstdDecompressor().stream_reader(fp)as zr:
        with tarfile.open(fileobj=zr,mode='r|',bufsize=chunk)as t:
            for member in t:
                nm=member.name
                if not member.isfile() or nm not in remaining or member.size!=int(expected[nm]['bytes']):
                    raise ValueError('Unexpected member '+nm)
                remaining.remove(nm)
                with t.extractfile(member)as data:
                    store_file(checked(out,nm),expected[nm],chunks(data))
    if remaining:raise ValueError('Archive is incomplete '+str(archive))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--assets',type=Path,default=project/'release-assets',help='Local release downloads')
    p.add_argument('--output',type=Path,default=project,help='Restore or verify below this directory')
    p.add_argument('--prefix',action='append',help='Release asset prefix. Repeat to select several sets.')
    p.add_argument('--fetch',action='store_true',help='Use an authenticated GitHub CLI to download missing assets')
    p.add_argument('--verify-only',action='store_true',help='Check the restored files without writing anything')
    p.add_argument('--git-only',action='store_true',help='Verify original Git-side files and skip release data')
    p.add_argument('--list',action='store_true',help='List selected release assets')
    args=p.parse_args()
    files=manifest('files.tsv','path')
    data=manifest('assets.tsv','name')
    if args.git_only and (args.fetch or args.prefix):p.error('Choose --git-only or release assets')
    if args.verify_only and args.fetch:p.error('Cannot download in verification mode')
    root=args.output.resolve()
    store=args.assets.resolve()
    selections=args.prefix or ['']
    selected={s for s in data if any(s.startswith(x) for x in selections)}
    if any(not any(s.startswith(x)for s in data)for x in selections):p.error('Unknown asset prefix')
    mapping={}
    for key,r in files.items():mapping.setdefault(r['location'],{})[key]=r
    plans=[]
    for loc,entries in sorted(mapping.items()):
        if loc=='git':continue
        names=sorted(k for k in data if k.startswith(loc[:-1])) if loc.endswith('*') else [loc]
        if not names:raise ValueError('No asset for '+loc)
        if selected.intersection(names):plans.append((entries,names))
    if args.list:
        for _,names in plans:
            for s in names:print(s,data[s]['bytes'])
        return
    if args.git_only or (args.verify_only and not args.prefix):
        for name,r in mapping['git'].items():verify(checked(root,name),r)
        print('Verified',len(mapping['git']),'original files from Git.',flush=True)
        if args.git_only:return
    def asset(s):
        path=checked(store,s)
        if not path.exists() and args.fetch:
            store.mkdir(exist_ok=True,parents=True)
            subprocess.run(['gh','release','download',tag,'--repo',repository,'--pattern',s,'--dir',str(store)],check=True)
        verify(path,data[s])
        return path
    total=0
    for entries,names in plans:
        if args.verify_only:
            for name,r in entries.items():verify(checked(root,name),r)
        elif names[0].endswith('.tar.zst'):
            unpack(asset(names[0]),entries,root)
        else:
            if len(entries)!=1:raise ValueError('Bad split archive')
            name,r=next(iter(entries.items()))
            def joined():
                for s in names:
                    with asset(s).open('rb')as stream:yield from chunks(stream)
            store_file(checked(root,name),r,joined())
        total+=len(entries)
        print('Checked',names[0],len(entries),'files.',flush=True)
    print('Verified',total,'files from the release.')
if __name__=='__main__':main()
