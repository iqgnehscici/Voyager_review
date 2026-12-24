"""Compare a fresh replay to the original 695-entry receipt, without copying saved answers."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path,help='root containing a results subdirectory')
    p.add_argument('--subset',action='store_true',help='check every file present, permitting omitted analyses')
    args=p.parse_args()
    with (ROOT/'verification/reference.csv').open() as f:
        ref={x["path"]:x["sha256"] for x in csv.DictReader(f)}
    if len(ref)!=695:
        sys.exit("unexpected reference inventory")
    seen=set()
    failed=[]
    for path in sorted((args.directory/'results').glob('*.*')):
        if not path.is_file() or path.name.startswith('.'):
            continue
        key=str(path.relative_to(args.directory))
        seen.add(key)
        if sha256(path.read_bytes()).hexdigest()!=ref.get(key):
            failed.append(key)
    missing=sorted(set(ref)-seen)
    print(len(seen)-len(failed),"identical,",len(failed),"changed or extra,",len(missing),"not produced")
    if not seen or failed or (missing and not args.subset):
        for x in failed:
            print('inspect',x)
        if not args.subset:
            for x in missing:
                print('missing',x)
        sys.exit(1)


if __name__=='__main__':
    main()
