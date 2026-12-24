"""Check historic protocol, calculation and review checksums, including earlier versions.

Use on the complete evidence directory. Files in the compact reader are a subset.
No digest or source in the archive is modified. Outputs CSV on standard output.
Use --release after merging all archive volumes. It labels absent raw downloads
and the nine web receipts intentionally excluded from the shared packages.
"""
import argparse
from collections import Counter
from pathlib import Path
from hashlib import sha256
import csv
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
old = {
    ("protocol/FILTER.sha256","checks/filtered.md"):("checks/filtered.original.md",None),
    ("protocol/SOLITON_SECTORS_CODE.sha256","code/sectors.py"):("protocol/sectors_initial.py",None),
    ("protocol/SOLITON_SECTORS_REPAIR.sha256","code/sectors.py"):("protocol/sectors_preflight.py",None),
    ("protocol/VOLUME.sha256","checks/tomography.md"):("checks/tomography.md",2924),
    ("protocol/WIND_FIRST.sha256","checks/defect.md"):("checks/defect.md",4788),
    ("checks/LOCAL_first.sha256","code/local_growth.py"):("checks/local_growth_first.py.txt",None)
}


def locate(lock, name, digest):
    src,limit=old.get((str(lock.relative_to(ROOT)), name),(name,None))
    if Path(src).is_absolute() or ".." in Path(src).parts:
        raise ValueError("unsafe historical locator")
    found=False
    for p in [ROOT/src,lock.parent/src]:
        if not p.is_file():
            continue
        found=True
        body=p.read_bytes()
        if sha256(body[:limit]).hexdigest()!=digest:
            continue
        state="archived_copy" if name!=src else "exact_prefix" if limit else "as_named"
        return str(p.relative_to(ROOT)), limit or "", state
    return src,limit or "","mismatch" if found else "missing"


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--release',action='store_true')
    args=ap.parse_args()
    omitted={
        'literature/access/'+item for item in
        ('basigo_metadata.json','basigosinglefile.meta','oval.meta','oval.doi.json',
         'oval.metadata.json','oval_index.html','oval.readme','oval_left.http','oval_right.http')
    }
    with (ROOT/'reproduce/inputs.csv').open() as f:
        public={r['path']:r['sha256'] for r in csv.DictReader(f)}
    with (ROOT/'verification/history.csv').open() as f:
        expected={(r['digest_file'],r['recorded_path'],r['recorded_sha256']) for r in csv.DictReader(f)}
    observed=set()
    out=csv.writer(sys.stdout)
    out.writerow(["digest_file","recorded_path","recorded_sha256","verified_path","first_bytes_only","status"])
    summary=Counter()
    for section in ("protocol","checks","review"):
        for lock in sorted((ROOT/section).rglob("*.sha256")):
            for line in lock.read_text().splitlines():
                record=re.fullmatch(r"([0-9a-f]{64}) [ *](.+)",line)
                if not record:
                    raise ValueError(str(lock))
                digest,name=record.groups()
                path,n,state=locate(lock,name,digest)
                observed.add((str(lock.relative_to(ROOT)),name,digest))
                if args.release and state=='missing':
                    if name in omitted:
                        state='web_receipt_not_distributed'
                    elif public.get(name)==digest:
                        state='download_needed'
                out.writerow([lock.relative_to(ROOT),name,digest,path,n,state])
                summary[state]+=1
    print(dict(summary),file=sys.stderr)
    invalid=(len(expected)!=614 or observed!=expected or summary['mismatch'] or summary['missing']
             or summary['archived_copy']!=4 or summary['exact_prefix']!=2
             or summary['web_receipt_not_distributed']>9 or summary['download_needed']>7
             or sum(summary.values())!=614)
    if invalid:
        sys.exit("Check missing files and merge the full distribution. Keep the reference CSV unchanged.")
