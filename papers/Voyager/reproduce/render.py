"""Compare all pages by rendering with one PDF engine in one environment.

Install pypdfium2==5.13.0 for this optional check. Raster equality at this scale
tests the visible page, not metadata, links, auxiliary files, or PDF bytes.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import struct
import sys
import pypdfium2 as pdfium
from documents import documents, ROOT, PAIRS, NOTES


def rendered(path, scale):
    doc=pdfium.PdfDocument(path)
    result=[]
    for i in range(len(doc)):
        page=doc[i]
        bmp=page.render(scale=scale)
        h=hashlib.sha256(struct.pack("!III",bmp.width,bmp.height,bmp.stride))
        h.update(bytes(bmp.buffer))
        result.append(h.hexdigest())
        bmp.close()
        page.close()
    doc.close()
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest",type=Path,required=True,help="build or replay directory")
    p.add_argument("--scale",type=float,default=1.5)
    p.add_argument("--figures",action="store_true",help="compare plotted figures instead of manuscripts")
    p.add_argument("--only",nargs="+",choices=list(PAIRS)+list(NOTES))
    args=p.parse_args()
    out=csv.writer(sys.stdout)
    out.writerow(["document","page","scale","reference_render_sha256","new_render_sha256","status"])
    if args.figures:
        paths=sorted(f.relative_to(ROOT) for f in (ROOT/"figures").glob("*.pdf"))
        paths+=[Path("guide/cluster.pdf"),Path("guide/shift.pdf")]
    else:
        paths=[f.with_suffix(".pdf") for _,f,_ in documents(args.only)]
    failed=[]
    for rel in paths:
        a=rendered(ROOT/rel,args.scale)
        b=rendered(args.dest/rel,args.scale) if (args.dest/rel).exists() else []
        for i in range(max(len(a),len(b))):
            left=a[i] if i<len(a) else "missing"
            right=b[i] if i<len(b) else "missing"
            out.writerow([rel,i+1,args.scale,left,right,"identical" if left==right else "different"])
            if left!=right:
                failed.append((str(rel),i+1))
        sys.stdout.flush()
    if failed:
        sys.exit("Inspect "+str(failed[:20]))


if __name__=="__main__":
    main()
