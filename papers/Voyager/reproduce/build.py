"""Compile copied TeX sources. The signed reference PDFs remain untouched."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import sys
from documents import ROOT, PAIRS, NOTES, documents, inputs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dest",type=Path,required=True,help="an unused build directory")
    p.add_argument("--only",nargs="+",choices=list(PAIRS)+list(NOTES))
    args=p.parse_args()
    dst=args.dest.resolve()
    dst.mkdir(parents=True,exist_ok=False)
    for rel in inputs(args.only):
        (dst/rel).parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(ROOT/rel,dst/rel)
    # The later database protects the capital P in "Position workbooks".
    # Point these temporary copies to the earlier frozen bibliography.
    # No scientific content or signed source file is rewritten.
    for family,doc,_ in documents(args.only):
        if family in {"flow","active","channels"}:
            copy=dst/doc.with_suffix(".tex")
            s=copy.read_text()
            if s.count(r"\bibliography{../shared/references}")!=1:
                raise ValueError("cannot locate bibliography of "+str(doc))
            copy.write_text(s.replace(r"\bibliography{../shared/references}",
                                      r"\bibliography{../shared/references_early}"))
    bad=[]
    for family,doc,_ in documents(args.only):
        engine="-xelatex" if family=="guide" else "-pdf"
        cmd=["latexmk","-norc",engine,"-interaction=nonstopmode","-halt-on-error",doc.name+".tex"]
        with (dst/doc.with_suffix(".build")).open("w") as output:
            job=subprocess.run(cmd,cwd=dst/doc.parent,stdout=output,stderr=subprocess.STDOUT)
        log=dst/doc.with_suffix(".log")
        text=log.read_text(errors="replace") if log.is_file() else ""
        issues=[line for line in text.splitlines() if re.search(r"^(?:! |Overfull |Missing character:|LaTeX Warning:|Package \S+ Warning:)|undefined (?:references|citations)|multiply-defined labels",line)]
        if job.returncode!=0 or not (dst/doc.with_suffix(".pdf")).is_file():
            bad.append(str(doc))
        if any("undefined" in x or "Missing character:" in x or "multiply-defined" in x for x in issues):
            bad.append(str(doc))
        print(doc, "exit", job.returncode, "layout/reference messages",len(issues), flush=True)
        for issue in issues[:5]:
            print("   ",issue[:130])
    if bad:
        sys.exit("Review builds in "+str(dst)+": "+", ".join(sorted(set(bad))))


if __name__=="__main__":
    main()
