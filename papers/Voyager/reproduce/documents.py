"""The final document map. No scratch or preview TeX sources."""
from pathlib import Path
from hashlib import sha256
import csv

ROOT = Path(__file__).resolve().parents[1]
PAIRS = {"flow":3,"area":3,"passive":4,"active":4,"switch":2,"time":3,"tag":3,"palette":3}
NOTES = {"channels":"channels/Note", "notes":"notes/Notes", "guide":"guide/Guide"}


def documents(which=None):
    for key,version in PAIRS.items():
        if which and key not in which:
            continue
        letters,settings = ("letter","sm") if key == "passive" else (key+"Letter",key+"SM")
        review = Path("review") / ("" if key == "passive" else key) / "joint" / str(version)
        for sub,name in ((letters,"Letter"),(settings,"SM")):
            yield key,Path(sub)/name,review
    for key,name in NOTES.items():
        if not which or key in which:
            yield key,Path(name),None


def inputs(which=None):
    for k,doc,review in documents(which):
        for ext in ("*.tex","*.inc"):
            for file in (ROOT/doc.parent).glob(ext):
                if file.name != "Preview.tex":
                    yield file.relative_to(ROOT)
    for ext in ("*.tex","*.bib"):
        for f in (ROOT/"shared").glob(ext):
            yield f.relative_to(ROOT)
    for f in (ROOT/"figures").glob("*.pdf"):
        yield f.relative_to(ROOT)
    if not which or "guide" in which:
        for name in ("cluster","shift"):
            yield Path("guide")/(name+".pdf")


def check():
    rows=[]
    for k,p,review in documents():
        pdf=p.with_suffix(".pdf")
        actual=sha256((ROOT/pdf).read_bytes()).hexdigest()
        if review:
            hashes={r.split()[1]:r.split()[0] for r in (ROOT/review/"PDF.sha256").read_text().splitlines() if r.strip()}
            if hashes[pdf.name]!=actual:
                raise RuntimeError("frozen digest mismatch for "+str(pdf))
            for author in ("GPT","Neon"):
                fname="decisions.md" if k=="switch" and author=="GPT" else author+".md"
                body=(ROOT/review/fname).read_text().strip()
                signature="----GPT" if author=="GPT" else "----Gemini Neon"
                if actual not in body or not body.endswith(signature):
                    raise RuntimeError("missing signed reference in "+str(review)+"/"+author)
        rows.append((k,str(pdf),actual, str(review) if review else "technical or teaching note, no paired signatures"))
    return rows


if __name__=="__main__":
    import sys
    writer=csv.writer(sys.stdout)
    writer.writerow(["group","document","sha256","paired_review"])
    writer.writerows(check())
