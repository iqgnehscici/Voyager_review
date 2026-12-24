"""Optional convenience PDFs. Originals remain the individual approved editions.
Run from any copy with the eight originals, pypdf 6.21.4 and pypdfium2.
No cover, watermark, resampling or typesetting. Old named links are resolved
inside each original before insertion because the original names can collide.
"""
from pathlib import Path
import sys, hashlib, json
import pypdf
from pypdf.generic import NameObject, ArrayObject
import pypdfium2 as pdf

papers=[
 ('M3','Collective Memory in a Mixer That Equilibrates Every Binary Dye','mixing/Mixing.pdf','mixsm/MixingSM.pdf'),
 ('K3','How Many Particles Must Share a Fluctuation in a Glass?', 'ranking/Rank.pdf','ranksm/RankSM.pdf'),
 ('P3','How many colors reveal collective exchange?', 'palette/Palette.pdf','palsm/PaletteSM.pdf'),
 ('V3','Spatial Correlations Beyond a Common Monotone Relaxation Clock','paper/Letter.pdf','sm/SM.pdf')
]
def chunks(pdfpath):
    doc=pdf.PdfDocument(pdfpath)
    for i in range(len(doc)):
        page=doc[i]
        tp=page.get_textpage()
        t=tp.get_text_bounded().encode()
        tp.close()
        bm=page.render(scale=1.25)
        v=hashlib.sha256(bytes(bm.buffer)).hexdigest()
        bm.close();page.close()
        yield (hashlib.sha256(t).hexdigest(),v)
    doc.close()

def link_list(page):
    return [v.get_object() for v in page.get('/Annots',[])]

def local_refs(reader,offset,writing):
    targets=[]
    dd=reader.named_destinations
    for local,page in enumerate(reader.pages):
        row=[]
        for annot in link_list(page):
            action=annot['/A']
            assert annot['/Subtype']=='/Link'
            if action['/S']=='/URI':
                row.append(('url',str(action['/URI'])))
                continue
            assert action['/S']=='/GoTo'
            dst=action['/D']
            if writing:
                d=dd[dst]
                target=reader.get_destination_page_number(d)
                assert 0<=target<len(reader.pages)
                row.append(('page',offset+target,d.dest_array[1:]))
            else:
                row.append(('page',reader.get_page_number(dst[0].get_object())))
        targets.append(row)
    return targets

def nest(writer,reader,outlines,parent,offset):
    last=None
    for v in outlines:
        if isinstance(v,list):
            assert last is not None
            nest(writer,reader,v,last,offset)
        else:
            n=reader.get_destination_page_number(v)
            assert 0<=n<len(reader.pages)
            last=writer.add_outline_item(v.title,offset+n,parent=parent,is_open=False)

def build(destination,complete):
    note='Four Letters and their Supplements' if complete else 'Four Letters'
    w=pypdf.PdfWriter()
    w.add_metadata({'/Title':'Voyager-R2 | '+note,'/Author':'Voyager-R2 research drafts',
        '/Subject':'Reading copy. The original versions are signed separately.'})
    w.page_mode='/UseOutlines'
    allrefs=[]
    reference=[]
    sources=[]
    readers=[]
    for part in range(2 if complete else 1):
        for key,title,letter,sm in papers:
            source=sm if part else letter
            start=len(w.pages)
            r=pypdf.PdfReader(source);readers.append(r)
            ref=local_refs(r,start,True)
            for v in r.pages:
                w.add_page(v)
            for pos,row in enumerate(ref):
                pg=w.pages[start+pos]
                refs=link_list(pg)
                assert len(row)==len(refs)
                for annot,item in zip(refs,row):
                    action=annot['/A']
                    if item[0]=='page':
                        action[NameObject('/D')]=ArrayObject([w.pages[item[1]].indirect_reference]+item[2])
                allrefs.append([x[:2] for x in row])
            name=key+(' | SM | ' if part else ' | Letter | ')+title
            parent=w.add_outline_item(name,start,bold=True,is_open=False)
            nest(w,r,r.outline,parent,start)
            reference.extend(chunks(source))
            sources.append(dict(path=source,first=start+1,last=len(w.pages),
                sha256=hashlib.sha256(Path(source).read_bytes()).hexdigest()))
    p=destination/('Voyager-R2-'+('Letters-and-SM' if complete else 'Four-Letters')+'.pdf')
    if p.exists():raise FileExistsError(p)
    w.write(p)
    c=pypdf.PdfReader(p)
    assert len(c.pages)==len(reference)
    assert [c.get_destination_page_number(v)+1 for v in c.outline if not isinstance(v,list)]==[o['first'] for o in sources]
    saved=local_refs(c,0,False)
    assert saved==allrefs,'link target mismatch'
    current=list(chunks(p))
    assert current==reference,'extracted text or rendered page changed'
    return dict(file=p.name,bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
            pages=len(reference),pypdf=pypdf.__version__,links=sum(map(len,saved)),
            destinations_match=True,page_text_and_raster_90_dpi_match=True,sources=sources)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    directory=Path(sys.argv[1]) if len(sys.argv)>1 else Path('build/reading')
    directory.mkdir(parents=True,exist_ok=True)
    info=[]
    for longcopy in (False,True):
        row=build(directory,longcopy)
        info.append(row)
        print(row['file'],row['pages'],row['bytes'],row['links'],flush=True)
    (directory/'books.json').write_text(json.dumps(info,indent=2)+'\n')

