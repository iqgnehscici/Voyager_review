"""Supplemental pypdf inspection of code/rebuild_docs.py --visual outputs.
Call from the top-level directory. No PDF is modified. Does not request URLs.
"""
from pathlib import Path
import io,json,hashlib,sys
from urllib.parse import urlsplit
from collections import Counter
import pypdf
from pypdf.generic import IndirectObject, DictionaryObject

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def ids(reader):
    assert set(reader.xref).issubset({0,65535})
    return sorted((set(reader.xref[0])|set(reader.xref_objStm))-{0})

def serialized(obj):
    s=io.BytesIO()
    obj.write_to_stream(s)
    return s.getvalue()

def links(reader):
    resolved=[]
    names=reader.named_destinations
    for i,page in enumerate(reader.pages):
        for x in page.get('/Annots',[]):
            annotation=x.get_object()
            assert annotation['/Subtype']=='/Link'
            act=annotation['/A']
            if act['/S']=='/URI':
                target=str(act['/URI'])
                assert urlsplit(target).scheme in ('http','https','mailto'),target
                resolved.append((i,'uri',target))
            else:
                assert act['/S']=='/GoTo'
                dest=names[act['/D']]
                num=reader.get_destination_page_number(dest)
                assert 0<=num<len(reader.pages)
                resolved.append((i,'internal',num))
    return resolved

def compare(d):
    if not __debug__:raise RuntimeError('Do not use optimized Python.')
    record=json.loads((d/'report.json').read_text())
    stats={}
    for name,row in record['files'].items():
        orig=Path(name)
        remade=d/name
        assert row['visual_and_text_equal'] and not row['warnings']
        assert sha(orig)==row['sha256']
        assert (sha(orig)==sha(remade))==row['byte_equal']
        a=pypdf.PdfReader(orig)
        items=links(a)
        assert len(a.pages)==row['pages']
        different=[]
        if not row['byte_equal']:
            b=pypdf.PdfReader(remade)
            assert items==links(b)
            assert ids(a)==ids(b)
            for i in ids(a):
                x,y=[r.get_object(IndirectObject(i,0,r)) for r in [a,b]]
                if serialized(x)==serialized(y):continue
                assert isinstance(x,DictionaryObject)
                if x.get('/Type')=='/XRef':
                    assert y.get('/Type')=='/XRef'
                    different.append('cross-reference stream')
                else:
                    assert all(r.trailer.raw_get('/Info').idnum==i for r in [a,b])
                    keys=sorted(k for k in set(x)|set(y) if x.get(k)!=y.get(k))
                    assert set(keys)<=set(['/CreationDate','/ModDate']),keys
                    different.extend(keys)
        stats[name]=dict(pages=len(a.pages),byte_equal=row['byte_equal'],
            rebuilt_sha256=sha(remade),different_indirect_objects_or_keys=different,
            links=dict(Counter(x[1] for x in items)))
    print(json.dumps(dict(pypdf=pypdf.__version__,files=stats,scope='Validated internal page targets and local URI equality. No web access or citation-content check. Object comparison concerns indirect objects as serialized by pypdf.'),indent=2))
if __name__=='__main__':compare(Path(sys.argv[1]))
