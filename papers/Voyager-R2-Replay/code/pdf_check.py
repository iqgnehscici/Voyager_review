"""Extract text and small contact sheets for independent local review. No source changes."""
from pathlib import Path
import sys,math,hashlib
import pypdfium2 as pdf
from PIL import Image,ImageOps,ImageDraw
src=Path(sys.argv[1]);out=Path('build')/'pages'/src.stem;out.mkdir(parents=True,exist_ok=True)
step=16;cols=4;width=216;height=310
if len(sys.argv)>2:width=int(sys.argv[2]);height=int(1.435*width)
book=pdf.PdfDocument(src);text=[];hashes=hashlib.sha256(src.read_bytes()).hexdigest();print(src,len(book),'pages',hashes)
for no in range(len(book)):
    idx=no%step
    if not idx:
        im=Image.new('RGB',(cols*(width+8),((min(step,len(book)-no)+cols-1)//cols)*(height+18)),(220,226,232))
        ink=ImageDraw.Draw(im)
    pg=book.get_page(no)
    txt=pg.get_textpage().get_text_bounded().replace('\r','')
    text.append(f'\n\n[Page {no+1}]\n'+txt)
    if '??' in txt or '\ufffd' in txt or len(txt)<90: print(no+1,len(txt),'inspect')
    tile=pg.render(scale=1.05).to_pil().convert('RGB')
    if len(sys.argv)>3 and str(no+1) in sys.argv[3:]:tile.save(out/f'page{no+1}.png')
    tile.thumbnail((width,height))
    x=(idx%cols)*(width+8);y=(idx//cols)*(height+18)
    im.paste(tile,(x+4,y+2))
    ink.text((x+4,y+height+3),str(no+1),fill=(0,0,0))
    if idx==step-1 or no==len(book)-1:im.save(out/f'sheet{no//step+1}.jpg',quality=89)
    pg.close()
(out/'text.txt').write_text(''.join(text))
(out/'pdf.sha256').write_text(hashes+'  '+str(src)+'\n')

