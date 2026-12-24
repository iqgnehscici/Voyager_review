"""A4 English report layout for the frozen study."""
from readout import *
from html import escape
from reportlab.pdfgen import canvas
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.utils import ImageReader
from matplotlib import get_data_path
import os,re
W,H=A4
margin=44.;width=W-2*margin
ink='#142E40';teal='#006E71';grey='#465F71';rust='#A8431C';muted='#D5E1E5'
pale='#EDF6F4';lite='#F2F5F7';champagne='#FBF1EB';white='#FFFFFF'
font=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
backup=Path(get_data_path())/'fonts/ttf'
for label,file,other in [('Body','segoeui','DejaVuSans'),('Bold','segoeuib','DejaVuSans-Bold'),
    ('Serif','georgia','DejaVuSerif'),('Ital','segoeuii','DejaVuSans-Oblique'),
    ('Big','georgiab','DejaVuSerif-Bold'),('Mono','consola','DejaVuSansMono')]:
    p=font/(file+'.ttf')
    pdfmetrics.registerFont(TTFont(label,str(p if p.exists()else backup/(other+'.ttf'))))
pdfmetrics.registerFontFamily('Body',normal='Body',bold='Bold',italic='Ital',boldItalic='Bold')
def fill(c):pdf.setFillColor(colors.HexColor(c))
def line(x,y,X,Y,c=muted,weight=.65):
    pdf.setStrokeColor(colors.HexColor(c));pdf.setLineWidth(weight);pdf.line(x,y,X,Y)
def rect(x,y,w,h,col):
    fill(col);pdf.rect(x,y,w,h,stroke=0,fill=1)
def text(x,y,s,sz=10,f='Body',col=ink,align='l'):
    fill(col);pdf.setFont(f,sz)
    {'l':pdf.drawString,'r':pdf.drawRightString,'c':pdf.drawCentredString}[align](x,y,str(s))
def para(s,maxw,sz=10.6,lead=14.7,f='Body',col=ink,alignment=0):
    p=Paragraph(s,ParagraphStyle('b',fontName=f,fontSize=sz,leading=lead,alignment=alignment,
      textColor=colors.HexColor(col),splitLongWords=0,spaceAfter=0,spaceBefore=0))
    return p,p.wrap(maxw,1000)[1]
def body(s,sz=10.6,lead=14.7,f='Body',col=ink,gap=9):
    global y
    p,h=para(s,width,sz,lead,f,col)
    p.drawOn(pdf,margin,y-h)
    y-=h+gap
def intro(s):body(s,12.3,17.,'Serif',ink,14.)
def h2(s):
    global y
    y-=2
    text(margin,y-10.5,s,11.4,'Bold',teal)
    y-=17.
def caption(s,gap=10.):body(s,9.1,12.7,'Body',grey,gap)
def picture(name,scale=1.,gap=5):
    global y
    img=ImageReader(str(Path('figures')/(name+'.png')))
    a,b=img.getSize();w=width*scale;h=w*b/a
    pdf.drawImage(img,margin+(width-w)/2,y-h,width=w,height=h)
    y-=h+gap
def callout(tag,s,warn=False):
    global y
    inset=12
    p,h=para(s,width-2*inset,10.5,14.5)
    total=h+38
    rect(margin,y-total,width,total,champagne if warn else pale)
    rect(margin,y-total,2.4,total,rust if warn else teal)
    text(margin+inset,y-16,tag,9.6,'Bold',rust if warn else teal)
    p.drawOn(pdf,margin+inset,y-total+10)
    y-=total+12.
def table(head,rows,weights,aligns=None,sz=9.6,pad=4.8,gap=10.,colored=()):
    global y
    cols=np.array(weights,dtype=float);cols=cols/cols.sum()*width
    assert len(head)==len(cols)
    starts=margin+np.cumsum(np.r_[0,cols[:-1]])
    if aligns is None:aligns='l'+'r'*(len(head)-1)
    for j,row in enumerate([head,*rows]):
        parts=[];h0=0
        assert len(row)==len(cols)
        for i,(s,w)in enumerate(zip(row,cols)):
            if j==0:color=white
            elif i in colored:color=teal if 'Pass' in str(s) else rust
            else:color=ink
            style='Bold' if j==0 or i in colored else 'Body'
            p,h=para(str(s),w-11,sz-.5 if j==0 else sz,sz+3.0,style,color,{'r':2,'c':1,'l':0}[aligns[i]])
            h0=max(h0,h);parts.append((p,h))
        height=h0+2*pad
        if j==0 or j%2==0:rect(margin,y-height,width,height,ink if j==0 else lite)
        for x,(p,h)in zip(starts,parts):p.drawOn(pdf,x+5.5,y-(height+h)/2+.6)
        y-=height
    line(margin,y,margin+width,y)
    y-=gap
def page(num,section,title):
    global y,n
    n=num
    pdf.bookmarkPage('p'+str(num));pdf.addOutlineEntry(title,'p'+str(num))
    text(margin,H-38,'K3    /    INDEPENDENT GLASS TEST',8.65,'Bold',teal)
    text(W-margin,H-38,section.upper(),8.65,'Bold',grey,'r')
    line(margin,H-48,W-margin,H-48,ink,1.05)
    text(margin,28,'Computational study     /     Fixed test roster     /     24 December 2026',8.3,'Body',grey)
    text(W-margin,28,f'{num:02}    /    07',8.6,'Bold',ink,'r')
    line(margin,43,W-margin,43)
    y=H-65.
    size=min(24.7,24.7*width/pdfmetrics.stringWidth(title,'Serif',24.7))
    assert size>=18
    text(margin,y-size,title,size,'Serif',ink)
    y-=size+13.
def end():
    print('Page',n,'lower edge',round(y,1),'pt',flush=True)
    if y<45:bad.append(n)
    pdf.showPage()
def span(a):return f'{a[0]:.3f}  [{a[1]:.3f}, {a[2]:.3f}]'
def per(r):return f'{100*float(r):.1f}%'
def sign(r):return f'{100*float(r):+.1f}%'.replace('-','−')
def cite(name,url):return f'<link href="{url}" color="{teal}"><u>{escape(name)}</u></link>'
def start(path='K3-results.pdf'):
    global pdf,bad
    bad=[]
    pdf=canvas.Canvas(path,pagesize=A4,pageCompression=1,invariant=True)
    pdf.setAuthor('K3 independent computational study')
    pdf.setTitle('How far must stochastic inputs reach in a glass?')
    pdf.setSubject('Tests of regional rank variance and order change in hard-sphere glass formers')
def finish():
    pdf.save()
    if bad:raise ValueError(('page overflow',bad))
