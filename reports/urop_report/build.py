import re, os, shutil, html, sys
from PIL import Image
sys.path.insert(0,'.'); from content import *
SRC='un'; OUT='build'
if os.path.exists(OUT): shutil.rmtree(OUT)
shutil.copytree(SRC,OUT)
X=open(f'{OUT}/word/document.xml',encoding='utf8').read()
RELS=open(f'{OUT}/word/_rels/document.xml.rels',encoding='utf8').read()
PAGES=eval(open('pages.txt').read()) if os.path.exists('pages.txt') else {}
FONT='<w:rFonts w:ascii="Palatino Linotype" w:cs="Palatino Linotype" w:eastAsia="Palatino Linotype" w:hAnsi="Palatino Linotype"/>'
esc=lambda s: html.escape(s,quote=False)
def runs(text,extra=''):
    out=[]
    for part in re.split(r'(\*\*[^*]+\*\*|\*[^*]+\*)',text):
        if not part: continue
        b=i=''
        if part.startswith('**'): part=part[2:-2]; b='<w:b/><w:bCs/>'
        elif part.startswith('*'): part=part[1:-1]; i='<w:i/><w:iCs/>'
        out.append(f'<w:r><w:rPr>{FONT}{b}{i}{extra}</w:rPr><w:t xml:space="preserve">{esc(part)}</w:t></w:r>')
    return ''.join(out)
P_BODY=lambda t: f'<w:p><w:pPr><w:spacing w:after="160" w:before="0" w:line="360" w:lineRule="auto"/><w:jc w:val="both"/></w:pPr>{runs(t)}</w:p>'
H1=lambda n,t: f'<w:p><w:pPr><w:pStyle w:val="Heading1"/><w:spacing w:after="382" w:before="0" w:line="398" w:lineRule="exact"/></w:pPr><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">Chapter {n}</w:t><w:br/><w:t xml:space="preserve">{esc(t)}</w:t></w:r></w:p>'
H1plain=lambda t: f'<w:p><w:pPr><w:pStyle w:val="Heading1"/></w:pPr><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{esc(t)}</w:t></w:r></w:p>'
SPACER='<w:p><w:pPr><w:pStyle w:val="Spacer"/><w:keepNext/><w:spacing w:after="0" w:before="0" w:line="916" w:lineRule="exact"/></w:pPr></w:p>'
H2=lambda n,t: f'<w:p><w:pPr><w:pStyle w:val="Heading2"/></w:pPr><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{n}</w:t></w:r><w:r><w:tab/></w:r><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{esc(t)}</w:t></w:r></w:p>'
H3=lambda n,t: f'<w:p><w:pPr><w:pStyle w:val="Heading3"/><w:spacing w:before="360"/></w:pPr><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{n}</w:t></w:r><w:r><w:tab/></w:r><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{esc(t)}</w:t></w:r></w:p>'
LI=lambda t: f'<w:p><w:pPr><w:pStyle w:val="ListItem"/><w:numPr><w:ilvl w:val="0"/><w:numId w:val="2"/></w:numPr></w:pPr>{runs(t)}</w:p>'
CAP=lambda t,before=259: f'<w:p><w:pPr><w:pStyle w:val="Caption"/><w:spacing w:after="240" w:before="{before}"/></w:pPr><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{esc(t)}</w:t></w:r></w:p>'
EQ=lambda t: f'<w:p><w:pPr><w:spacing w:after="200" w:before="120"/><w:jc w:val="center"/></w:pPr>{runs(t,"<w:i/><w:iCs/>")}</w:p>'
CODE_FONT='<w:rFonts w:ascii="Courier New" w:cs="Courier New" w:hAnsi="Courier New"/><w:sz w:val="16"/><w:szCs w:val="16"/>'
def CODE(lines):
    out=[]
    for k,l in enumerate(lines):
        top='<w:top w:val="single" w:sz="4" w:space="4" w:color="999999"/>' if k==0 else ''
        bot='<w:bottom w:val="single" w:sz="4" w:space="4" w:color="999999"/>' if k==len(lines)-1 else ''
        out.append(f'<w:p><w:pPr><w:pBdr>{top}<w:left w:val="single" w:sz="4" w:space="4" w:color="999999"/>{bot}<w:right w:val="single" w:sz="4" w:space="4" w:color="999999"/></w:pBdr><w:shd w:val="clear" w:color="auto" w:fill="F4F4F4"/><w:spacing w:after="0" w:before="{120 if k==0 else 0}" w:line="240" w:lineRule="auto"/><w:ind w:left="120" w:right="120" w:firstLine="0"/><w:jc w:val="left"/></w:pPr><w:r><w:rPr>{CODE_FONT}</w:rPr><w:t xml:space="preserve">{esc(l)}</w:t></w:r></w:p>')
    out.append('<w:p><w:pPr><w:spacing w:after="120" w:before="0"/></w:pPr></w:p>')
    return ''.join(out)
def CELL(t,w,header=False):
    b='<w:b/><w:bCs/>' if header else ''
    bd='<w:tcBorders><w:bottom w:val="double" w:color="000000" w:sz="3"/></w:tcBorders>' if header else ''
    return f'<w:tc><w:tcPr><w:tcW w:type="dxa" w:w="{w}"/>{bd}<w:tcMar><w:top w:type="dxa" w:w="40"/><w:left w:type="dxa" w:w="80"/><w:bottom w:type="dxa" w:w="40"/><w:right w:type="dxa" w:w="80"/></w:tcMar><w:vAlign w:val="center"/></w:tcPr><w:p><w:pPr><w:pStyle w:val="TableText"/></w:pPr><w:r><w:rPr>{FONT}{b}<w:sz w:val="19"/><w:szCs w:val="19"/></w:rPr><w:t xml:space="preserve">{esc(t)}</w:t></w:r></w:p></w:tc>'
def TBL(header,rows,widths):
    W=sum(widths)
    grid=''.join(f'<w:gridCol w:w="{w}"/>' for w in widths)
    tr=f'<w:tr><w:trPr><w:tblHeader/><w:cantSplit/></w:trPr>'+''.join(CELL(h,w,True) for h,w in zip(header,widths))+'</w:tr>'
    for r in rows: tr+='<w:tr><w:trPr><w:cantSplit/></w:trPr>'+''.join(CELL(c,w) for c,w in zip(r,widths))+'</w:tr>'
    return f'<w:tbl><w:tblPr><w:tblW w:type="dxa" w:w="{W}"/><w:jc w:val="center"/><w:tblBorders><w:top w:val="double" w:color="000000" w:sz="3"/><w:left w:val="double" w:color="000000" w:sz="3"/><w:bottom w:val="double" w:color="000000" w:sz="3"/><w:right w:val="double" w:color="000000" w:sz="3"/><w:insideH w:val="single" w:color="000000" w:sz="3"/><w:insideV w:val="single" w:color="000000" w:sz="3"/></w:tblBorders><w:tblLayout w:type="fixed"/></w:tblPr><w:tblGrid>{grid}</w:tblGrid>{tr}</w:tbl>'
rid=[100]; docpr=[100]
def FIG(key,width_in):
    src=f'img/{key}.png'; w,h=Image.open(src).size
    wi=min(width_in,5.5); hi=wi*h/w
    if hi>7.2: hi=7.2; wi=hi*w/h
    cx,cy=int(wi*914400),int(hi*914400)
    rid[0]+=1; docpr[0]+=1; r=f'rIdImg{rid[0]}'
    shutil.copy(src,f'{OUT}/word/media/{key}.png')
    global RELS
    RELS=RELS.replace('</Relationships>',f'<Relationship Id="{r}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="media/{key}.png"/></Relationships>')
    return f'<w:p><w:pPr><w:pStyle w:val="Figure"/><w:keepNext/><w:spacing w:before="200"/></w:pPr><w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0"><wp:extent cx="{cx}" cy="{cy}"/><wp:effectExtent t="0" r="0" b="0" l="0"/><wp:docPr id="{docpr[0]}" name="{key}" descr="{key}"/><wp:cNvGraphicFramePr><a:graphicFrameLocks xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" noChangeAspect="1"/></wp:cNvGraphicFramePr><a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:pic xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:nvPicPr><pic:cNvPr id="0" name="{key}.png"/><pic:cNvPicPr><a:picLocks noChangeAspect="1"/></pic:cNvPicPr></pic:nvPicPr><pic:blipFill><a:blip r:embed="{r}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill><pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>'
TOC=[]; LOT=[]; LOF=[]
def chapter(n,title,blocks):
    out=[SPACER,H1(n,title)]; TOC.append(('ch',f'Chapter {n}.  {title}'))
    t=f=0; prev=None
    for b in blocks:
        k=b[0]
        if k=='p':
            pb=P_BODY(b[1])
            if prev=='li': pb=pb.replace('w:after="160" w:before="0"','w:after="160" w:before="280"',1)
            out.append(pb)
        elif k=='h2': out.append(H2(b[1],b[2])); TOC.append(('h2',b[1],' '.join(w if i==0 or w.lower() not in ('and','of','the','in','to','for','by','with','a') else w.lower() for i,w in enumerate(b[2].title().split()))))
        elif k=='h3': out.append(H3(b[1],b[2])); TOC.append(('h3',b[1],b[2]))
        elif k=='li': out+= [LI(x) for x in b[1]]
        elif k=='eq': out.append(EQ(b[1]))
        elif k=='code': out.append(CODE(b[1]))
        elif k=='fig':
            f+=1; cap=f'Figure {n}.{f}: {b[2]}'; out.append(FIG(b[1],b[3])); out.append(CAP(cap)); LOF.append((f'{n}.{f}',b[2]))
        elif k=='tbl':
            t+=1; cap=f'Table {n}.{t}: {b[1]}'
            out.append(CAP(cap,200).replace('w:after="240"','w:after="120"').replace('<w:pStyle w:val="Caption"/>','<w:pStyle w:val="Caption"/><w:keepNext/>'))
            out.append(TBL(b[2],b[3],b[4])); out.append('<w:p><w:pPr><w:spacing w:after="120" w:before="0"/></w:pPr></w:p>'); LOT.append((f'{n}.{t}',b[1]))
        prev=k
    return ''.join(out)
def REF(i,a,b,c,d):
    return (f'<w:p><w:pPr><w:pStyle w:val="RefEntry"/><w:spacing w:before="0"/></w:pPr><w:r><w:tab/></w:r><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">[{i}]</w:t></w:r><w:r><w:tab/></w:r>'
            f'<w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{esc(a+b)}</w:t></w:r><w:r><w:rPr>{FONT}<w:i/><w:iCs/></w:rPr><w:t xml:space="preserve">{esc(c)}</w:t></w:r><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{esc(d)}</w:t></w:r></w:p>')
# ---- split body at SECT paragraphs ----
paras=list(re.finditer(r'<w:p>(?:(?!</w:p>).)*?<w:sectPr.*?</w:sectPr></w:pPr></w:p>',X,flags=re.S))
assert len(paras)>=9, len(paras)
def sect_before(label):
    pos=X.index(label)
    return [m for m in paras if m.end()<=pos][-1]
sects=[sect_before(f'>Chapter {k}</w:t>') for k in range(1,9)]
front_end=sects[0].end()   # front matter section break (paragraph 114)
# chapters 1..7 lie between sects[k].end() and sects[k+1].start(); ch8 after sects[7] until final body sectPr
body_end=X.rindex('<w:sectPr')
pieces=[X[:front_end]]
for k in range(7):
    title,blocks=CH[k]
    pieces.append(chapter(k+1,title,blocks)); pieces.append(sects[k+1].group(0))
tail=chapter(8,'CONCLUSION',CH8)
tail+=SPACER+H1plain('REFERENCES')+''.join(REF(i+1,*r) for i,r in enumerate(REFS))
pieces.append(tail); pieces.append(X[body_end:])
X=''.join(pieces)
TOC.append(('top','REFERENCES'))
# ---- front matter text ----
rep=[("UROP PROJECT TITLE",TITLE_UP),("UROP Project Title",TITLE),
     ("Akshaya Kirti Krovvidi (AP22110010599)","Sai Meghana Annepu (AP23110011478)"),
     ("Sriya Palla (AP22110010705)","Devi Harshitha Penugonda (AP23110011657)"),
     ("Nipun Sai Kokonda (AP22110010675)","Lakshmi Maheswari Yedumbakula (AP23110011590)"),
     ("Akshaya Kirti Krovvidi, Sriya Palla, Nipun Sai Kokonda,","Sai Meghana Annepu, Devi Harshitha Penugonda, Lakshmi Maheswari Yedumbakula"),
     ("Akshaya Kirti Krovvidi, Sriya Palla, Nipun Sai Kokonda","Sai Meghana Annepu, Devi Harshitha Penugonda, Lakshmi Maheswari Yedumbakula"),
     ("(Reg. No. AP22110010599, AP22110010705, AP22110010675)","(Reg. No. AP23110011478, AP23110011657, AP23110011590)"),
     ("Akshaya Kirti Krovvidi","Sai Meghana Annepu"),("Sriya Palla","Devi Harshitha Penugonda"),("Nipun Sai Kokonda","Lakshmi Maheswari Yedumbakula"),
     ("Dr. UROP Guide Name","Dr. Ashmita Dey"),("Dr. V M Manikandan","Dr. Manikandan V M"),("November 15, 2026","November 25, 2026")]
for a,b in rep:
    X=X.replace(esc(a),esc(b))
# acknowledgment example line and wording
X=re.sub(r'<w:p>(?:(?!</w:p>).)*?Given below is an example of acknowledgments(?:(?!</w:p>).)*?</w:p>','',X,count=1,flags=re.S)
X=X.replace('I wish to record my indebtedness','We wish to record our indebtedness').replace('helped me prepare','helped us prepare')
X=X.replace('I am especially thankful for my guide and supervisor','We are especially thankful to our guide and supervisor').replace('for giving me valuable','for giving us valuable').replace('I am also thankful to','We are also thankful to')
X=X.replace('My friends in my class have always been helpful and I am grateful to them for patiently listening to my presentations on my work related to the Project.','Our friends in class have always been helpful, and we are grateful to them for patiently listening to our presentations on the project.')
# abstract: replace text of the paragraph following ABSTRACT heading
m=re.search(r'(ABSTRACT</w:t></w:r></w:p>)(<w:p>.*?</w:p>)',X,flags=re.S)
ab=m.group(2); new_ab=re.sub(r'(<w:p>.*?</w:pPr>).*',lambda mm: mm.group(1),ab,flags=re.S)+runs(ABSTRACT)+'</w:p>'
X=X[:m.start(2)]+new_ab+X[m.end(2):]
# ---- TOC, LOT, LOF ----
def toc_line(kind,num,text,page):
    pg=str(PAGES.get(num,PAGES.get(text,''))) if num else str(PAGES.get(text,''))
    if kind in('ch','top'):
        return f'<w:p><w:pPr><w:pStyle w:val="TOCEntry"/><w:tabs><w:tab w:val="right" w:pos="7920"/></w:tabs><w:spacing w:before="239"/></w:pPr><w:r><w:rPr>{FONT}<w:b/><w:bCs/></w:rPr><w:t xml:space="preserve">{esc(text)}</w:t></w:r><w:r><w:tab/></w:r><w:r><w:rPr>{FONT}<w:b/><w:bCs/></w:rPr><w:t xml:space="preserve">{pg}</w:t></w:r></w:p>'
    left,hang=(1626,478) if kind=='h2' else (2964,668) if kind=='h3' else (908,550)
    return f'<w:p><w:pPr><w:pStyle w:val="TOCEntry"/><w:tabs><w:tab w:val="left" w:pos="{left}"/><w:tab w:val="right" w:pos="7920" w:leader="dot"/></w:tabs><w:spacing w:before="0"/><w:ind w:left="{left}" w:hanging="{hang}"/></w:pPr><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{num}</w:t></w:r><w:r><w:tab/></w:r><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{esc(text)}</w:t></w:r><w:r><w:tab/></w:r><w:r><w:rPr>{FONT}</w:rPr><w:t xml:space="preserve">{pg}</w:t></w:r></w:p>'
fm=[('top','ACKNOWLEDGMENT'),('top','ABSTRACT'),('top','LIST OF TABLES'),('top','LIST OF FIGURES')]
toc_xml=''
for e in fm+TOC:
    if e[0] in('ch','top'): toc_xml+=toc_line(e[0],'',e[1],None)
    else: toc_xml+=toc_line(e[0],e[1],e[2],None)
lot_xml=''.join(toc_line('lt','T'+n,t+'.',None).replace('>T'+n+'<','>'+n+'<') for n,t in LOT)
lof_xml=''.join(toc_line('lt','F'+n,t,None).replace('>F'+n+'<','>'+n+'<') for n,t in LOF)
def replace_block(X,start_marker,end_marker,new):
    i=X.index(start_marker); i=X.index('</w:p>',i)+6
    # remove following TOCEntry paragraphs
    j=i
    while True:
        m=re.match(r'<w:p><w:pPr><w:pStyle w:val="TOCEntry"/>.*?</w:p>',X[j:],flags=re.S)
        if not m: break
        j+=m.end()
    return X[:i]+new+X[j:]
X=replace_block(X,'>CONTENTS<',None,toc_xml)
def heading_marker(X,name):
    import re as _r
    m=[mm for mm in _r.finditer(r'<w:p><w:pPr><w:pStyle w:val="Heading1"/>(?:(?!</w:p>).)*?>'+name+'</w:t>',X,flags=_r.S)]
    return m[0].group(0)
X=replace_block(X,heading_marker(X,'LIST OF TABLES'),None,lot_xml)
X=replace_block(X,heading_marker(X,'LIST OF FIGURES'),None,lof_xml)
# declaration rows: let long names wrap
i=X.index('Name of student'); j=X.index('</w:tbl>',i); k=X.rindex('<w:tbl>',0,i)
X=X[:k]+X[k:j].replace('w:hRule="exact"','w:hRule="atLeast"').replace('<w:vAlign w:val="bottom"/>','<w:vAlign w:val="top"/>')+X[j:]

# designation under guide name (title page and certificate)
def add_designation(X,nth):
    idxs=[m.start() for m in re.finditer('Dr. Ashmita Dey',X)]
    i=idxs[nth]; ps=X.rindex('<w:p>',0,i); pe=X.index('</w:p>',i)+6
    para=X[ps:pe]
    newp=para.replace('Dr. Ashmita Dey','Assistant Professor, CSE').replace(': Assistant Professor, CSE','Assistant Professor, CSE')
    newp=newp.replace('<w:b/>','').replace('<w:bCs/>','')
    newp=re.sub(r'w:before="\d+"','w:before="0"',newp)
    if nth>0: newp=newp.replace('>: Assistant','>  Assistant').replace('>Assistant Professor, CSE<','>  Assistant Professor, CSE<')
    return X[:pe]+newp+X[pe:]
X=add_designation(X,0)
open(f'{OUT}/word/document.xml','w',encoding='utf8').write(X)
open(f'{OUT}/word/_rels/document.xml.rels','w',encoding='utf8').write(RELS)
ct=open(f'{OUT}/[Content_Types].xml',encoding='utf8').read()
if 'Extension="png"' not in ct: ct=ct.replace('<Default ','<Default Extension="png" ContentType="image/png"/><Default ',1); open(f'{OUT}/[Content_Types].xml','w',encoding='utf8').write(ct)
import json; json.dump({'toc':TOC,'lot':LOT,'lof':LOF},open('entries.json','w'))
print('built', len(TOC), len(LOT), len(LOF))
