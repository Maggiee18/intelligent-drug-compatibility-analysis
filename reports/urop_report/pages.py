import subprocess, json, re
def roman(n): return ['i','ii','iii','iv','v','vi','vii','viii'][n-1]
n=int(re.search(r'Pages:\s+(\d+)',subprocess.run(['pdfinfo','report.pdf'],capture_output=True,text=True).stdout).group(1))
P=[subprocess.run(['pdftotext','-f',str(p),'-l',str(p),'-layout','report.pdf','-'],capture_output=True,text=True).stdout for p in range(1,n+1)]
norm=lambda s: re.sub(r'\s+',' ',s)
P=[norm(p) for p in P]
ch1=[i for i,p in enumerate(P) if p.strip().startswith('Chapter 1')][0]
lab=lambda i: str(i-ch1+1)
E2=json.load(open('entries.json')); out={}
ack=[i for i,p in enumerate(P) if p.strip().startswith('ACKNOWLEDGMENT')][0]
for name in ['ACKNOWLEDGMENT','ABSTRACT','LIST OF TABLES','LIST OF FIGURES']:
    i=[k for k,p in enumerate(P[:ch1]) if p.strip().startswith(name)][0]; out[name]=roman(i-ack+1)
for e in E2['toc']:
    if e[0]=='ch':
        k=int(e[1].split('.')[0].split()[1]); i=[j for j,p in enumerate(P) if j>=ch1 and p.strip().startswith(f'Chapter {k}')][0]; out[e[1]]=lab(i)
    elif e[0]=='top':
        i=[j for j,p in enumerate(P) if j>=ch1 and e[1] in p and not p.strip().startswith('CONTENTS')][0]; out[e[1]]=lab(i)
    else:
        num=e[1]; w=e[2].split()[0]
        pat=re.escape(num)+r'\s+'+re.escape(w.upper() if e[0]=='h2' else w)
        i=[j for j,p in enumerate(P) if j>=ch1 and re.search(r'(^|\s)'+pat,p)][0]; out[num]=lab(i)
for num,t in E2['lot']:
    i=[j for j,p in enumerate(P) if f'Table {num}:' in p][0]; out['T'+num]=lab(i)
for num,t in E2['lof']:
    i=[j for j,p in enumerate(P) if f'Figure {num}:' in p][0]; out['F'+num]=lab(i)
open('pages.txt','w').write(repr(out)); print(out)
