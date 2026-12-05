"""Read-only document concordance audit. Similarity is a triage metric, not proof of scientific equality."""
import collections, difflib, hashlib, html, json, pathlib, re, subprocess, unicodedata, zipfile
from html.parser import HTMLParser
from urllib.parse import unquote, urlsplit
from xml.etree import ElementTree as ET

ROOT=pathlib.Path(__file__).resolve().parents[1]
OUT=ROOT/'validation'/'document-concordance-output'
OUT.mkdir(exist_ok=True)
W='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
class Links(HTMLParser):
    def __init__(self): super().__init__(); self.links=[]
    def handle_starttag(self,tag,attrs):
        if tag=='a': self.links.extend(v for k,v in attrs if k=='href' and v)
def extract(p):
    if p.suffix.lower()=='.pdf':
        return subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)
    with zipfile.ZipFile(p) as z:
        root=ET.fromstring(z.read('word/document.xml'))
        return '\n'.join(''.join(t.text or '' for t in para.iter(W+'t')) for para in root.iter(W+'p'))
def norm(t):
    t=unicodedata.normalize('NFKC',t).casefold().replace('\u2212','-')
    t=re.sub(r'(?<=\w)-\s*\n\s*(?=\w)','',t)
    return re.findall(r'\w+(?:[.,]\d+)?|[<>=±%−-]',t)
files=collections.defaultdict(set); external=collections.defaultdict(set)
for p in (ROOT/'site').rglob('*.html'):
    parser=Links(); parser.feed(p.read_text(encoding='utf-8',errors='replace'))
    for link in parser.links:
        u=urlsplit(link)
        if not u.path.lower().endswith(('.pdf','.docx')): continue
        if u.scheme or u.netloc:
            external[link].add(str(p.relative_to(ROOT)));continue
        target=(p.parent/unquote(u.path)).resolve()
        if target.is_relative_to(ROOT):files[str(target.relative_to(ROOT))].add(str(p.relative_to(ROOT)))
report={'scope':'local PDF/DOCX links in all site HTML; external URLs listed but not retrieved','files':[],'pairs':[],'external_links':{k:sorted(v) for k,v in external.items()}}
texts={}
for name,links in sorted(files.items()):
    p=ROOT/name; item={'path':name,'links':sorted(links),'exists':p.is_file()}
    if p.is_file():
        try:
            data=p.read_bytes();item.update(bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
            text=extract(p);texts[name]=text
            item['text_chars']=len(text.strip());item['text_status']='extracted' if text.strip() else 'empty'
            (OUT/(name.replace('/','__')+'.txt')).write_text(text,encoding='utf-8')
            item['review_excerpts']=[line.strip() for line in text.splitlines() if re.search(r'P[1-5]\b|Route [MV]|Ruta [MV]|60[–-]80|63[.,]4|95[.,]2|0[.,]85|3[.,]3 ms|355\s|246[.,]9|0[.,]014|0[.,]0081|51[.,]68|57[.,]92|Bell.*0[.,][78]',line,re.I)][:25]
        except Exception as e:item['text_status']='error';item['error']=str(e)
    report['files'].append(item)
for n,t in texts.items():
    if not n.lower().endswith('.docx'):continue
    q=n[:-5]+'.pdf'
    if q not in texts: continue
    a,b=norm(t),norm(texts[q]); m=difflib.SequenceMatcher(None,a,b,autojunk=False)
    edits=[{'op':op,'docx':' '.join(a[i:j])[:350],'pdf':' '.join(b[k:l])[:350]} for op,i,j,k,l in m.get_opcodes() if op!='equal']
    report['pairs'].append({'docx':n,'pdf':q,'normalized_token_similarity':round(m.ratio(),6),'normalized_exact':a==b,'docx_tokens':len(a),'pdf_tokens':len(b),'difference_examples':edits[:12]})
(OUT/'report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print('DOCUMENT_CONCORDANCE_SUMMARY',json.dumps({'local_links':len(files),'external_links':len(external),'extracted':len(texts),'missing':[i['path'] for i in report['files'] if not i['exists']],'errors':[i['path'] for i in report['files'] if i.get('text_status') in ('error','empty')],'pairs':[{k:v for k,v in x.items() if k!='difference_examples'} for x in report['pairs']]},ensure_ascii=False))
for f in report['files']:
    if 'review_excerpts' in f:print('DOC_EXCERPTS',json.dumps({'path':f['path'],'lines':f['review_excerpts'][:12]},ensure_ascii=False))
for x in report['pairs']:print('PAIR_DIFFERENCES',json.dumps(x,ensure_ascii=False))
