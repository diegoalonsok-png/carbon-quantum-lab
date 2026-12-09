"""Maintain CQL web metadata. Python 3.10+, standard library only."""
import argparse
from pathlib import Path
import re, posixpath
from html import escape
from html.parser import HTMLParser
import xml.etree.ElementTree as ET
from check_site import BASE, state, local, FROZEN_METADATA_EXCEPTIONS

NS="http://www.sitemaps.org/schemas/sitemap/0.9"
START="<!-- cql-status-banner:start -->"
END="<!-- cql-status-banner:end -->"
ALIASES={"index.html":"site/index.html","site/index-en.html":"site/index.html"}
class Metadata(HTMLParser):
    def __init__(self):
        super().__init__();self.robots=[];self.canonical=[];self.refresh=[]
    def handle_starttag(self,tag,attrs):
        a={k.lower():v or "" for k,v in attrs}
        if tag=="meta" and a.get("name","").lower()=="robots":self.robots.append(a.get("content",""))
        if tag=="link" and "canonical" in a.get("rel","").lower().split():self.canonical.append(a.get("href",""))
        if tag=="meta" and a.get("http-equiv","").lower()=="refresh":
            m=re.search(r"\burl\s*=\s*(.+)$",a.get("content",""),re.I)
            self.refresh.append(m[1].strip().strip("'\x22") if m else None)
def metadata(s):
    p=Metadata();p.feed(s);return p
def insert_head(s,tag):
    if not re.search(r"</head\s*>",s,re.I):raise ValueError("missing head")
    return re.sub(r"</head\s*>",lambda m:tag+"\n"+m[0],s,count=1,flags=re.I)
def stamp(s,rel,label):
    p=metadata(s)
    if not any("noindex" in re.split(r"[,\s]+",x.lower()) for x in p.robots):
        s=insert_head(s,'<meta name="robots" content="noindex,follow">')
    home=posixpath.relpath("site/index.html",posixpath.dirname(rel) or ".")
    block=START+'\n<aside id="cql-archive-status" role="note" style="padding:12px;border-bottom:1px solid #888"><strong>'+escape(label)+'</strong> · Not the current experimental protocol / No es el protocolo experimental vigente. <a href="'+escape(home,quote=True)+'">C7-1</a></aside>\n'+END
    pattern=re.escape(START)+r".*?"+re.escape(END)
    if re.search(pattern,s,re.S):return re.sub(pattern,lambda m:block,s,count=1,flags=re.S)
    s=re.sub(r'<aside\b[^>]*\bid=["\x27]cql-archive-status["\x27][^>]*>.*?</aside>', '',s,count=1,flags=re.I|re.S)
    if not re.search(r"<body(?:\s[^>]*)?>",s,re.I):raise ValueError("missing body")
    return re.sub(r"<body(?:\s[^>]*)?>",lambda m:m[0]+"\n"+block,s,count=1,flags=re.I)
def canonical(s,expected):
    p=metadata(s)
    if p.canonical==[expected]:return s
    if p.canonical:raise ValueError("existing canonical differs; inspect manually")
    return insert_head(s,'<link rel="canonical" href="'+escape(expected,quote=True)+'">')
def read_allowed(root):
    a=[x.strip() for x in (root/"ci/sitemap_allowlist.txt").read_text().splitlines() if x.strip() and not x.lstrip().startswith("#")]
    if len(a)!=len(set(a)):raise ValueError("duplicate allowlist")
    for p in a:
        if p.startswith("/") or ".." in Path(p).parts or p in ALIASES or not (root/p).is_file():raise ValueError("invalid canonical resource "+p)
    return a
def build(root,base,allowed):
    ET.register_namespace("",NS);doc=ET.Element("{"+NS+"}urlset")
    for p in allowed:ET.SubElement(ET.SubElement(doc,"{"+NS+"}url"),"{"+NS+"}loc").text=base+p
    ET.indent(doc,space="  ");return ET.tostring(doc,encoding="unicode",xml_declaration=True)+"\n"
def redirects(root,pages,base,allowed):
    errors=[];edges={}
    for f,p in pages.items():
        if len(p.refresh)>1:errors.append("multiple refresh tags: "+str(f))
        for href in p.refresh:
            if not href:errors.append("malformed refresh: "+str(f));continue
            t,_=local(root,f,href,base)
            if t is not None:
                edges[f]=t
                if not t.is_file():errors.append("broken refresh: "+str(f))
    for f in edges:
        seen=set();t=f
        while t in edges:
            if t in seen:errors.append("refresh cycle: "+str(f));break
            seen.add(t);t=edges[t]
    for alias,primary in ALIASES.items():
        f=root/alias;t=root/primary
        if f not in pages or edges.get(f)!=t:errors.append("incorrect alias: "+alias)
        elif pages[f].canonical!=[base+primary]:errors.append("incorrect alias canonical: "+alias)
    return errors
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--root",type=Path,default=Path("."));ap.add_argument("--base-url",default=BASE);ap.add_argument("--build-sitemap",action="store_true");ap.add_argument("--stamp",action="store_true");ap.add_argument("--check",action="store_true");a=ap.parse_args()
    root=a.root.resolve();base=a.base_url.rstrip("/")+"/";allowed=read_allowed(root);errors=[];pages={};changed=0
    if a.build_sitemap:(root/"sitemap.xml").write_text(build(root,base,allowed),encoding="utf-8")
    for f in sorted(root.rglob("*.html"))+sorted(root.rglob("*.htm")):
        rel=f.relative_to(root).as_posix()
        if ".git" in f.relative_to(root).parts:continue
        s=f.read_text(encoding="utf-8");u=s
        try:
            label=state(rel)
            if label and rel not in FROZEN_METADATA_EXCEPTIONS:u=stamp(u,rel,label)
            if rel in allowed:u=canonical(u,base+rel)
        except ValueError as e:errors.append(rel+": "+str(e))
        if u!=s:
            changed+=1
            if a.stamp:f.write_text(u,encoding="utf-8")
            elif a.check:errors.append("pending markup: "+rel)
        pages[f]=metadata(u if a.stamp else s)
    if a.check:
        errors.extend(redirects(root,pages,base,allowed))
        tree=ET.parse(root/"sitemap.xml")
        locs=[n.text for n in tree.findall(".//{*}loc")]
        if tree.getroot().tag!="{"+NS+"}urlset" or sorted(locs)!=sorted(base+p for p in allowed):errors.append("sitemap differs from allowlist")
    print("HTML:",len(pages),"markup changes:",changed,"findings:",len(errors))
    for e in errors:print(e)
    return bool(errors)
if __name__=="__main__":raise SystemExit(main())
