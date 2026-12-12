"""CQL C.4 static and deployed-site audit; standard library only."""
import argparse, collections, concurrent.futures, posixpath, re, sys
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urlsplit, unquote, quote
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError
import xml.etree.ElementTree as ET

BASE="https://diegoalonsok-png.github.io/carbon-quantum-lab/"
HIST={"legacy-index.html","site/c7-v2-manuscript-en.html","site/c7-v2-manuscript-es.html","site/c7-v5-manuscript-en.html","site/edition-b7.html","site/edition-b7-en.html","site/edition-b7-es.html"}
VAR={"qpu","c7-64","c7-ring","c7-compute","c7-harmony","c7-angle","c7-angle-notch","object-c7-ring","object-c7-64"}
CURRENT_GENESIS = frozenset(["site/genesis-repetition-20261212/index.html","site/genesis-classical-interconnect-20261212/index.html","site/genesis-en-coherence-20261212.html","site/genesis-optical-validation-20261211/index.html","site/genesis-qb-20261211/index.html","site/genesis-en-audit-20261209.html","site/genesis-en-research.html","site/genesis-research-20261208/index.html","site/genesis-research-20261208/cycle-validation.html","site/genesis-research-20261208/reset-separated-execution.html"])
FROZEN_METADATA_EXCEPTIONS = frozenset(["site/genesis-100-article-20261208/index-es.html","site/genesis-100-article-20261208/index.html","site/genesis-academic-layout-20261208/index.html","site/genesis-asqr-r60-20261208/index.html","site/genesis-direct-readout-20261208/index.html","site/genesis-r19-r30-20261208/index.html","site/genesis-r48-parallel-20261208/index.html","site/genesis-r49-redundancy-20261208/index.html","site/genesis-r50-distributed-20261208/index.html","site/genesis-r51-100-20261208/index.html","site/genesis-r52-validation-20261208/index.html","site/genesis-research-20261208/constructive-feasibility.html","site/genesis-research-20261208/critical-path.html","site/genesis-research-20261208/optical-reset-budget.html","site/genesis-single-cycle-20261208/index.html"])
def state(p):
    # Nucleosynthesis is an independent research programme, not a GENESIS device variant.
    # Preserve its existing metadata; all other link and sitemap checks still apply.
    if p.startswith("site/nucleogenesis/"): return None
    if p in CURRENT_GENESIS: return None
    if p.startswith("site/c7-speculation/"): return "EXPLORATORY / ESPECULACIÓN"
    if p in HIST or p.startswith(("site/archive/","afternoon-2026-12-01/")) or p.startswith("site/edition-b7"): return "HISTORICAL / HISTÓRICO"
    if p.startswith("site/") and (Path(p).stem.removesuffix("-es").removesuffix("-en") in VAR or "genesis" in p.lower()): return "NON-PRIORITY / NO PRIORITARIA"
    return None
class Page(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True); self.ids=set(); self.links=[]; self.noindex=False
    def handle_starttag(self,tag,attrs):
        a={k:v or "" for k,v in attrs}
        if a.get("id"): self.ids.add(a["id"])
        if tag=="a" and a.get("name"): self.ids.add(a["name"])
        if tag in ("a","link") and a.get("href"): self.links.append(a["href"])
        if tag in ("img","script","iframe","source") and a.get("src"): self.links.append(a["src"])
        if tag=="meta" and a.get("name","").lower()=="robots":
            self.noindex |= "noindex" in re.split(r"[,\s]+",a.get("content","").lower())
        if tag=="meta" and a.get("http-equiv","").lower()=="refresh":
            m=re.search(r"\burl\s*=\s*(.*)",a.get("content",""),re.I)
            if m: self.links.append(m[1].strip().strip("'\x22"))
def local(root,src,href,base):
    u=urlsplit(href.strip()); b=urlsplit(base)
    if u.scheme or u.netloc:
        if u.scheme not in ("http","https","") or u.netloc!=b.netloc: return None,""
        if not u.path.startswith(b.path): return None,""
        p=u.path[len(b.path):]
    elif u.path.startswith("/"):
        p=u.path[len(b.path):] if u.path.startswith(b.path) else u.path.lstrip("/")
    elif not u.path: return src,unquote(u.fragment)
    else: p=posixpath.join(src.relative_to(root).parent.as_posix(),u.path)
    target=(root/unquote(p)).resolve()
    if not target.is_relative_to(root): return root/"__outside_repository__",unquote(u.fragment)
    if target.is_dir(): target=target/"index.html"
    return target,unquote(u.fragment)
def status(url):
    for method in ("HEAD","GET"):
        try:
            with urlopen(Request(url,method=method,headers={"User-Agent":"CQL-audit/1.0"}),timeout=15) as r: return url,r.status
        except HTTPError as e:
            if method=="HEAD": continue
            return url,e.code
        except (URLError,TimeoutError) as e: return url,str(e)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--root",type=Path,default=Path("."));ap.add_argument("--base-url",default=BASE);ap.add_argument("--http",action="store_true");ap.add_argument("--http-all-html",action="store_true");ap.add_argument("--http-only",action="store_true");ap.add_argument("--generate-sitemap",action="store_true");ap.add_argument("--apply-status",action="store_true");a=ap.parse_args()
    root=a.root.resolve();base=a.base_url.rstrip("/")+"/";allowed=[x.strip() for x in (root/"ci/sitemap_allowlist.txt").read_text().splitlines() if x.strip() and not x.startswith("#")]
    if len(allowed)!=len(set(allowed)): raise SystemExit("Duplicate allowlist paths")
    if a.generate_sitemap:
        ns="http://www.sitemaps.org/schemas/sitemap/0.9";ET.register_namespace("",ns);doc=ET.Element("{"+ns+"}urlset")
        for p in allowed: ET.SubElement(ET.SubElement(doc,"{"+ns+"}url"),"{"+ns+"}loc").text=base+p
        ET.indent(doc);ET.ElementTree(doc).write(root/"sitemap.xml",encoding="utf-8",xml_declaration=True)
    files=sorted(p for p in root.rglob("*") if p.is_file() and p.suffix.lower() in (".html",".htm") and ".git" not in p.relative_to(root).parts)
    errors=[];parsed={}
    if not a.http_only:
        locs=[(n.text or "").strip() for n in ET.parse(root/"sitemap.xml").findall(".//{*}loc")]
        expected=[base+p for p in allowed]
        for x in sorted(set(locs)-set(expected)): errors.append("Unexpected sitemap URL "+x)
        for x in sorted(set(expected)-set(locs)): errors.append("Missing sitemap URL "+x)
        if len(locs)!=len(set(locs)): errors.append("Duplicate sitemap URL")
        for p in allowed:
            if not (root/p).is_file(): errors.append("Missing canonical resource "+p)
        for f in files:
            rel=f.relative_to(root).as_posix();s=f.read_text(encoding="utf-8",errors="replace");p=Page();p.feed(s);label=state(rel)
            if a.apply_status and label and rel not in FROZEN_METADATA_EXCEPTIONS:
                if not p.noindex: s=re.sub(r"(<head(?:\s[^>]*)?>)",r'\1<meta name="robots" content="noindex, follow">',s,count=1,flags=re.I)
                if 'id="cql-archive-status"' not in s:
                    home=posixpath.relpath("site/index.html",posixpath.dirname(rel) or ".")
                    banner=f'<aside id="cql-archive-status" role="note" style="padding:12px;border-bottom:1px solid #888"><strong>{label}</strong> · Not the current experimental protocol / No es el protocolo experimental vigente. <a href="{home}">C7-1</a></aside>'
                    s=re.sub(r"(<body(?:\s[^>]*)?>)",lambda m:m[0]+banner,s,count=1,flags=re.I)
                f.write_text(s,encoding="utf-8");p=Page();p.feed(s)
            if label and not p.noindex:
                if rel in FROZEN_METADATA_EXCEPTIONS and rel not in allowed:
                    print("Preserved archival metadata exception; noindex not asserted: "+rel, file=sys.stderr)
                else:
                    errors.append("Missing noindex "+rel)
            if rel in FROZEN_METADATA_EXCEPTIONS and rel in allowed:
                errors.append("Frozen historical exception must not be in canonical sitemap "+rel)
            if rel in allowed and p.noindex: errors.append("Canonical page marked noindex "+rel)
            parsed[f]=p
        for f,p in parsed.items():
            for href in p.links:
                target,frag=local(root,f,href,base)
                if target is None: continue
                if not target.exists(): errors.append(f"Broken link {f.relative_to(root)} -> {href}")
                elif frag and target in parsed and frag not in parsed[target].ids and not frag.startswith(":~:text="): errors.append(f"Broken anchor {f.relative_to(root)} -> {href}")
    if a.http or a.http_all_html or a.http_only:
        rels=sorted(set(allowed)|({f.relative_to(root).as_posix() for f in files} if a.http_all_html else set()))
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
            for url,result in pool.map(status,[base+quote(p,safe="/") for p in rels]):
                if result!=200: errors.append(f"HTTP {result} {url}")
    print(f"HTML inventory: {len(files)}; canonical resources: {len(allowed)}; findings: {len(errors)}")
    for e in errors: print(e,file=sys.stderr)
    return bool(errors)
if __name__=="__main__": raise SystemExit(main())
