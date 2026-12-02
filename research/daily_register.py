"""Daily public research register. Inventory and schema checks, not physics validation."""
import datetime as dt
import hashlib
import json
from pathlib import Path
from zoneinfo import ZoneInfo

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/"site-data"
def read(p):
    return json.loads(p.read_text(encoding="utf-8"))
def main():
    ledger=read(DATA/"progress.json")
    errata=read(DATA/"errata.json")
    assert ledger["schema"]==errata["schema"]==1
    records=[]
    for kind,document in (("result",ledger),("erratum",errata)):
        seen=set()
        for row in document["entries"]:
            assert row["id"] not in seen
            seen.add(row["id"])
            assert all(row.get(k) for k in ("date","title_en","title_es","source"))
            path=(ROOT/row["source"]).resolve()
            assert path.is_relative_to(ROOT) and path.is_file(), row["source"]
            raw=path.read_bytes()
            if path.suffix==".json":
                json.loads(raw)
            records.append(dict(kind=kind,id=row["id"],source=row["source"],sha256=hashlib.sha256(raw).hexdigest(),entry_sha256=hashlib.sha256(json.dumps(row,sort_keys=True,ensure_ascii=False).encode()).hexdigest()))
    today=dt.datetime.now(ZoneInfo("America/Argentina/Buenos_Aires")).date().isoformat()
    out=DATA/"daily-log.json"
    report=read(out) if out.exists() else {"schema":1,"days":[]}
    prev=next((d for d in report["days"] if d["date"]<today),None)
    old={(r["kind"],r["id"]):r for r in prev.get("records",[])} if prev else {}
    changed=[r["id"] for r in records if old.get((r["kind"],r["id"]))!=r]
    removed=[r["id"] for r in old.values() if (r["kind"],r["id"]) not in {(a["kind"],a["id"]) for a in records}]
    day=dict(date=today,kind="automated_inventory_check",results=len(ledger["entries"]),errata=len(errata["entries"]),changed=changed,removed=removed,records=records)
    report["days"]=[day]+[d for d in report["days"] if d["date"]!=today]
    report["days"].sort(key=lambda d:d["date"],reverse=True)
    out.write_text(json.dumps(report,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(f"{today}: {day['results']} result records; {day['errata']} errata; {len(changed)} changed. Inventory only.")
if __name__=="__main__":
    main()
