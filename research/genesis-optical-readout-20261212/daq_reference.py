"""GENESIS synthetic DAQ reference; no hardware control or experimental evidence."""
import argparse, hashlib, json, os, random, sqlite3, uuid
from datetime import datetime, timezone

def classify(n, threshold):
    return int(n < threshold)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--db", default="genesis-synthetic.sqlite")
    p.add_argument("--shots", type=int, default=10)
    p.add_argument("--node", default="sim-01")
    a=p.parse_args()
    rng=random.Random(42)
    with sqlite3.connect(a.db) as db:
        db.execute("PRAGMA synchronous=FULL")
        db.execute("CREATE TABLE IF NOT EXISTS events(id TEXT PRIMARY KEY, payload TEXT NOT NULL, sha256 TEXT NOT NULL)")
        for cycle in range(a.shots):
            counts=[rng.randrange(0,20) for _ in range(2)]
            event=dict(id=str(uuid.uuid4()), node=a.node, cycle=cycle, timestamp=datetime.now(timezone.utc).isoformat(), counts=counts, bits=[classify(n,10) for n in counts], threshold=10, calibration="synthetic-only", basis="Z", synthetic=True)
            payload=json.dumps(event,sort_keys=True)
            digest=hashlib.sha256(payload.encode()).hexdigest()
            db.execute("INSERT INTO events VALUES(?,?,?)",(event["id"],payload,digest))
            db.commit()
            stored, checksum=db.execute("SELECT payload,sha256 FROM events WHERE id=?",(event["id"],)).fetchone()
            if hashlib.sha256(stored.encode()).hexdigest()!=checksum:
                raise RuntimeError("Integrity check failed")
            # Physical shutdown/reset requires a separately validated hardware adapter.
            print(event["id"], event["bits"], "committed; simulated cycle only")
if __name__=="__main__":
    main()
