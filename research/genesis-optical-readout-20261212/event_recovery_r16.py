"""CERN-inspired synthetic event builder; not CERN software or a hardware driver."""
import sqlite3, json, hashlib, tempfile
def digest(s): return hashlib.sha256(s.encode()).hexdigest()
class Builder:
    def __init__(self,path):
        self.db=sqlite3.connect(path)
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.executescript("CREATE TABLE IF NOT EXISTS fragments(run TEXT, shot INTEGER, channel INTEGER, payload TEXT, hash TEXT, PRIMARY KEY(run,shot,channel)); CREATE TABLE IF NOT EXISTS events(run TEXT, shot INTEGER, payload TEXT, hash TEXT, PRIMARY KEY(run,shot));")
    def ingest(self,run,shot,channel,bit,photons):
        if channel not in (0,1) or bit not in (0,1,None): raise ValueError("invalid fragment")
        p=json.dumps(dict(bit=bit,photons=photons),sort_keys=True)
        with self.db:
            self.db.execute("INSERT OR IGNORE INTO fragments VALUES(?,?,?,?,?)",(run,shot,channel,p,digest(p)))
            old=self.db.execute("SELECT payload,hash FROM fragments WHERE run=? AND shot=? AND channel=?",(run,shot,channel)).fetchone()
            if old!=(p,digest(p)): raise ValueError("conflicting fragment")
            rows=self.db.execute("SELECT channel,payload,hash FROM fragments WHERE run=? AND shot=? ORDER BY channel",(run,shot)).fetchall()
            if len(rows)==2:
                if any(digest(x[1])!=x[2] for x in rows): raise ValueError("corruption")
                event=json.dumps([json.loads(x[1]) for x in rows],sort_keys=True)
                self.db.execute("INSERT OR IGNORE INTO events VALUES(?,?,?,?)",(run,shot,event,digest(event)))
        return self.recover(run,shot) is not None
    def recover(self,run,shot):
        row=self.db.execute("SELECT payload,hash FROM events WHERE run=? AND shot=?",(run,shot)).fetchone()
        if not row: return None
        if digest(row[0])!=row[1]: raise ValueError("corrupt event")
        return json.loads(row[0])
    def close(self): self.db.close()
def test():
    with tempfile.TemporaryDirectory() as d:
        p=d+"/events.db"; b=Builder(p)
        assert not b.ingest("synthetic",1,1,0,3)
        b.close(); b=Builder(p)
        assert b.ingest("synthetic",1,0,1,1)
        assert b.ingest("synthetic",1,0,1,1)
        b.close(); b=Builder(p)
        assert [x["bit"] for x in b.recover("synthetic",1)]==[1,0]
        b.close()
        print("Synthetic restart/reassembly assertions passed")
if __name__=="__main__": test()
