"""Exact two-spin complete-reset null model; synthetic, not physical data."""
import math,json
def run():
    # Bell state under independent local exponential dephasing.
    rows=[]
    for t2 in (400,2440,4340):
        for delay in (0.01,0.1,1,10):
            c=math.exp(-2*delay/t2)
            for cycles in (1,10,30,100,1000,10000):
                rows.append(dict(t2_us=t2,delay_us=delay,cycles=cycles,coherence=c,target_met=c>=.99999))
            assert all(x["coherence"]==c for x in rows[-6:])
    return rows
if __name__=="__main__": print(json.dumps(run(),indent=2))
