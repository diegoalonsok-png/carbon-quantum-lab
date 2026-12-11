#!/usr/bin/env python3
"""GENESIS EN Q→B: fixed-budget decoder of archived synthetic LATE/QSW channel.
Not a photon-level model, not an experimental calibration or quantum-state transfer.
Rows are hypotheses (deterministic expected output 00,01,10,11); columns are observed labels.
"""
import itertools, json, math, struct
K=((.9093878063365437,.03591062712399958,.04599851426272617,.008703052276734229),(.05803092172231931,.8872675117382217,.009983086945164657,.044718479594295646),(.06835486874169792,.009747027064512644,.8870314518575698,.034866652336221104),(.011574637142735395,.06652725866347503,.05643937152474845,.8654587326690402))
LABELS=('00','01','10','11')
RECORD=struct.Struct('<QQQIIIIHBBd12x') # 64 bytes, little endian

def decode(counts):
    ll=[sum(c*math.log(p) for c,p in zip(counts,row)) for row in K]
    m=max(ll); w=[math.exp(x-m) for x in ll]; s=sum(w); p=[x/s for x in w]
    h=max(range(4),key=p.__getitem__)
    return h,p[h],p

def evaluate(n,threshold=.9999):
    total=wrong=accepted=accepted_wrong=0.
    for a in range(n+1):
      for b in range(n-a+1):
       for c in range(n-a-b+1):
        counts=(a,b,c,n-a-b-c)
        mult=math.factorial(n)/math.prod(math.factorial(k) for k in counts)
        mass=[.25*mult*math.prod(p**k for p,k in zip(row,counts)) for row in K]
        h,confidence,_=decode(counts); s=sum(mass); e=sum(mass[j] for j in range(4) if j!=h)
        total+=s; wrong+=e
        if confidence>=threshold:accepted+=s; accepted_wrong+=e
    assert abs(total-1)<1e-12
    return dict(n=n,forced_error=wrong,coverage=accepted,conditional_error=accepted_wrong/accepted if accepted else None)

def main():
    assert all(abs(sum(row)-1)<1e-12 for row in K)
    assert RECORD.size==64
    packet=RECORD.pack(1,2,3,4,5,6,7,8,2,1,.9999)
    assert RECORD.unpack(packet)[8:10]==(2,1)
    rate=50/(245e-6)
    print(json.dumps(dict(channel=K,labels=LABELS,assumptions='iid archived synthetic LATE channel; uniform deterministic hypotheses; fixed n; no calibration',threshold=.9999,results=[evaluate(n) for n in range(1,11)],packet_bytes=RECORD.size,round_us=245,records_per_second=rate,bytes_per_second=64*rate),indent=2))
if __name__=='__main__':main()
