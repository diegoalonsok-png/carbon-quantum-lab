"""GENESIS-100 CPU integration: synthetic transport and sampling test, not hardware.
Python 3 standard library. Assumed 50 independent two-qubit circuits, no shared quantum state.
"""
import struct, zlib, random, math, json, time
N=50; SHOTS=1000; SEED=20261208
FMT=struct.Struct('!BBHIIQBBHfI28s'); assert FMT.size==60

def packet(node,shot,outcome,flags=1):
    payload=FMT.pack(1,node,flags,42,shot,shot*42100000,outcome,0,7,.9999,1,b'\0'*28)
    return payload+struct.pack('!I',zlib.crc32(payload))

def decode(p):
    if len(p)!=64 or zlib.crc32(p[:60])!=struct.unpack('!I',p[60:])[0]: raise ValueError('CRC/length')
    v,node,flags,job,shot,ts,out,basis,reads,conf,cal,_=FMT.unpack(p[:60])
    if v!=1 or not 0<=node<N or not 0<=shot<SHOTS or not 0<=out<4 or job!=42 or basis!=0 or cal!=1 or flags not in (0,1): raise ValueError('metadata')
    return node,shot,out,flags

def collect(packets):
    hist=[[0]*4 for _ in range(N)]; seen=set(); bad=dup=reject=0
    for p in packets:
        try: n,s,o,f=decode(p)
        except ValueError: bad+=1;continue
        if (n,s) in seen: dup+=1;continue
        seen.add((n,s))
        if f: hist[n][o]+=1
        else: reject+=1
    return hist,seen,bad,dup,reject

def run():
    rng=random.Random(SEED); probs=[math.sin((.1+i*(math.pi-.2)/(N-1))/2)**2 for i in range(N)]
    records=[packet(i,s,3 if rng.random()<probs[i] else 0) for s in range(SHOTS) for i in range(N)]
    rng.shuffle(records); t=time.perf_counter(); hist,seen,bad,dup,reject=collect(records); elapsed=time.perf_counter()-t
    assert len(seen)==N*SHOTS and bad==dup==reject==0
    assert all(sum(x)==SHOTS for x in hist)
    damaged=bytearray(records[0]);damaged[8]^=1
    h,s,b,d,r=collect(records[1:]+[bytes(damaged),records[1]])
    assert b==1 and d==1 and len(s)==N*SHOTS-1
    assert collect([packet(0,0,0,0)])[4]==1
    assert collect([packet(0,0,0,0)])[0][0]==[0]*4
    assert len(records[0])==64
    assert collect(list(reversed(records)))[0]==hist
    wire_bytes=130; rate=1e9; burst=N*wire_bytes*8/rate
    rates=[dict(cycle_us=us,packets_s=N/(us*1e-6),wire_mbps=N*wire_bytes*8/(us*1e-6)/1e6,utilization=N*wire_bytes*8/(us*1e-6)/rate) for us in (42100,1000,100,50,10)]
    mae=sum(abs(h[3]/SHOTS-p) for h,p in zip(hist,probs))/N
    result=dict(nodes=N,shots=N*SHOTS,mean_abs_probability_error=mae,synthetic_parser_packets_s=len(records)/elapsed,burst_us=burst*1e6,min_cycle_us=burst*1e6,rates=rates,tests=7,mean_observable=sum(1-2*h[3]/SHOTS for h in hist)/N,exact_mean_observable=sum(1-2*p for p in probs)/N)
    print(json.dumps(result,indent=2));return result
if __name__=='__main__':run()
