"""R65 interface: synthetic photon detection -> bit -> CRC packet -> CPU.
MODEL ONLY. No optical hardware, calibration, actual FPGA or network timing.
The initial nuclear labels are balanced calibration states, not quantum copies.
"""
import json, math, struct, zlib
import numpy as np
from scipy.stats import poisson

FMT=struct.Struct('!BBHIIQBBHfI28s')

def simulate(ms,n,q,shots=2000):
    rng=np.random.default_rng(20261208+int(ms*1000)); N=50*shots
    nodes=np.repeat(np.arange(50),shots); shot=np.tile(np.arange(shots),50)
    labels=shot%4; initial=np.stack([labels//2,labels%2],axis=1).astype(bool)
    state=initial.copy(); observed=np.zeros((N,2),int)
    bright,dark=4*ms,.05*ms
    threshold=math.ceil((bright-dark)/math.log(bright/dark))
    counts=np.arange(120); p=float(.5+.25*np.abs(poisson.pmf(counts,bright)-poisson.pmf(counts,dark)).sum()*.98*.998)
    raw_example=[]
    for bit in range(2):
        votes=np.zeros(N,int)
        for k in range(n):
            charge=state[:,bit]^(rng.random(N)<.001)^(rng.random(N)<.01)
            photons=rng.poisson(np.where(charge,bright,dark)); votes+=photons>=threshold
            raw_example.append(dict(bit=bit,interrogation=k+1,photons=int(photons[0])))
            if k+1<n: state[:,bit]^=rng.random(N)<q
            if bit==0: state[:,1]^=rng.random(N)<q/10
        observed[:,bit]=votes>n//2
    decoded=2*observed[:,0]+observed[:,1]; matrix=np.zeros((4,4),int); np.add.at(matrix,(labels,decoded),1)
    a,b=np.array([1.]),np.array([0.])
    for k in range(n):
        A=np.r_[a*p,0]+np.r_[0,a*(1-p)]; B=np.r_[b*(1-p),0]+np.r_[0,b*p]
        a,b=(1-q)*A+q*B,q*A+(1-q)*B
    f=float((A+B)[:n//2+1].sum()); s=(1+(1-2*q/10)**n)/2; f2=s*f+(1-s)*(1-f)
    flip=.001+.01-2*.001*.01
    false_positive=float(poisson.sf(threshold-1,dark)); true_positive=float(poisson.sf(threshold-1,bright))
    emission=np.array([(1-flip)*false_positive+flip*true_positive,flip*false_positive+(1-flip)*true_positive])
    R=np.zeros((2,2))
    for original in range(2):
        a=np.zeros((2,1));a[original,0]=1
        for k in range(n):
            A=np.pad(a*(1-emission[:,None]),((0,0),(0,1)))+np.pad(a*emission[:,None],((0,0),(1,0)))
            a=(1-q)*A+q*A[::-1]
        R[original]=[A[:,:n//2+1].sum(),A[:,n//2+1:].sum()]
    R2=np.array([[s,1-s],[1-s,s]])@R
    joint=np.kron(R,R2); assert np.allclose(joint.sum(1),1)
    avg=float(np.trace(joint)/4); worst=float(np.diag(joint).min())
    cycle_ms=2*n*(ms+.1)+.027
    def packet(i):
        raw=FMT.pack(1,int(nodes[i]),1,65,int(shot[i]),int(shot[i]*cycle_ms*1e6),int(decoded[i]),0,n,0.,1,b'\0'*28)
        return raw+struct.pack('!I',zlib.crc32(raw))
    packets=[packet(i) for i in range(N)]; damaged=bytearray(packets[0]);damaged[12]^=1
    packets.append(bytes(damaged));packets.append(packets[0]);rng.shuffle(packets)
    hist=np.zeros((50,4),int);seen=set();bad=dup=0
    for rec in packets:
        if len(rec)!=64 or zlib.crc32(rec[:60])!=struct.unpack('!I',rec[60:])[0]: bad+=1;continue
        _,node,_,job,idx,_,out,basis,*_=FMT.unpack(rec[:60]);key=(node,job,idx,basis)
        if key in seen:dup+=1;continue
        seen.add(key);hist[node,out]+=1
    assert len(seen)==N and bad==dup==1 and np.all(hist.sum(1)==shots)
    assert matrix.sum()==N and np.all(matrix.sum(1)==N//4)
    return dict(probe_ms=ms,reads_per_bit=n,assumed_q=q,photon_means=[bright,dark],threshold_photons=threshold,analytical_single_interrogation_p=p,analytic_register_correct=f*f2,analytic_all50_correct=(f*f2)**50,asymmetric_response=joint.tolist(),asymmetric_average_correct=avg,asymmetric_worst_state_correct=worst,asymmetric_all50_balanced=avg**50,asymmetric_all50_worst_state=worst**50,emission_p_one_given_spin=emission.tolist(),samples=N,correct=int(np.trace(matrix)),observed_response_counts=matrix.tolist(),observed_readout_correct=float(np.trace(matrix)/N),partial_cycle_ms=cycle_ms,projected_shots_s=50/(cycle_ms/1000),projected_wire_Mbit_s=50/(cycle_ms/1000)*130*8/1e6,packets_accepted=len(seen),corrupt_rejected=bad,duplicate_rejected=dup,example_photon_stream=raw_example,example_packet_hex=packet(0).hex())

def search():
    results=[]
    for policy in ['fixed','time']:
        best=None; max_f=None; tested=0
        for ms in [.25,.5,.75,1.,1.25,1.5,2.,2.5,3.]:
            q=1e-6 if policy=='fixed' else -math.expm1(ms/.5*math.log1p(-1e-6))
            bright,dark=4*ms,.05*ms; threshold=math.ceil((bright-dark)/math.log(bright/dark))
            flip=.001+.01-2*.001*.01; fp=poisson.sf(threshold-1,dark); tp=poisson.sf(threshold-1,bright)
            em=np.array([(1-flip)*fp+flip*tp,flip*fp+(1-flip)*tp]);a=np.zeros((2,2,1));a[0,0,0]=a[1,1,0]=1
            for n in range(1,102):
                A=np.pad(a*(1-em[None,:,None]),((0,0),(0,0),(0,1)))+np.pad(a*em[None,:,None],((0,0),(0,0),(1,0)));a=(1-q)*A+q*A[:,::-1,:]
                if n%2:
                    R=np.stack([A[:,:,:n//2+1].sum((1,2)),A[:,:,n//2+1:].sum((1,2))],axis=1);s=(1+(1-2*q/10)**n)/2
                    J=np.kron(R,np.array([[s,1-s],[1-s,s]])@R);f=float(np.diag(J).min());cycle=2*n*(ms+.1)+.027
                    row=dict(probe_ms=ms,reads_per_bit=n,q=q,partial_cycle_ms=cycle,worst_state=f,all50_worst=f**50);tested+=1
                    if max_f is None or row['all50_worst']>max_f['all50_worst']:max_f=row
                    if f**50>=.999 and (best is None or cycle<best['partial_cycle_ms']):best=row
        results.append(dict(policy=policy,configurations=tested,fastest_feasible=best,best_accuracy=max_f))
    return results

if __name__=='__main__':
    print(json.dumps(dict(status='MODEL ONLY',scenarios=[simulate(.5,15,1e-6),simulate(1.,11,1e-6),simulate(1.,11,1-(1-1e-6)**2),simulate(.75,15,1e-6)],search=search(),note='Synthetic calibration, finite counts not evidence for ppm errors. Confidence field zero = unspecified; no FPGA or network timing measured.'),indent=2))
