"""50 independent 2-qubit nodes, classical central integration. MODEL ONLY.
Simulates fixed-length batches of distinct ideal Ry/CNOT tasks, with symmetric
classical bit readout error. No hardware, concurrency benchmark or quantum speedup.
"""
import numpy as np
from math import ceil, log

N=50
SHOTS=1000
SEED=20261208
PBIT=0.000004
CYCLE_S=.0421 # assumed subtotal; no queue or preparation overhead
PACKET_BYTES=64 # assumed per shot packet with metadata
LINK_BPS=1e9

def run():
    rng=np.random.default_rng(SEED)
    # Each task has distinct rotation; ideal output is 00 or 11.
    theta=np.linspace(.1,np.pi-.1,N)
    truth=np.sin(theta/2)**2
    bits=rng.random((N,SHOTS))<truth[:,None]
    errors=rng.random((N,SHOTS,2))<PBIT
    measured=np.logical_xor(bits[:,:,None],errors)
    symbols=2*measured[:,:,0]+measured[:,:,1]
    hist=np.stack([np.bincount(row,minlength=4) for row in symbols])
    # CPU keeps distributions separate, not majority vote over quantum shots.
    est=(hist[:,2]+hist[:,3])/SHOTS
    mae=np.abs(est-truth).mean()
    batch_s=SHOTS*CYCLE_S
    rate=N/CYCLE_S
    bps=rate*PACKET_BYTES*8
    # An intentionally missing node must remain missing, never imputed as valid.
    received={i:hist[i] for i in range(N) if i!=17}
    missing=set(range(N))-received.keys()
    assert hist.shape==(N,4)
    assert (hist.sum(axis=1)==SHOTS).all()
    assert len(set(theta))==N
    assert missing=={17}
    assert np.array_equal(sum(received.values()),hist.sum(axis=0)-hist[17])
    assert bps<LINK_BPS
    assert (1-PBIT)**(2*N)>.999
    # Readout only; independent bit errors. Full computation not implied.
    print(f'nodes={N},shots={N*SHOTS},mean_abs_probability_error={mae:.8f}')
    print(f'cycle_subtotal_s={CYCLE_S},batch_subtotal_s={batch_s},serial_subtotal_s={N*batch_s}')
    print(f'shot_packets_per_s={rate:.6f},payload_bps={bps:.6f},link_fraction={bps/LINK_BPS:.9f}')
    print(f'joint_readout_all50={(1-PBIT)**(2*N):.9f},missing_nodes={sorted(missing)}')
    print(f'first_node_hist={hist[0].tolist()},last_node_hist={hist[-1].tolist()}')
    print('7 assertions PASS')
    return hist

if __name__=='__main__': run()
