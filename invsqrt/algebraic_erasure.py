"""INV-015: algebraic, universally corrected measurement erasure.

Certify at the actual gate boundary that target = product of controls on
every 22-bit basis input, including outside the valid benchmark interval.
Replace the clearing CCX by HMR and conditional CZ, preserving phase for
both measurement outcomes. No seed dependence, no changed rotations.
"""
from arithmetic_phase import build, certificate
from prefix_circuit import W,U
from decimal import Decimal,localcontext
import argparse,hashlib,json
import numpy as np

def certify(c):
    size=1<<W
    mask=(1<<size)-1
    x=np.arange(size,dtype=np.uint32)
    def pack(a):
        return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
    q=c.summary()['qubits']
    init=[pack((x>>i)&1) for i in range(W)]+[0]*(q-W)
    wires=init.copy()
    selected=[]
    for i,(op,*a) in enumerate(c.ops):
        if op=='X':wires[a[0]]^=mask
        elif op=='CX':wires[a[1]]^=wires[a[0]]
        elif op=='CCX':
            j,k,t=a
            prod=wires[j]&wires[k]
            if t>=W and wires[t]==prod:
                # For every input t=j*k; HMR adds m*t/2 and
                # conditional CZ adds m*j*k/2. Their sum is 0 mod 1.
                selected.append(i)
                wires[t]=0
            else:wires[t]^=prod
        elif op=='Z_POW':pass
        else:raise ValueError(op)
    assert wires==init
    assert selected
    return selected,size

def save(c,selected,path):
    chosen=set(selected)
    with open(path,'w') as f,localcontext() as ctx:
        ctx.prec=85
        for i in range(W):f.write(f'APPEND_TO_REGISTER q{i} r0\n')
        f.write('REGISTER r0 "x"\n')
        for i,(op,*a) in enumerate(c.ops):
            if i in chosen:
                assert op=='CCX'
                j,k,t=a
                f.write(f'HMR q{t} b0\nCZ q{j} q{k} if b0\n')
            elif op=='Z_POW':
                angle=format(Decimal(2*a[1])/Decimal(U),'f')
                if '.' not in angle:angle+='.0'
                f.write(f'Z_POW q{a[0]} {angle}\n')
            else:f.write(op+' '+' '.join(f'q{j}' for j in a)+'\n')

def test_identity():
    for a in range(2):
        for b in range(2):
            t=a*b
            for m in range(2):
                assert (m*t+m*a*b)%2==0
                assert (t^(a*b))==0

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='algebraic.kmx')
    p.add_argument('--receipt',default='algebraic-receipt.json')
    args=p.parse_args()
    test_identity()
    c=build();cert=certificate(c);selected,size=certify(c)
    save(c,selected,args.out)
    q=c.summary()['qubits'];old=c.summary()['CCX']
    stats=dict(**cert,all_basis_inputs=size,all_measurement_branches_certified=True,
        old_CCX=old,new_CCX=old-len(selected),removed_CCX=len(selected),
        qubits=q,score_reduction_exact=q*len(selected),measurement_count=len(selected),
        source_candidate='INV-014',sha256=hashlib.sha256(open(args.out,'rb').read()).hexdigest())
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
