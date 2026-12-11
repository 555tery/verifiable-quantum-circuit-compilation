"""Exact reachable-state rewriting for adaptive monomial circuits.
Conservative abstract bitplanes: known wires are deterministic on all basis
inputs and all measurement outcomes. Unknown wires are never used as proof.
"""
import argparse, hashlib, json, re
from collections import Counter
from decimal import Decimal,localcontext
from fractions import Fraction
from pathlib import Path
import numpy as np
import kickmix as km

def pack(v):return int.from_bytes(np.packbits(v,bitorder='little').tobytes(),'little')
def fmt(a):
    with localcontext() as ctx:
        ctx.prec=200
        v=format(Decimal(a.numerator)/Decimal(a.denominator),'f')
        assert Fraction(v)==a
        return v if '.' in v else v+'.0'
def rewrite(lines,q,inputs):
    # All 2^22 assignments, rather than a verifier sample.
    n=1<<len(inputs);mask=(1<<n)-1;x=np.arange(n,dtype=np.uint32)
    w=[0]*q
    for j,k in enumerate(inputs):w[k]=pack((x>>j)&1)
    out=[];counts=Counter();parities={}
    label=max([int(z) for line in lines for z in re.findall(r'\bb(\d+)\b',line)]+[-1])+1
    depth=0
    def emit(s):out.append(s)
    def val(k):return w[k]
    def AND(a,b):
        if a==0 or b==0:return 0
        if a is None or b is None:return None
        return a&b
    def XOR(a,b):return None if a is None or b is None else a^b
    def update(t,v,conditional):
        if not conditional and not depth:w[t]=v
        elif w[t] is None or v!=w[t]:w[t]=None
    def change(t,v,conditional):update(t,XOR(w[t],v),conditional)
    def line_for(op,qs,cond=''):return op+' '+' '.join('q'+str(k) for k in qs)+cond
    for raw in lines:
        s=raw.split('#',1)[0].strip()
        if not s:emit(raw);continue
        tok=s.split();op=tok[0]
        if op in ('APPEND_TO_REGISTER','REGISTER','INFO_TAG'):emit(raw);continue
        cond=''
        if 'if' in tok:
            j=tok.index('if');assert len(tok)==j+2 and re.fullmatch(r'b\d+',tok[j+1]),s
            cond=' if '+tok[j+1];tok=tok[:j]
        qs=[int(t[1:]) for t in tok[1:] if re.fullmatch(r'q\d+',t)]
        if op=='PUSH_CONDITION':
            depth+=1;emit(raw);continue
        if op=='POP_CONDITION':
            assert depth>0;depth-=1;emit(raw);continue
        if op=='BIT_INVERT':emit(raw);continue
        if op in ('X','CX','CCX','SWAP','CSWAP'):
            assert len(qs)=={'X':1,'CX':2,'CCX':3,'SWAP':2,'CSWAP':3}[op]
            if op=='X':change(qs[0],mask,cond)
            elif op=='CX':change(qs[1],w[qs[0]],cond)
            elif op=='CCX':
                a,b,t=qs;v=AND(w[a],w[b])
                if v==0:counts['zero_product_ccx']+=1;continue
                if v is not None and (v==w[a] or v==w[b]):
                    k=a if v==w[a] else b;emit(line_for('CX',[k,t],cond))
                    change(t,v,cond);counts['implied_control_ccx']+=1;continue
                if v is not None:
                    # Reachable-state affine substitution: product is an
                    # existing wire or its complement, excluding target.
                    k=next((k for k,u in enumerate(w) if k!=t and u is not None and (u==v or u==(mask^v))),None)
                    if k is not None:
                        if w[k]!=v:emit(line_for('X',[t],cond))
                        emit(line_for('CX',[k,t],cond))
                        change(t,v,cond);counts['affine_product_ccx']+=1;continue
                if not cond and not depth and v is not None and w[t]==v and t not in inputs:
                    # Reuse INV-016/031 measurement-erasure identity. Fresh
                    # outcome is immediately corrected, for either branch.
                    emit(f'HMR q{t} b{label}');emit(f'CZ q{a} q{b} if b{label}')
                    label+=1;w[t]=0;counts['exact_measurement_erasure']+=1;continue
                change(t,v,cond)
            elif op=='SWAP':
                a,b=qs;u,v=w[a],w[b];update(a,v,cond);update(b,u,cond)
            else:
                k,a,b=qs;v=AND(w[k],XOR(w[a],w[b]))
                if v==0:counts['zero_cswap']+=1;continue
                change(a,v,cond);change(b,v,cond)
            emit(raw);continue
        if op in ('HMR','R'):
            assert len(qs)==1
            update(qs[0],0,cond);emit(raw);continue
        if op=='Z_POW':
            assert len(qs)==1 and len(tok)==3
            a=Fraction(tok[2]);v=w[qs[0]]
            if not cond and not depth and v is not None:
                if v==0:counts['zero_phase']+=1;continue
                key=hashlib.sha256(v.to_bytes((n+7)//8,'little')).digest()
                if key in parities:
                    j,oldv,angle,k=parities[key];assert oldv==v
                    angle=(angle+a)%2
                    out[j]=f'Z_POW q{k} {fmt(angle)}' if angle else ''
                    parities[key]=(j,v,angle,k);counts['equal_parity_phase_merge']+=1;continue
                parities[key]=(len(out),v,a,qs[0])
            emit(raw);continue
        if op in ('NEG','Z','S','S_DAG','T','T_DAG','CZ','CCZ'):
            if op=='CCZ' and len(qs)==3:
                a,b,t=qs;v=AND(AND(w[a],w[b]),w[t])
                if v==0:counts['zero_ccz']+=1;continue
                pairs=[(a,b),(a,t),(b,t)]
                pair=next((p for p in pairs if v is not None and AND(w[p[0]],w[p[1]])==v),None)
                if pair:
                    emit(line_for('CZ',pair,cond));counts['implied_control_ccz']+=1;continue
            emit(raw);continue
        # Fail closed rather than treating an unsupported gate as diagonal.
        raise ValueError('unsupported KMX operation: '+s[:200])
    assert depth==0
    return [s for s in out if s],dict(counts),sum(v is not None for v in w)

def test():
    # Macro-level exact reachable checks, including conservative unknowns.
    lines=['CCX q0 q1 q2','CX q2 q3','CCX q0 q1 q2',
           'CCX q0 q3 q4','CCX q2 q1 q4','Z_POW q3 0.125',
           'Z_POW q3 0.125','HMR q4 b0','X q4 if b0','CCX q4 q1 q5']
    out,c,_=rewrite(lines,6,[0,1])
    assert c=={'affine_product_ccx':1,'implied_control_ccx':1,'zero_product_ccx':1,'equal_parity_phase_merge':1},c
    assert 'CCX q4 q1 q5' in out
    assert 'Z_POW q3 0.25' in out
    return c

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    baseline=km.Circuit.from_file(a.baseline,format='kmb')
    baseline.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=(out/'baseline.kmx').read_text().splitlines()
    inputs=[int(m.group(1)) for s in lines if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    print(json.dumps(dict(instruction_census=dict(Counter(s.split()[0] for s in lines if s.strip() and not s.lstrip().startswith('#'))))),flush=True)
    new,counts,known=rewrite(lines,baseline.num_qubits,inputs)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    c=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx')
    c.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(c):
        s=c.operation_statistics()
        return dict(Q=c.num_qubits,ops=len(c),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(mode='reachable_frontier_rewrite',unit_test=test(),rewrites=counts,
       baseline=stats(baseline),candidate=stats(c),known_final_wires=known,
       all_basis_inputs=1<<22,baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),
       candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'rewrite.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
