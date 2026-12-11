"""INV-064: physical wire packing via certified zero and equal-function cuts.

All lifetime facts come from INV-063's conservative all-input, all-outcome
abstraction. The only extra data gates are free Clifford CX/SWAP.
"""
import argparse,hashlib,json,re
from collections import Counter
from pathlib import Path
import kickmix as km
from frontier_affine import rewrite

QRE=re.compile(r'\bq(\d+)\b')
def refs(line):return [int(m) for m in QRE.findall(line.split('#',1)[0])]
def opcode(line):
    s=line.split('#',1)[0].split()
    return s[0] if s else ''

def allocate(lines,trace,inputs,duplicate=False):
    # The input register is declared on canonical physical slots. Logical
    # input wires may move later; free SWAPs restore the register at the end.
    loc={k:i for i,k in enumerate(inputs)}
    peak=len(inputs);out=[];counts=Counter();depth=0
    scope_refs={};s=None;d=0
    for j,line in enumerate(lines):
        op=opcode(line)
        if op=='PUSH_CONDITION':
            if d==0:s=j;scope_refs[j]=set()
            d+=1
        if d:scope_refs[s].update(refs(line))
        if op=='POP_CONDITION':
            d-=1;assert d>=0
    assert d==0
    def fresh():
        nonlocal peak
        used=set(loc.values())
        p=next(k for k in range(len(used)+1) if k not in used)
        peak=max(peak,p+1);return p
    def materialize(k):
        if k not in loc:
            loc[k]=fresh();counts['zero_allocations']+=1
        elif sum(v==loc[k] for v in loc.values())>1:
            assert depth==0,'alias copy inside classical scope'
            old=loc[k];p=fresh()
            out.append(f'CX q{old} q{p}');loc[k]=p
            counts['alias_copies']+=1
    def release(zero):
        for k in list(loc):
            if zero>>k&1:
                del loc[k];counts['zero_releases']+=1
    def merge(groups):
        if not duplicate:return
        assert depth==0
        for g in groups:
            assert all(k in loc for k in g),(g,loc)
            phys=sorted(set(loc[k] for k in g))
            if len(phys)<2:continue
            base=phys[0]
            for p in phys[1:]:
                # |f>|f> -> |f>|0> on every branch, with no phase.
                out.append(f'CX q{base} q{p}')
                for k,v in list(loc.items()):
                    if v==p:loc[k]=base
                counts['alias_merges']+=1
    assert trace and trace[0][0]==0 and trace[-1][0]==len(lines)
    for (start,zero,groups,proof_depth),(end,*_) in zip(trace,trace[1:]):
        assert depth==proof_depth
        release(zero)
        if not depth:merge(groups)
        for j in range(start,end):
            line=lines[j];op=opcode(line)
            if not op:continue
            if op=='APPEND_TO_REGISTER':
                k=refs(line)[0];assert k in inputs
                # Metadata must refer to the INITIAL physical slots.
                out.append(QRE.sub(lambda m:'q'+str(inputs.index(int(m.group(1)))),line))
                continue
            if op in ('REGISTER','INFO_TAG'):
                assert not refs(line);out.append(line);continue
            if op=='PUSH_CONDITION':
                if depth==0:
                    # Split all nonzero aliases touched by the whole scope
                    # BEFORE entering it, so copy CX cannot become conditional.
                    for k in sorted(scope_refs[j]):
                        if k in loc:materialize(k)
                depth+=1;out.append(line);continue
            if op=='POP_CONDITION':
                depth-=1;assert depth>=0;out.append(line);continue
            qs=refs(line)
            for k in dict.fromkeys(qs):materialize(k)
            assert len(set(loc[k] for k in qs))==len(set(qs))
            out.append(QRE.sub(lambda m:'q'+str(loc[int(m.group(1))]),line.split('#',1)[0].rstrip()))
    assert not depth
    _,zero,groups,_=trace[-1];release(zero)
    for k in inputs:materialize(k)
    # The original x-register must be physically restored, not relabeled.
    for i,k in enumerate(inputs):
        p=loc[k]
        if p==i:continue
        out.append(f'SWAP q{i} q{p}')
        for v,j in list(loc.items()):
            if j==i:loc[v]=p
            elif j==p:loc[v]=i
        counts['final_swaps']+=1
    assert all(loc[k]==i for i,k in enumerate(inputs))
    assert max(loc.values(),default=-1)<peak
    return out,dict(counts),peak

def test():
    # Three disjoint copy/use/erase lifetimes; input indices deliberately
    # noncanonical. Include a conditional scope with two equal live copies.
    # No proof ever uses measured outcomes as fixed constants.
    lines=['CX q2 q3','CX q2 q4','HMR q5 b0',
           'PUSH_CONDITION if b0','CX q3 q0','CX q4 q0','POP_CONDITION',
           'CX q2 q4','CX q2 q3','SWAP q2 q1','SWAP q2 q1']
    trace=[]
    new,c,_=rewrite(lines,6,[2,0],False,trace)
    # Compare emitted data and phases for each input and forced outcome.
    def run(ops,x,inputs,q,m):
        w=[0]*q;phase=0;bits={};stack=[]
        for i,k in enumerate(inputs):w[k]=(x>>i)&1
        for line in ops:
            tok=line.split();op=tok[0];qs=refs(line)
            cond=bits.get(tok[-1],0) if 'if' in tok else 1
            if op=='PUSH_CONDITION':stack.append(cond and all(stack));continue
            if op=='POP_CONDITION':stack.pop();continue
            if not cond or not all(stack):continue
            if op=='CX':w[qs[1]]^=w[qs[0]]
            elif op=='CCX':w[qs[2]]^=w[qs[0]]&w[qs[1]]
            elif op=='X':w[qs[0]]^=1
            elif op=='SWAP':a,b=qs;w[a],w[b]=w[b],w[a]
            elif op=='HMR':bits[tok[2]]=m;phase^=m*w[qs[0]];w[qs[0]]=0
            elif op=='CZ':phase^=w[qs[0]]&w[qs[1]]
            else:raise ValueError(line)
        return sum(w[k]<<i for i,k in enumerate(inputs)),phase,all(w[i]==0 for i in range(q) if i not in inputs)
    tests=0;stats={}
    for mode in (False,True):
        packed,cnt,peak=allocate(new,trace,[2,0],mode)
        for x in range(4):
            for m in range(2):
                assert run(lines,x,[2,0],6,m)==run(packed,x,[0,1],peak,m)
                tests+=1
        stats[str(mode)]=dict(Q=peak,counts=cnt)
    return dict(cases=tests,stats=stats)

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--duplicate',action='store_true');a=p.parse_args()
    checks=test();print(json.dumps(dict(unit_test=checks)),flush=True)
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    baseline=km.Circuit.from_file(a.baseline,format='kmb')
    baseline.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=(out/'baseline.kmx').read_text().splitlines()
    inputs=[int(m.group(1)) for s in lines if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    trace=[]
    new,rewrites,known=rewrite(lines,baseline.num_qubits,inputs,True,trace)
    packed,counts,peak=allocate(new,trace,inputs,a.duplicate)
    (out/'invsqrt.kmx').write_text('\n'.join(packed)+'\n')
    c=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx')
    assert c.num_qubits==peak
    c.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(c):
        s=c.operation_statistics()
        return dict(Q=c.num_qubits,ops=len(c),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(mode='duplicate' if a.duplicate else 'zero',unit_test=checks,rewrites=rewrites,packing=counts,
       baseline=stats(baseline),candidate=stats(c),all_basis_inputs=1<<22,known_final_wires=known,
       proved_cuts=len(trace),max_known_nonzero_alias_group=max((len(g) for _,_,gs,_ in trace for g in gs),default=1),
       baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),
       candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'packing.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
