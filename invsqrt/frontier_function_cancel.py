"""INV-082: exact reachable-function cancellation across nonlinear operations.
Pair CCX target toggles if their controls' product agrees on all inputs and
outcome symbols, with no intervening observation of the target. Coalesce
unconditional equal-function phase rotations on arbitrary distant wires.
"""
import argparse,hashlib,json,re
from collections import Counter
from fractions import Fraction
from pathlib import Path
import kickmix as km
from frontier_lending import inspect,terms
from frontier_nonlinear_lending import mul
from frontier_pack import refs,opcode
from frontier_predicate import fmt

def analyze(lines,q,inputs,limit):
    pending={};phase={};remove=set();replace={};counts=Counter()
    def observer(j,w,d):
        if j==len(lines):return
        s=lines[j];tok=s.split('#',1)[0].split()
        if not tok:return
        op=tok[0];a=refs(s);uncond='if' not in tok and d==0
        # Track the exact original path. A cancelled pair leaves every
        # other wire unchanged and its target restored at the second end.
        # Overlap with other pairs is forbidden (greedy disjoint intervals).
        if op=='CCX' and uncond and len(a)==3:
            u,v,t=a
            if w[u] is not None and w[v] is not None:
                f=mul(terms(w[u]),terms(w[v]))
                counts['products_examined']+=1
                if t in pending:
                    i,g=pending[t]
                    if j-i<=limit and f==g:
                        remove.update((i,j));counts['ccx_pairs']+=1
                        counts['max_pair_span']=max(counts['max_pair_span'],j-i)
                        pending.clear()
                        return
                # Only one pending target is necessary for the nonoverlap
                # proof; keep others until a pair is accepted.
                pending[t]=(j,f)
        # A target-only XOR is independent of its own old value except
        # for the XOR; all other accesses invalidate pending cancellations.
        writeonly=a[-1] if op in ('CX','CCX') and len(set(a))==len(a) else a[0] if op=='X' and len(a)==1 else None
        if op in ('PUSH_CONDITION','POP_CONDITION','REGISTER','APPEND_TO_REGISTER','INFO_TAG'):
            pending.clear()
        else:
            for k in a:
                if k!=writeonly:pending.pop(k,None)
        for k in list(pending):
            if j-pending[k][0]>limit:del pending[k]
        # Phase rewrites are analyzed after CCX cancellations separately.
    inspect(lines,q,inputs,observer)
    new=[s for j,s in enumerate(lines) if j not in remove]
    def phaseobs(j,w,d):
        if j==len(new) or d:return
        s=new[j];tok=s.split('#',1)[0].split()
        if not tok or tok[0]!='Z_POW' or 'if' in tok:return
        a=refs(s)
        if len(a)!=1 or w[a[0]] is None:return
        angle=Fraction(tok[2])
        if angle%Fraction(1,4)==0:return
        f=terms(w[a[0]])
        counts['phase_functions_examined']+=1
        # Dict equality includes every measurement-symbol coefficient;
        # hash only indexes candidates, never authorizes equality.
        key=tuple(sorted((k,hash(v)) for k,v in f.items()))
        bucket=phase.setdefault(key,[])
        prev=next((x for x in bucket if x[1]==f),None)
        if prev is None:bucket.append((j,f,angle));return
        i,g,b=prev;bucket.remove(prev)
        val=(angle+b)%2
        old=new[i].split('#',1)[0].split();old[2]=fmt(val)
        replace[i]=' '.join(old) if val else ''
        replace[j]=''
        bucket.append((i,g,val))
        counts['phase_merges']+=1
    inspect(new,q,inputs,phaseobs)
    return [replace.get(j,s) for j,s in enumerate(new) if replace.get(j,s)],dict(counts)

def tests():
    # The controls exchange values in a nonlinear operation on a different
    # wire; their product stays the same. Target is never observed.
    a=['CCX q0 q1 q2','CCX q0 q1 q3','X q4','CCX q1 q0 q2']
    b,c=analyze(a,5,[0,1],128);assert c.get('ccx_pairs')==1 and len(b)==2,(b,c)
    a=['CCX q0 q1 q2','CX q2 q3','CCX q0 q1 q2']
    b,c=analyze(a,4,[0,1],128);assert b==a,(b,c)
    a=['CCX q0 q1 q2','X q0','CCX q0 q1 q2']
    b,c=analyze(a,3,[0,1],128);assert b==a,(b,c)
    a=['CX q0 q2','Z_POW q0 0.125','CCX q0 q1 q3','Z_POW q2 0.125']
    b,c=analyze(a,4,[0,1],128);assert c.get('phase_merges')==1 and 'Z_POW q0 0.25' in b,(b,c)
    # Different measurement branches are represented symbolically.
    a=['HMR q2 b0','X q0 if b0','Z_POW q0 0.125','X q0 if b0','Z_POW q0 0.125']
    b,c=analyze(a,3,[0,1],128);assert b==a,(b,c)
    return 5

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--limit',type=int,default=128);a=p.parse_args()
    checks=tests();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    ls=[s for s in (out/'baseline.kmx').read_text().splitlines() if s]
    inputs=[int(m.group(1)) for s in ls if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    assert len(inputs)==22 and len(set(inputs))==22
    new,c=analyze(ls,b.num_qubits,inputs,a.limit)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    k=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx');k.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(limit=a.limit,unit_tests=checks,counts=c,baseline=stats(b),candidate=stats(k),candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'function-cancel.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
