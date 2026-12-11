"""INV-067: exact affine collapse of two nonlinear reversible gates.

No upstream code imported. Works on arbitrary data states, not just reachable
inputs. Each replacement preserves every computational basis permutation and
has no phase. Only X/CX/SWAP/CCX/CSWAP windows with a common predicate.
"""
import argparse,hashlib,json,re
from collections import Counter
from pathlib import Path
import kickmix as km
QRE=re.compile(r'\bq(\d+)\b')
LINEAR={'X','CX','SWAP'}
NONLINEAR={'CCX','CSWAP'}
def parse(line):
    s=line.split('#',1)[0].split()
    if not s or s[0] not in LINEAR|NONLINEAR:return None
    cond=''
    if 'if' in s:
        i=s.index('if');assert len(s)==i+2
        cond=' if '+s[i+1];s=s[:i]
    qs=tuple(int(q[1:]) for q in s[1:])
    assert len(qs)=={'X':1,'CX':2,'SWAP':2,'CCX':3,'CSWAP':3}[s[0]]
    return s[0],qs,cond
def mul(a,b):
    v=set()
    for x in a:
        for y in b:
            z=x|y
            if z in v:v.remove(z)
            else:v.add(z)
    return v
def symbolic(ops,qs):
    w={q:{1<<i} for i,q in enumerate(qs)}
    for op,a,_ in ops:
        if op=='X':w[a[0]]^={0}
        elif op=='CX':w[a[1]]^=w[a[0]]
        elif op=='SWAP':w[a[0]],w[a[1]]=w[a[1]],w[a[0]]
        elif op=='CCX':w[a[2]]^=mul(w[a[0]],w[a[1]])
        elif op=='CSWAP':
            v=mul(w[a[0]],w[a[1]]^w[a[2]])
            w[a[1]]^=v;w[a[2]]^=v
        else:raise ValueError(op)
    return w
def affine_synth(w,qs,cond):
    if any(v.bit_count()>1 for f in w.values() for v in f):return None
    n=len(qs);rows=[sum(v for v in w[q] if v) for q in qs]
    undo=[]
    for j in range(n):
        k=next((k for k in range(j,n) if rows[k]>>j&1),None)
        assert k is not None,'noninvertible affine map'
        if k!=j:
            rows[j],rows[k]=rows[k],rows[j];undo.append(('SWAP',(qs[j],qs[k]),cond))
        for i in range(n):
            if i!=j and rows[i]>>j&1:
                rows[i]^=rows[j];undo.append(('CX',(qs[j],qs[i]),cond))
    assert rows==[1<<i for i in range(n)]
    out=list(reversed(undo))+[('X',(q,),cond) for q in qs if 0 in w[q]]
    assert symbolic(out,qs)==w
    return [' '.join([op]+['q'+str(q) for q in a])+cond for op,a,cond in out]

def collapse(lines,max_span=96):
    counts=Counter();out=list(lines);i=0
    while i<len(out):
        first=parse(out[i])
        if first is None or first[0] not in NONLINEAR:i+=1;continue
        ops=[first];j=i+1;changed=False
        while j<len(out) and j-i<=max_span:
            v=parse(out[j])
            if v is None or v[2]!=first[2]:break
            ops.append(v)
            if v[0] in NONLINEAR:
                counts['pairs_examined']+=1
                qs=sorted(set(q for _,a,_ in ops for q in a))
                w=symbolic(ops,qs)
                rep=affine_synth(w,qs,first[2])
                if rep is not None:
                    counts['pairs_collapsed']+=1
                    counts['toffoli_like_removed']+=2
                    counts['old_ops']+=len(ops);counts['new_ops']+=len(rep)
                    out[i:j+1]=rep
                    i=max(0,i-max_span);changed=True
                    break
                j=-1;break
            j+=1
        if not changed:i+=1
        # After replacement, rescan. Each such event decreases nonlinear count.
    return out,dict(counts)

def test():
    # Negative-control pair: AB XOR (NOT A)B = B.
    lines=['CCX q0 q1 q2','X q0','CCX q0 q1 q2','X q0']
    out,c=collapse(lines)
    assert c['pairs_collapsed']==1
    assert symbolic([parse(s) for s in lines],[0,1,2])==symbolic([parse(s) for s in out],[0,1,2])
    # Permutation conjugation and controlled swap cancellation.
    for lines in (['CCX q0 q1 q2','SWAP q0 q3','CCX q3 q1 q2'],
                  ['CSWAP q0 q1 q2','X q3','CSWAP q0 q1 q2'],
                  ['CCX q0 q1 q2 if b1','X q0 if b1','CCX q0 q1 q2 if b1']):
        out,c=collapse(lines);assert c['pairs_collapsed']==1
        qs=sorted(set(q for s in lines for q in parse(s)[1]))
        assert symbolic([parse(s) for s in lines],qs)==symbolic([parse(s) for s in out],qs)
    # Distinct predicates or intervening phase are barriers.
    for lines in (['CCX q0 q1 q2','Z q2','CCX q0 q1 q2'],
                  ['CCX q0 q1 q2 if b0','CCX q0 q1 q2 if b1']):
        assert collapse(lines)[0]==lines
    return 6

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');p.add_argument('--span',type=int,default=96);a=p.parse_args()
    checks=test();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    b=km.Circuit.from_file(a.baseline,format='kmb')
    b.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=(out/'baseline.kmx').read_text().splitlines()
    new,counts=collapse(lines,a.span)
    (out/'invsqrt.kmx').write_text('\n'.join(new)+'\n')
    c=km.Circuit.from_file(str(out/'invsqrt.kmx'),format='kmx')
    c.to_file(str(out/'invsqrt.kmb'),format='kmb')
    def stats(x):
        s=x.operation_statistics()
        return dict(Q=x.num_qubits,ops=len(x),static_toffoli=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
    receipt=dict(mode='affine_pair_collapse',unit_tests=checks,counts=counts,span=a.span,
       baseline=stats(b),candidate=stats(c),
       baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),
       candidate_sha256=hashlib.sha256((out/'invsqrt.kmb').read_bytes()).hexdigest())
    (out/'collapse.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt),flush=True)
if __name__=='__main__':main()
