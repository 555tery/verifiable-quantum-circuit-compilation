"""INV-071 diagnostic: rank lower bounds on actual sampled branches.
Full affine rank on a finite sample proves no global affine relation at that cut.
Rank deficiency on a sample is NOT a proof of a relation.
"""
import argparse,json,re,random,hashlib
from collections import Counter
from pathlib import Path
import kickmix as km
from frontier_lending import pressure
from frontier_pack import refs,opcode

def rank(vs):
    basis={}
    for v in vs:
        while v:
            p=v.bit_length()-1
            if p not in basis:basis[p]=v;break
            v^=basis[p]
    return len(basis)

def sample(lines,q,inputs,need,shots,seed):
    rng=random.Random(seed);mask=(1<<shots)-1
    xs=[rng.randrange(1,3133453) for _ in range(shots)]
    w=[0]*q
    for j,k in enumerate(inputs):
        w[k]=sum(((x>>j)&1)<<i for i,x in enumerate(xs))
    bits={};stack=[];hist=Counter();groups=Counter();segments=[]
    for j,line in enumerate(lines):
        if need[j]==q:
            # affine rank of actual valid states, including all wire functions.
            # rank-1 accounts for the constant column.
            rr=rank([mask]+w)-1;hist[rr]+=1
            groups[(j//1000,rr)]+=1
            if not segments or segments[-1][1]!=j or segments[-1][2]!=rr:segments.append([j,j+1,rr])
            else:segments[-1][1]=j+1
        tok=line.split('#',1)[0].split()
        if not tok:continue
        op=tok[0];a=refs(line)
        if op in ('REGISTER','APPEND_TO_REGISTER','INFO_TAG','NEG','Z','CZ','CCZ','Z_POW','S','S_DAG','T','T_DAG'):continue
        cond=bits.get(tok[-1],0) if 'if' in tok else mask
        p=cond&(stack[-1] if stack else mask)
        if op=='PUSH_CONDITION':stack.append(p);continue
        if op=='POP_CONDITION':stack.pop();continue
        if op=='BIT_INVERT':
            b=next(t for t in tok[1:tok.index('if') if 'if' in tok else len(tok)] if re.fullmatch(r'b\d+',t))
            bits[b]=bits.get(b,0)^p
        elif op=='HMR':
            b=next(t for t in tok[1:] if re.fullmatch(r'b\d+',t))
            bits[b]=(bits.get(b,0)&(mask^p))|(rng.getrandbits(shots)&p);w[a[0]]&=mask^p
        elif op=='R':w[a[0]]&=mask^p
        elif op=='X':w[a[0]]^=p
        elif op=='CX':w[a[1]]^=p&w[a[0]]
        elif op=='CCX':w[a[2]]^=p&w[a[0]]&w[a[1]]
        elif op=='SWAP':
            u,v=a;z=p&(w[u]^w[v]);w[u]^=z;w[v]^=z
        elif op=='CSWAP':
            k,u,v=a;z=p&w[k]&(w[u]^w[v]);w[u]^=z;w[v]^=z
        else:raise ValueError(line)
    assert not stack
    for j,k in enumerate(inputs):assert w[k]==sum(((x>>j)&1)<<i for i,x in enumerate(xs))
    assert all(v==0 for k,v in enumerate(w) if k not in inputs)
    return dict(seed=seed,shots=shots,histogram=dict(hist),
        full_rank_cuts=hist[q],rank_by_thousand=[dict(block=b,rank=r,count=n) for (b,r),n in sorted(groups.items())],
        segment_count=len(segments),first_segments=segments[:40])
def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('out');a=p.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    assert rank([0,5,10,15])==2 and rank([1,2,4,8])==4
    b=km.Circuit.from_file(a.baseline,format='kmb');b.to_file(str(out/'baseline.kmx'),format='kmx')
    lines=[s for s in (out/'baseline.kmx').read_text().splitlines() if s]
    inputs=[int(m.group(1)) for s in lines if (m:=re.fullmatch(r'APPEND_TO_REGISTER q(\d+) r0',s.strip()))]
    z,d,need=pressure(lines,b.num_qubits,inputs)
    rs=[sample(lines,b.num_qubits,inputs,need,1024,seed) for seed in (7101,7102)]
    result=dict(mode='sample_affine_rank_lower_bound',baseline_sha256=hashlib.sha256(Path(a.baseline).read_bytes()).hexdigest(),peak_cuts=sum(v==b.num_qubits for v in need),replays=rs)
    print(json.dumps(result),flush=True);(out/'rank-profile.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
