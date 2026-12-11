"""INV-078: signed residue representatives minimizing low-weight literal count.
Cost is a compressor-input proxy, NOT a Toffoli count.
"""
from frontier_carry_normalize import normalize,old,eval_literal
from itertools import product
import random,json
from pathlib import Path

def rep(form):
    c,coeff=form
    # state: constant residue accumulated by choosing complementary parities.
    # For L in {0,1}, a L = (-a)(1-L)+a (mod 8).
    # coefficient 4 is free at bit 2; constants are free at synthesis.
    dp={c:(0,0,())}
    for s,a in sorted(coeff.items()):
        nxt={}
        for residue,(cost,total,rows) in dp.items():
            for sign in (0,1):
                b=(-a if sign else a)%8
                r=(residue+(a if sign else 0))%8
                cand=(cost+(b&3).bit_count(),total+b.bit_count(),rows+((s,b,sign),))
                if r not in nxt or cand<nxt[r]:nxt[r]=cand
        dp=nxt
    # Prefer a simple constant residue when paid/total literals tie.
    r,(cost,total,rows)=min(dp.items(),key=lambda z:(z[1][:2],z[0].bit_count(),z[0]))
    return r,rows,cost,total

def value(result,x):
    r,rows,_,_=result
    return (r+sum(b*(eval_literal(s,x)^sign) for s,b,sign in rows))%8

def main():
    rng=random.Random(78078);cases=0;counts=dict(instances=0,improved_low=0,original_low=0,canonical_low=0,signed_low=0,canonical_total=0,signed_total=0)
    for n in range(2,9):
        supports=[()] + [(i,) for i in range(n)]+[(i,j) for i in range(n) for j in range(i+1,n)]
        for trial in range(200):
            cols={w:[(rng.choice(supports),rng.randrange(2)) for _ in range(rng.randrange(1,20))] for w in (1,2)}
            f=normalize(cols);r=rep(f);a=sum((v&3).bit_count() for v in f[1].values())
            b=r[2];assert b<=a
            for x in range(1<<n):
                assert old(cols,x)==value(r,x)
                cases+=1
            counts['instances']+=1;counts['improved_low']+=b<a
            counts['original_low']+=sum(bool(s) for items in cols.values() for s,k in items)
            counts['canonical_low']+=a;counts['signed_low']+=b
            counts['canonical_total']+=sum(v.bit_count() for v in f[1].values())
            counts['signed_total']+=r[3]
    counts['cases']=cases
    Path('carry-signed.json').write_text(json.dumps(counts,indent=2))
    print(json.dumps(counts),flush=True)
if __name__=='__main__':main()
