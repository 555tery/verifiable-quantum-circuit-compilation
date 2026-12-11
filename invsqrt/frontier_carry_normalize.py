"""INV-076: arithmetic carry-column canonicalization, independent macro test.
For the bit-2 carry, normalize affine literals modulo 8 before synthesis.
No modification of upstream archives or verification checks.
"""
from collections import Counter
from itertools import product
import argparse,hashlib,json,random
from pathlib import Path
import ast

def normalize(columns):
    # Literal is (sorted support tuple, affine constant). A complemented
    # literal at weight w equals w - w*literal modulo 8.
    coeff=Counter();constant=0
    for weight,items in columns.items():
        for support,k in items:
            s=tuple(sorted(support))
            assert len(s)==len(set(s)) and k in (0,1)
            if not s:constant+=weight*k
            else:
                coeff[s]+=(-weight if k else weight)
                constant+=weight*k
    return constant%8,{s:v%8 for s,v in coeff.items() if v%8}

def eval_literal(s,x):
    return sum(x>>k&1 for k in s)%2

def old(columns,x):
    return sum(w*(eval_literal(s,x)^k) for w,items in columns.items() for s,k in items)%8

def new(form,x):
    c,coeff=form
    return (c+sum(v*eval_literal(s,x) for s,v in coeff.items()))%8

def tests():
    rng=random.Random(76076);cases=0;improved=0;orig=0;digits=0
    for n in range(2,9):
        supports=[()] + [(i,) for i in range(n)]+[(i,j) for i in range(n) for j in range(i+1,n)]
        for trial in range(200):
            cols={w:[(rng.choice(supports),rng.randrange(2)) for _ in range(rng.randrange(1,20))] for w in (1,2)}
            f=normalize(cols)
            for x in range(1<<n):
                assert old(cols,x)==new(f,x)
                cases+=1
            a=sum(len(v) for v in cols.values())
            b=sum(v.bit_count() for v in f[1].values())+f[0].bit_count()
            orig+=a;digits+=b;improved+=b<a
    return dict(cases=cases,random_instances=1400,fewer_binary_weight_literals=improved,original_literals=orig,normalized_digits=digits)

def audit(root):
    # Read the pinned archive, never execute. Inventory wrapper and carry
    # call sites with source spans; useful for locating the actual active
    # implementation rather than patching an inactive duplicate.
    out=[]
    for p in sorted(root.rglob('*.py')):
        if p.stat().st_size>1000000:continue
        rel=str(p.relative_to(root));s=p.read_text(errors='replace')
        try:a=ast.parse(s)
        except SyntaxError:continue
        calls=[]
        for node in ast.walk(a):
            if isinstance(node,ast.Call):
                f=node.func
                name=f.id if isinstance(f,ast.Name) else f.attr if isinstance(f,ast.Attribute) else ''
                if name=='_fc2_parity_carry':
                    calls.append(dict(line=node.lineno,source=ast.get_source_segment(s,node)))
        if calls or rel=='build.py':
            rec=dict(path=rel,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),calls=calls)
            if rel=='build.py':rec['source']=s
            out.append(rec)
            print(json.dumps(rec),flush=True)
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',default='frontier-input/source/isr_source');a=p.parse_args()
    res=dict(tests=tests(),source_audit=audit(Path(a.root)))
    Path('carry-normalize.json').write_text(json.dumps(res,indent=2))
    print(json.dumps(res['tests']),flush=True)
if __name__=='__main__':main()
