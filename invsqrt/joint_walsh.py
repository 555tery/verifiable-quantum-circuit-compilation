"""INV-011: joint dyadic partition and Walsh phase synthesis.
Use exact certificates for every alternative; optimize measured-resource proxy.
"""
from lowqubit_walsh import *

def optimize(F,max_m=18):
    initial=plan(F,4,95)
    base={(a,m):(a,m,centered_terms(F,a,m,(cs,t,b),98,3)[0],0,0)
          for a,m,cs,t,b in initial}
    choices={}; children={}; roots=[]
    def candidate(a,m):
        if (a,m) in base:return base[a,m]
        if m>max_m:return None
        cs,t,b=terms(F,a,m,95)
        new,_=centered_terms(F,a,m,(cs,t,b),98,3)
        return a,m,new,0,0
    # Construct only the original partition tree plus one split of each leaf.
    def tree(a,m,extra=False):
        if a>N:return None
        key=(a,m)
        c=candidate(a,m)
        if c is not None:choices[key]=c
        if m and not extra:
            if key not in base or m<=max_m+1:
                sub=[tree(a,m-1,key in base),tree(a+(1<<(m-1)),m-1,key in base)]
                kids=[k for k in sub if k is not None]
                if all(k in choices or k in children for k in kids):children[key]=kids
        return key
    roots=[tree(1<<j,j) for j in range(W)]
    def dp(key,penalty,weights):
        opt=[]
        if key in choices:
            block=choices[key]
            c=penalty+len(block[2])+sum(weights.get(k,1.0) for k,v in block[2].items() if k and v%U)
            opt.append((c,[block]))
        if key in children:
            sub=[dp(k,penalty,weights) for k in children[key]]
            opt.append((sum(c for c,_ in sub),[b for _,bs in sub for b in bs]))
        return min(opt,key=lambda x:x[0])
    def resource(blocks):
        root=Node();glob=defaultdict(int);local=0
        for b in blocks:
            root.insert(b)
            for k,v in b[2].items():
                local+=int(v%U!=0)
                if k:glob[k]-=v
        R=local+sum(v%U!=0 for v in glob.values())
        opts=[]
        for Q in range(W+2,31):
            ccx,forest=forest_for(root,Q)
            opts.append((Q*(ccx+8.28*R),Q,ccx,R,forest))
        return min(opts,key=lambda x:x[0])
    old=list(base.values());best=old;best_r=resource(best)
    history=[dict(kind='INV-010',blocks=len(best),proxy=best_r[0],Q=best_r[1],CCX=best_r[2],R=best_r[3])]
    for penalty in (0,4,16,64,256):
        weights={}
        for iteration in range(3):
            bs=[b for root in roots for b in dp(root,penalty,weights)[1]]
            r=resource(bs)
            history.append(dict(penalty=penalty,iteration=iteration,blocks=len(bs),proxy=r[0],Q=r[1],CCX=r[2],R=r[3]))
            if r[0]<best_r[0]:best,best_r=bs,r
            # Reweight shared masks to approximate the fixed global rotation
            # charge. This is a heuristic; actual candidate scoring is exact
            # for Q, CCX and R and never relies on the additive surrogate.
            freq=defaultdict(int)
            for a,m,cs,*_ in bs:
                for k,v in cs.items():
                    if k and v%U:freq[k]+=1
            weights={k:1/n for k,n in freq.items()}
    stats=check(F,best);assert stats['bad']==0
    proxy,Q,ccx,R,forest=best_r
    c,r=compile_low(best,Q,forest,ccx)
    assert len(r)==R and symbolic_check(c,r)
    return c,dict(**c.summary(),**stats,rotations_actual=R,proxy=proxy,blocks=len(best),alternative_blocks=len(choices),history=history)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='joint.kmx')
    p.add_argument('--receipt',default='joint-receipt.json')
    p.add_argument('--max-m',type=int,default=18)
    args=p.parse_args()
    c,stats=optimize(samples(),args.max_m)
    c.save(args.out)
    stats['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
