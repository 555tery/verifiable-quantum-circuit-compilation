"""INV-079: score-screen distinct intermediate source-build circuits.
Do not modify upstream code, verifier, or published hashes. A structural
proxy is used only to order candidates; official verifier decides PASS.
"""
import argparse,hashlib,json,math
from pathlib import Path
import kickmix as km
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def stats(c):
    s=c.operation_statistics()
    return dict(Q=c.num_qubits,ops=len(c),C=s.num_toffoli_like,T=s.num_t_like,R=s.num_z_pow(min_clifford_hierarchy_level=4))
def proxy(s):
    # Fixed approximate rotation cost at v155 precision, static C.
    return s['Q']*(s['C']+(s['T']+30*s['R'])/4)
def main():
    a=argparse.ArgumentParser();a.add_argument('root');a.add_argument('baseline');a.add_argument('out');x=a.parse_args()
    root=Path(x.root);base=Path(x.baseline);out=Path(x.out);out.mkdir(exist_ok=True,parents=True)
    b=km.Circuit.from_file(str(base),format='kmb');bs=stats(b)
    assert sha(base)=='b4ba2126a1ac435af2ab4e8e8394eb79bdf9dfae1ccb2aad06e5fad177e47608'
    candidates=[];seen={sha(base)};fail=0
    paths=sorted(p for p in root.rglob('*') if p.is_file() and p.suffix.lower() in ('.kmx','.kmb') and 5000<=p.stat().st_size<=50000000)
    for p in paths:
        h=sha(p)
        if h in seen:continue
        seen.add(h)
        try:
            c=km.Circuit.from_file(str(p),format=p.suffix[1:])
            s=stats(c)
            if set(c.register_data)!=set(b.register_data) or any(len(c.register_data[k])!=len(b.register_data[k]) for k in b.register_data):continue
            if s['Q']<22 or s['Q']>64 or s['C']==0 or s['R']==0:continue
        except Exception:
            fail+=1;continue
        candidates.append(dict(path=str(p.relative_to(root)),sha256=h,**s,proxy=proxy(s)))
    candidates.sort(key=lambda s:(s['proxy'],s['Q'],s['path']))
    # Distinct signatures; one lane chooses lower width, other chooses best
    # static weighted proxy. Avoid re-verifying byte-identical baseline.
    def sig(s):return tuple(s[k] for k in ('Q','C','T','R'))
    groups={}
    for s in candidates:
        if sig(s)!=sig(bs):groups.setdefault(sig(s),s)
    pool=list(groups.values())
    chosen={}
    for lane,order in [('cost',sorted(pool,key=lambda s:(s['proxy'],s['Q'],s['path']))),('width',sorted(pool,key=lambda s:(s['Q'],s['proxy'],s['path'])))]:
        pick=next((s for s in order if s['sha256'] not in {v['sha256'] for v in chosen.values()}),None)
        if pick is None:continue
        d=out/lane;d.mkdir(exist_ok=True)
        p=root/pick['path'];c=km.Circuit.from_file(str(p),format=p.suffix[1:]);c.to_file(str(d/'invsqrt.kmb'),format='kmb')
        pick=dict(pick,kmb_sha256=sha(d/'invsqrt.kmb'));chosen[lane]=pick
        (d/'selection.json').write_text(json.dumps(pick,indent=2))
    report=dict(baseline=bs,baseline_proxy=proxy(bs),files=len(paths),parse_failures=fail,unique_candidates=len(candidates),signatures=len(groups),chosen=chosen,top=candidates[:30])
    (out/'inventory.json').write_text(json.dumps(report,indent=2));print(json.dumps(report),flush=True)
    assert chosen,'no structurally distinct intermediates found'
if __name__=='__main__':main()
