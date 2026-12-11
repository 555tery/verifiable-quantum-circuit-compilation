"""INV-080: isolated source-level carry normalization experiment.
Observe the real call arguments; optionally replace only weight-1/2
literal columns during the call, restoring the caller's object on return.
The unchanged published build hash checker is retained.
"""
import atexit,json,os,sys
from collections import Counter
from pathlib import Path
MODE=os.environ.get('INV_CARRY_MODE')
if MODE in ('observe','normalize'):
    records=[]
    frames={}
    def profile(frame,event,arg):
        if frame.f_code.co_name!='_fc2_parity_carry':return
        if event=='return':
            saved=frames.pop(id(frame),None)
            if saved:
                col,a,b=saved
                col[-2]=a;col[-1]=b
            return
        if event!='call':return
        loc=frame.f_locals
        c,col,t=loc['c'],loc['col'],loc['target']
        a,b=col[-2],col[-1]
        coeff=Counter();constant=0
        for w,items in ((1,a),(2,b)):
            for support,k in items:
                s=tuple(sorted(support));k=int(k)
                assert k in (0,1)
                if s:coeff[s]+=w*(-1 if k else 1)
                constant+=w*k
        aa=[];bb=[];direct=[]
        for s,v in sorted(coeff.items()):
            v%=8
            # Choose complement when it saves a low-weight digit, then total.
            neg=(-v)%8
            flip=(neg&3).bit_count()< (v&3).bit_count() or ((neg&3).bit_count()==(v&3).bit_count() and neg.bit_count()<v.bit_count())
            if flip:constant+=v;v=neg
            if v&1:aa.append((set(s),int(flip)))
            if v&2:bb.append((set(s),int(flip)))
            if v&4:direct.append((s,int(flip)))
        constant%=8
        if constant&1:aa.append((set(),1))
        if constant&2:bb.append((set(),1))
        if constant&4:direct.append(((),1))
        # The source forest expects pairs at weight 1.
        eligible=all(not s or len(s)==2 for s,k in aa) and all(t not in s for s,k in direct)
        # Compare both constants and nonconstant compressor input columns.
        oldn=len(a)+len(b);newn=len(aa)+len(bb)
        apply=MODE=='normalize' and eligible and newn<oldn
        record=dict(file=frame.f_code.co_filename,line=frame.f_code.co_firstlineno,
            old1=len(a),old2=len(b),new1=len(aa),new2=len(bb),direct=len(direct),eligible=eligible,applied=apply,
            original=[[[list(sorted(s)),int(k)] for s,k in v] for v in (a,b)])
        records.append(record)
        if not apply:return
        # Independently certify the exact modular coefficient identity,
        # including complement constants, before touching the builder.
        cc=Counter();kk=0
        for w,items in ((1,aa),(2,bb),(4,direct)):
            for s,k in items:
                s=tuple(sorted(s))
                if s:cc[s]+=w*(-1 if k else 1)
                kk+=w*k
        origc=Counter();origk=0
        for w,items in ((1,a),(2,b)):
            for s,k in items:
                s=tuple(sorted(s));k=int(k)
                if s:origc[s]+=w*(-1 if k else 1)
                origk+=w*k
        assert (kk-origk)%8==0 and all((cc[s]-origc[s])%8==0 for s in set(cc)|set(origc))
        # XOR the weight-four terms directly into the target, before
        # the original routine changes its data-wire basis.
        for s,k in direct:
            for w in s:c.cx(w,t)
            if k:c.x(t)
        frames[id(frame)]=(col,a,b)
        col[-2]=aa;col[-1]=bb
    def finish():
        sys.setprofile(None)
        if records:
            dest=Path('/out/carry-trace');dest.mkdir(exist_ok=True)
            (dest/f'{os.getpid()}.json').write_text(json.dumps(records))
    atexit.register(finish)
    sys.setprofile(profile)
