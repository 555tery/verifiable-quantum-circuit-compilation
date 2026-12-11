"""INV-014: normalized quadratic arithmetic phase circuit.
Independent of Walsh approximation. Reversible coefficient lookup and square,
then direct binary-product phases. Exact error certificate for all valid x.
"""
from prefix_circuit import Circuit,W,N,D,U
from pair_normalizer import Normalizer,SHIFTS
from fractions import Fraction as F
from math import isqrt
import numpy as np
import argparse,json,hashlib

K=6; B=30; R=20-K; BASE=26
def coefficients(row):
    # u/2^20 in [row/2^K,(row+1)/2^K); z in [0,1).
    center=F(2*row+1,2**(K+1));rho=F(1,2*row+1)
    # Chebyshev correction of cubic Taylor term, s=2z-1.
    v=[1+rho/2+3*rho*rho/8+15*rho**3/64,
       rho+3*rho*rho/2+15*rho**3/32,3*rho*rho/2]
    out=[]
    for a in v:
        a=F(a)*2**B
        num=a.numerator**2*center.denominator
        den=a.denominator**2*center.numerator
        q=isqrt(num//den);q+=4*num>=den*(2*q+1)**2
        out.append(q)
    return out

TABLE={i:coefficients(i) for i in range(2**K,4*2**K)}
WIDTHS=[max(v[l] for v in TABLE.values()).bit_length()+10 for l in range(3)]

def maj(c,a,b,t):
    c.add('CX',a,b);c.add('CX',a,t);c.add('CCX',t,b,a)
def uma(c,a,b,t):
    c.add('CCX',t,b,a);c.add('CX',a,t);c.add('CX',t,b)
def add_mod(c,A,Y,carry):
    assert len(A)==len(Y) and len(A)>0
    assert len(set(A+Y+[carry]))==2*len(A)+1
    n=len(A)
    for j in range(n-1):maj(c,A[j],Y[j],carry if j==0 else A[j-1])
    c.add('CX',A[-1],Y[-1]);c.add('CX',carry if n==1 else A[-2],Y[-1])
    for j in range(n-2,-1,-1):uma(c,A[j],Y[j],carry if j==0 else A[j-1])

def square(c,Z,Y,temp,carry):
    # Each ordered product row is added to a clean 2r-bit output.
    r=len(Z);assert len(Y)==len(temp)==2*r
    for i,zi in enumerate(Z):
        start=len(c.ops)
        for j,zj in enumerate(Z):
            if i==j:c.add('CX',zi,temp[j])
            else:c.add('CCX',zi,zj,temp[j])
        prep=c.ops[start:]
        add_mod(c,temp[:2*r-i],Y[i:],carry)
        c.ops.extend(reversed(prep))

def qrom(c,l,reg,flags):
    # Unary tree of valid top-bit patterns; each row toggles its word.
    controls=list(range(W-1,R-1,-1));assert len(flags)==len(controls)
    def walk(depth,p):
        if depth==len(controls):
            for j,q in enumerate(reg):
                if TABLE[p][l]>>j&1:c.add('CX',flags[depth-1],q)
            return
        i=controls[depth];f=flags[depth]
        for b in (0,1):
            child=2*p+b
            low=child<<(len(controls)-depth-1)
            high=(child+1)<<(len(controls)-depth-1)
            if high<=2**K or low>=4*2**K:continue
            if not b:c.add('X',i)
            op=('CX',i,f) if depth==0 else ('CCX',flags[depth-1],i,f)
            c.add(*op);walk(depth+1,child);c.add(*op)
            if not b:c.add('X',i)
    walk(0,0)

def shift(c,reg):
    # Left shift by s (normalizer's total shift / 2), with 10 zero high bits.
    for i,amount in enumerate(SHIFTS):
        s=amount//2;flag=W+i
        for j in range(len(reg)-s-1,-1,-1):
            a,b=reg[j],reg[j+s]
            c.add('CX',a,b);c.add('CCX',flag,b,a);c.add('CX',a,b)

def phase_angle(c,q,num,den):
    # Convert exact dyadic turn to nearest 2^-64 turn, symmetric for sign.
    a=(abs(num)*U+den//2)//den
    v=(a if num>=0 else -a)%U
    if v:c.ops.append(('Z_POW',q,v))

def product_phase(c,A,Z,l,flag):
    sign=-1 if l==1 else 1
    den=1<<(B+10+l*R)
    if l==0:
        for i,a in enumerate(A):phase_angle(c,a,1<<i,den)
    else:
        for i,a in enumerate(A):
            for j,z in enumerate(Z):
                num=sign*(1<<(i+j))
                if (abs(num)*U+den//2)//den%U==0:continue
                c.add('CCX',a,z,flag);phase_angle(c,flag,num,den);c.add('CCX',a,z,flag)

def build():
    c=Circuit();norm=Normalizer(0).build()
    for op in norm.ops:c.add(*op)
    square_start=BASE
    Z=list(range(R));Y=list(range(square_start,square_start+2*R))
    sqtemp=list(range(square_start+2*R,square_start+4*R));carry=square_start+4*R
    square_ops=None
    for l in range(3):
        if l==2:
            start=len(c.ops);square(c,Z,Y,sqtemp,carry);square_ops=c.ops[start:]
        first=BASE if l<2 else BASE+2*R
        A=list(range(first,first+WIDTHS[l]))
        flags=list(range(first+WIDTHS[l],first+WIDTHS[l]+W-R))
        start=len(c.ops);qrom(c,l,A,flags);shift(c,A);prep=c.ops[start:]
        product_phase(c,A,Z if l==1 else Y,l,flags[0])
        c.ops.extend(reversed(prep))
        if l==2:c.ops.extend(reversed(square_ops))
    c.ops.extend(reversed(norm.ops))
    return c

def replay(ops,wires,mask):
    for op,*v in ops:
        if op=='X':wires[v[0]]^=mask
        elif op=='CX':wires[v[1]]^=wires[v[0]]
        elif op=='CCX':wires[v[2]]^=wires[v[0]]&wires[v[1]]
        else:raise ValueError(op)

def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
def test_square():
    size=1<<R;x=np.arange(size,dtype=np.uint64);mask=(1<<size)-1
    Z=list(range(R));Y=list(range(R,3*R));A=list(range(3*R,5*R));carry=5*R
    c=Circuit();square(c,Z,Y,A,carry)
    initial=[pack((x>>i)&1) for i in Z]+[0]*(4*R+1)
    wires=initial.copy();replay(c.ops,wires,mask)
    assert wires[:R]==initial[:R] and not any(wires[3*R:])
    assert wires[R:3*R]==[pack(((x*x)>>i)&1) for i in range(2*R)]
    replay(reversed(c.ops),wires,mask);assert wires==initial
    return dict(square_inputs=size,square_CCX=sum(op[0]=='CCX' for op in c.ops))

def test_qrom():
    # Test all 256 row addresses and 11 possible exponents on the
    # actual emitted lookup and shift gates.
    rows=np.repeat(np.arange(4*2**K,dtype=np.uint64),11)
    ss=np.tile(np.arange(11,dtype=np.uint64),4*2**K)
    size=len(rows);mask=(1<<size)-1
    for l in range(3):
        A=list(range(BASE,BASE+WIDTHS[l]));flags=list(range(A[-1]+1,A[-1]+1+W-R))
        c=Circuit();qrom(c,l,A,flags);shift(c,A)
        wires=[0]*(flags[-1]+1)
        for j in range(R,W):wires[j]=pack((rows>>(j-R))&1)
        for i,amount in enumerate(SHIFTS):wires[W+i]=pack((ss>>(amount.bit_length()-2))&1)
        init=wires.copy();replay(c.ops,wires,mask)
        expected=np.array([TABLE.get(int(k),[0,0,0])[l] for k in rows],dtype=np.uint64)<<ss
        assert [wires[j] for j in A]==[pack((expected>>i)&1) for i in range(len(A))]
        assert wires[:BASE]==init[:BASE] and not any(wires[j] for j in flags)
        replay(reversed(c.ops),wires,mask);assert wires==init
    return dict(qrom_shift_cases=size*3)

def certificate(c):
    # Relative analytic error: Taylor tail + discarded T3 + rounded coefficients.
    rho=F(1,2**(K+1)+1)
    trunc=(1+rho)*(F(5,64)*rho**3+F(35,128)*rho**4/(1-rho))
    coeff=F(3,2**B) # <=2 * sum of three half-grid errors
    rot=sum(o[0]=='Z_POW' for o in c.ops)
    # 1/sqrt(N)>1/2048, so relative emission error <=2048 Rrot/2^65.
    emit=F(2048*rot,2**65)
    bound=D*(trunc+coeff+emit);assert bound<F(9,10),float(bound)
    return dict(certified_ratio=float(bound),trunc_ratio=float(D*trunc),coefficient_ratio=float(D*coeff),rotation_rounding_ratio=float(D*emit),rotations_actual=rot)

def classical():
    # Independent full-domain evaluation, before sub-grid emission rounding.
    t=np.zeros((4*2**K,3),dtype=np.int64)
    for row,v in TABLE.items():t[row]=v
    worst=0.;wx=0;bad=0;count=0
    for e in range(11):
        x=np.arange(4**e,min(4**(e+1)-1,N)+1,dtype=np.int64)
        u=x<<(20-2*e);row=u>>R;z=(u&((1<<R)-1)).astype(np.float64)/2**R
        a=t[row];g=(a[:,0]-a[:,1]*z+a[:,2]*z*z)/2**(B+e)
        f=1/np.sqrt(x);ratio=np.abs(g-f)*D/f
        i=int(np.argmax(ratio));bad+=int(np.sum(ratio>1));count+=len(x)
        if ratio[i]>worst:worst=float(ratio[i]);wx=int(x[i])
    assert count==N and bad==0
    return dict(valid_inputs=count,bad=bad,max_ratio=worst,worst_x=wx)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',default='arithmetic.kmx')
    p.add_argument('--receipt',default='arithmetic-receipt.json')
    args=p.parse_args()
    c=build()
    stats=dict(**c.summary(),**certificate(c),**test_square(),**test_qrom(),**classical(),coefficient_widths=WIDTHS,rows=len(TABLE),residual_bits=R)
    c.save(args.out);stats['sha256']=hashlib.sha256(open(args.out,'rb').read()).hexdigest()
    with open(args.receipt,'w') as f:json.dump(stats,f,indent=2)
    print(json.dumps(stats),flush=True)
