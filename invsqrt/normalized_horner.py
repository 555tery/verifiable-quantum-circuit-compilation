"""Normalized fixed-point inverse square root architecture (classical datapath).
No quantum circuit or official score is implied. Standard integer certificate + NumPy.
"""
from math import comb,isqrt
from fractions import Fraction
import numpy as np
import json
N=3133452; W=22; D=1<<24

def coefficient(p,k,i,l,B):
    # Center of segment (2^(k+1)+2i+1)/2^(k+1), |s|<=1.
    a=(1<<(k+1))+2*i+1
    n=((1<<B)*comb(2*l,l))**2 * (1<<(k+1))
    den=16**l*a**(2*l+1)*(1<<p)
    q=isqrt(n//den)
    return (-1 if l%2 else 1)*q

def bound(k,d,B):
    # Relative analytic Taylor error, plus fixed-point coefficient and Horner errors.
    # f_normalized >= 1/2 for both parities; |s|<=1. All comparisons rational.
    r=d+1; rho=Fraction(1,(1<<(k+1))+1)
    trunc=Fraction(comb(2*r,r),4**r)*rho**r*(1+rho)/(1-rho)
    fixed=Fraction(2*(2*d+1),1<<B)
    return D*(trunc+fixed)

def table(k,d,B):
    return np.array([[[coefficient(p,k,i,l,B) for l in range(d+1)] for i in range(1<<k)] for p in (0,1)],dtype=np.int64)

def verify(k,d,B):
    T=table(k,d,B); worst=0.; wx=0; bad=0
    r=W-1-k; den=1<<(r-1)
    for j in range(W):
        x=np.arange(1<<j,min((1<<(j+1))-1,N)+1,dtype=np.int64)
        y=x<<(W-1-j); i=(y-(1<<(W-1)))>>r; s=(y&((1<<r)-1))-den
        c=T[j%2,i]; v=c[:,d].copy()
        for l in range(d-1,-1,-1):v=(v*s)//den+c[:,l]
        phase=v.astype(np.float64)/(1<<(B+j//2)); f=1/np.sqrt(x)
        e=np.abs(phase-f); e=np.minimum(e,1-e); ratio=e*D/f
        ind=int(np.argmax(ratio)); w=float(ratio[ind]);bad+=int(np.sum(ratio>1))
        if w>worst:worst=w;wx=int(x[ind])
    widths=[int(np.max(np.abs(T[:,:,l]))).bit_length() for l in range(d+1)]
    return {'degree':d,'prefix_bits':k,'B':B,'residual_bits':r,'rows':2*(1<<k),'coefficient_widths':widths,'total_coefficient_bits':sum(widths),'certified_ratio_upper':float(bound(k,d,B)),'actual_ratio':worst,'worst_x':wx,'bad':bad,'valid_inputs':N}

if __name__=='__main__':
    for d in range(1,7):
        for B in (28,29,30,31,32):
            k=next((k for k in range(1,16) if bound(k,d,B)<1),None)
            if k is None:continue
            print(json.dumps(verify(k,d,B)),flush=True)
