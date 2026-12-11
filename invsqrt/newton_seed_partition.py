"""INV-038: exact rational adaptive secant bounds.
Compile newton_seed_certificate.cpp and pipe this partition to it.
"""
from fractions import Fraction as F
from math import isqrt
import sys

def partition(b):
    C=1<<35; D=1<<24;W=1<<(25-b);L=1<<20;H=1<<22
    leaves=[]
    def visit(a,h):
        fmax=F(C<<24,isqrt(a<<48))
        fmin=C/F(isqrt((a+h)<<48)+1,1<<24)
        E=F(3,64)*F(h,a)**2*(fmax+F(W,256)*F(3,2))+F(W,2)+F(W,256)
        e=E/fmin
        err=max(F(1,2),D*(e*e*(3+e)/2+F(1,2)/fmin))
        corr=E*(1+e)*(1+e/2)+F(3,2)
        if err<=F(9,10) and corr<W:
            leaves.append((a,h,err,corr))
        elif h>1:
            visit(a,h//2);visit(a+h//2,h//2)
        else: raise ValueError('precision insufficient')
    for a in range(L,H,L):visit(a,L)
    return leaves

if __name__=='__main__':
    b=int(sys.argv[1]);leaves=partition(b)
    print(f'b={b} rows={len(leaves)} bound={float(max(t[2] for t in leaves)):.12f} corr_bound={float(max(t[3] for t in leaves)):.12f}',file=sys.stderr)
    for a,h,_,_ in leaves:print(a,h)
