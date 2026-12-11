"""Independent degree-frontier certificate, 2026-12-11.

Model: f(x)=x**(-1/2), 1<=x<=N, circular phase error <=f(x)/D.
Partition by leading one and subsequent binary prefix, with full leaves
contained in the valid domain. Each leaf has a real multilinear phase
polynomial in the free bits of degree <=d, interpreted modulo one.
Inspired by C-258 (finite differences) and COL-016a (dyadic cylinders)
in https://github.com/555tery/quandle-orbit-series/blob/main/RESULTS_INDEX.md
and COLLATZ_RESULTS_INDEX.md. These are method transfers, not direct
applications of their original theorems.

Lower bound:
Choose r=d+1 pairwise disjoint nonempty free-bit masks h_i. On the
associated r-dimensional Boolean subcube, a degree-d phase polynomial
has zero alternating sum modulo one. By complete monotonicity,
A=sum_J (-1)^|J| f(a+sum_{i in J} h_i)>0.
The Laplace integral for f gives A<=f(a)*(1-exp(-h_1*t))
integrated against the same positive measure, i.e.
A<=f(a)-f(a+h_1)<=1/2-f(N), since a>=2^r>=4.
The sum of error bounds is <=2^r/(D*sqrt(a))<=128/D for r<=7.
Consequently A plus this error budget is <1/2; no integer phase
wrapping can evade the necessary inequality D*A<=sum_J f(x_J).
We certify violations by enclosing f using floor(2^80/sqrt(x)).
A node violating this necessary inequality must split. Counting leaves
of the relaxed tree gives a lower bound, not a feasibility test.

Upper bound:
For center c=(a+b)/2 and rho=(b-a)/(a+b), the degree-d Taylor
polynomial in z=(x-c)/c for c^(-1/2)*(1+z)^(-1/2) has relative
error <= binom(2r,r)/4^r * rho^r*(1+rho)/(1-rho).
This follows from decreasing absolute binomial coefficients and
sqrt(1+z)<=1+rho. Compare using integers. A polynomial in x of
degree <=d becomes a multilinear bit polynomial of degree <=d.
If at most d free bits remain, exact multilinear interpolation works.
The resulting recursive partition is a constructive upper bound.
Real coefficients are assumed; no gate synthesis or angle rounding.

All calculations below are exact integers, not official verification.
"""
from functools import lru_cache
from math import comb, isqrt

N = 3_133_452
D = 1 << 24
K = 1 << 160

@lru_cache(None)
def scaled_floor(x):
    return isqrt(K // x)

def mixed_difference_fails(a, masks):
    points = [(a, 1)]
    for h in masks:
        points += [(x+h, -s) for x,s in points]
    lower = sum((D*s-1)*(scaled_floor(x)+(s<0)) for x,s in points)
    return lower > 0

def taylor_ok(a,b,d):
    p,q,r = b-a,b+a,d+1
    return D*comb(2*r,r)*p**r*(q+p) <= 4**r*q**r*(q-p)

def count(a,m,d,lower):
    b = a+(1<<m)-1
    if a>N:
        return 0
    if b<=N:
        if m<=d:
            return 1
        if lower:
            r=d+1
            masks=[1<<i for i in range(m-1,m-r,-1)]+[(1<<(m-r+1))-1]
            if not mixed_difference_fails(a,masks):
                return 1
        elif taylor_ok(a,b,d):
            return 1
    return count(a,m-1,d,lower)+count(a+(1<<(m-1)),m-1,d,lower)

def total(d,lower):
    return sum(count(1<<j,j,d,lower) for j in range(22))

if __name__=="__main__":
    results=[(d,total(d,True),total(d,False)) for d in range(1,7)]
    for row in results:
        print(*row)
    assert results==[(1,9910,13452),(2,731,1212),(3,182,353),
                     (4,76,175),(5,46,101),(6,31,71)]
