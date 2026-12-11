"""Exact arithmetic certificate for the invsqrt piecewise-affine frontier.
No competition data or verifier required. Python standard library only.
"""
from math import isqrt

N = 3_133_452
D = 1 << 24

def le_zero(A, B, r):
    """Decide A+B*sqrt(r)<=0 using integers."""
    if B == 0:
        return A <= 0
    if B > 0:
        return A <= 0 and B*B*r <= A*A
    return A <= 0 or A*A <= B*B*r

def affine_ok(a, b):
    if a == b:
        return True
    r, s = a*b, a+b
    c = (s+isqrt(r))//3
    for x in {max(a,min(b,c)), max(a,min(b,c+1))}:
        k = s-x
        A = (D-1)**2*x*(k*k+r) - (D+1)**2*r*s
        B = 2*((D-1)**2*x*k - (D+1)**2*r)
        if not le_zero(A,B,r):
            return False
    return True

def greedy():
    a, blocks = 1, []
    while a <= N:
        lo, hi = a, N
        while lo < hi:
            mid = (lo+hi+1)//2
            if affine_ok(a,mid):
                lo = mid
            else:
                hi = mid-1
        assert affine_ok(a,lo) and (lo == N or not affine_ok(a,lo+1))
        blocks.append((a,lo))
        a = lo+1
    return blocks

def rectangle_ok(a,b,c,d):
    """Necessary condition for bit-affine phase, with rigorous radical bounds."""
    fa,fb,fc,fd = (isqrt((1<<160)//x) for x in (a,b,c,d))
    lo = (D-1)*(fa+fb)-(D+1)*(fc+fd+2)
    hi = (D-1)*(fa+fb+2)-(D+1)*(fc+fd)
    if lo > 0:
        return False
    if hi <= 0:
        return True
    raise ArithmeticError("increase interval precision")

def prefix_count(a,b,mode):
    if a > N:
        return 0
    z = min(b,N)
    if mode.startswith("full") and b>N:
        pass
    elif mode.endswith("affine"):
        if affine_ok(a,z):
            return 1
    else:
        t = z-a
        if t < 3:
            return 1
        if b <= N:
            c = (a+b)//2
            if rectangle_ok(a,b,c,c+1):
                return 1
        else:
            failed = False
            for m in {t,t-1}:
                h = 1<<(m.bit_length()-1)
                if m != h and not rectangle_ok(a,a+m,a+m-h,a+h):
                    failed = True
                    break
            if not failed:
                return 1
    c = (a+b)//2
    return prefix_count(a,c,mode)+prefix_count(c+1,b,mode)

def total(mode):
    # All positive 22-bit integers split by their leading one.
    return sum(prefix_count(1<<j,(1<<(j+1))-1,mode) for j in range(22))

if __name__ == "__main__":
    results = (len(greedy()),total("clipped-affine"),total("full-affine"),
               total("full-bit"),total("clipped-bit"))
    print(results)
    assert results == (7295,9908,9910,9910,9906)
