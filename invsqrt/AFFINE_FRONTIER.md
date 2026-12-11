# Invsqrt: exact affine phase frontier (2026-12-11)

## Scope and status

Independent analytical investigation, with exact integer computation. Not a circuit or verifier result; novelty relative to approximation literature and competing generators is not established.

The published task contract is phase f(x)=1/sqrt(x) turns modulo one, for 1<=x<=N=3,133,452, with circular error <= f(x)/D, D=2^24, and restored input and workspace. Sources: [competition](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation), [QArena](https://qarena.ai/b/invsqrt). The official 64-bit numerical implementation is not modeled here: these results refer to the real-valued mathematical tolerance.

## Theorem 1 (exact relative affine minimax)

For integers a<b, define S(x)=(a+b+sqrt(ab)-x)/(sqrt(ab)(sqrt(a)+sqrt(b)), the chord of f. Let M=max sqrt(x) S(x) over integer x in [a,b]. The optimal worst relative error of an affine L is E=(M-1)/(M+1), achieved by L=2S/(M+1).

Proof: convexity gives 1<=S/f<=M. If L has relative error at most e<1, its endpoint values are at least (1-e)f at both endpoints. Affine interpolation yields L >= (1-e)S on the interval. At a maximizer this forces (1-e)M<=1+e. The scaled chord attains the resulting lower bound. For singleton intervals the error is zero. Differentiation of sqrt(x) S(x) gives its unique continuous maximum at (a+b+sqrt(ab))/3; check the two adjacent integers clipped to the interval. This is also the circular-phase affine optimum at the specified tolerance: write L(x)=f(x)+e_x+k_x for integers k_x. The second difference of k is an integer; its absolute value is bounded by the maximum second difference of f (attained at x=1, <1/2) plus 4/D<1/2, hence is zero. Subtract the integer affine sequence k.

The admissibility test M <= (D+1)/(D-1) is exact. Squaring at each candidate integer x and clearing positive denominators reduces it to A+B sqrt(ab)<=0, where
A=(D-1)^2 x ((a+b-x)^2+ab)-(D+1)^2 ab(a+b),
B=2[(D-1)^2 x(a+b-x)-(D+1)^2 ab].
Compare by signs and integer squares.

## Corollary 1 (minimum number of affine intervals)

Feasibility is hereditary under taking subintervals. Thus choosing the longest feasible interval at each step minimizes the number of blocks: any feasible partition can have its initial blocks shortened or discarded to start after the greedy endpoint without increasing the remaining count. Induction proves optimality. Binary search finds each longest interval.

Exact integer execution gives 7,295 blocks for arbitrary consecutive integer intervals. For prefix partitions (leading one fixed, then recursively split by the next bit), the exact minimum is 9,908 if the last prefix may be clipped to the valid domain, and 9,910 if all leaves must be entirely inside the domain. A feasible prefix can be kept as a leaf; an infeasible one must split. This gives an optimal recursion.

## Theorem 2 (bit-affine rectangle obstruction)

Within a prefix block, allow the more general phase c+sum_i w_i bit_i(x) modulo one. If h,k are disjoint nonzero bit masks among the free bits and the four points a,a+h,a+k,a+h+k are valid (a is the prefix base), their phase rectangle difference vanishes modulo one. Hence a necessary condition is
f(a)+f(a+h+k)-f(a+h)-f(a+k) <= [f(a)+f(a+h+k)+f(a+h)+f(a+k)]/D.
Indeed the left side is positive by strict convexity. A rectangle has a>=4 for our positive leading-one prefix partitions; its difference is <f(a)-f(a+h)<=1/2. More precisely it is <=1/2-f(N), so adding four tolerance errors cannot reach 1/2. The modular identity therefore implies the ordinary inequality. The certificate checks it by enclosing f(x) between floor(2^80/sqrt(x))/2^80 and that value plus 2^-80, using isqrt(floor(2^160/x)).

For complete dyadic blocks of size 2^m>=4, use h=2^(m-1), k=h-1. For a clipped block, try masks t and t-1 (t=last valid index minus prefix base), splitting a mask into its highest bit and remaining bits. If any rectangle fails the node must split. Counting leaves in this necessary relaxation gives a lower bound of 9,906 clipped prefix leaves and 9,910 fully contained leaves. Real affine phases are a subclass of bit-affine phases, so 9,910 is the exact minimum in the fully contained case, and the clipped case is bounded between 9,906 and 9,908.

## Reproduction

Run `python invsqrt/affine_frontier.py`. Expected output: `(7295, 9908, 9910, 9910, 9906)`, in order: unrestricted affine, clipped prefix affine, full prefix affine, full prefix bit-affine lower bound, clipped prefix bit-affine lower bound. Standard-library integer arithmetic only; no samples or official data.

## Implication and limitations

A direct prefix-conditioned affine or bit-affine phase generator needs thousands of leaves at the mathematical tolerance. This excludes small independent linear tables without higher-order interactions. Leaf counts are NOT Toffoli counts; sharing, phase synthesis and non-prefix architectures may bypass the resource implication. No claim to improve cost 60,127.79, no official verifier execution, no global circuit lower bound. Next: generalize to higher-order bit interactions and translate the resulting certificates into concrete phase-generator cost models.
