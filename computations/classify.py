"""For weighted homogeneous planar systems with small integer coefficients and coprime
components, record L = {l <= LMAX : gcd(A_l,B_l) nontrivial} and test whether L is
eventually periodic; report the largest l outside the periodic part."""
import itertools, sys, json
from collections import Counter
import flint
P = 2**61 - 1
ctx = flint.nmod_mpoly_ctx.get(('a', 'b'), modulus=P)
a, b = ctx.gens()
def monos(wa, wb, w):
    return [a**i * b**j for i in range(w // wa + 1) for j in range(w // wb + 1) if i * wa + j * wb == w]
def eventually_periodic(L, LMAX, Tmax=12, tail=12):
    S = set(L)
    best = None
    for T in range(1, Tmax + 1):
        # smallest l1 such that for l in [l1, LMAX-T], (l in S) == (l+T in S)
        l1 = 1
        for l in range(LMAX - T, 0, -1):
            if (l in S) != (l + T in S):
                l1 = l + 1
                break
        if LMAX - T - l1 + 1 >= tail:
            if best is None or l1 < best[1]:
                best = (T, l1)
    return best
LMAX = int(sys.argv[1])
classes = [(1, 1, 1, range(-2, 3)), (1, 2, 1, range(-3, 4)), (1, 3, 2, range(-2, 3)),
           (2, 3, 1, range(-3, 4)), (1, 1, 2, range(-1, 2)), (1, 2, 3, range(-1, 2))]
for (wa, wb, delta, coeffs) in classes:
    m1 = monos(wa, wb, wa + delta); m2 = monos(wa, wb, wb + delta); n1 = len(m1)
    stats = Counter(); maxexc = 0; exc_ex = None; nonper = []
    for cs in itertools.product(coeffs, repeat=n1 + len(m2)):
        f1 = sum((c * m for c, m in zip(cs[:n1], m1)), ctx.from_dict({}))
        f2 = sum((c * m for c, m in zip(cs[n1:], m2)), ctx.from_dict({}))
        if f1.is_zero() or f2.is_zero() or int(f1.gcd(f2).total_degree()) > 0:
            continue
        A, B = a, b; L = []
        for l in range(1, LMAX + 1):
            A = A.derivative(0) * f1 + A.derivative(1) * f2
            B = B.derivative(0) * f1 + B.derivative(1) * f2
            if A.is_zero() or B.is_zero():
                break
            if int(A.gcd(B).total_degree()) > 0:
                L.append(l)
        stats['systems'] += 1
        if not L:
            stats['never'] += 1; continue
        ep = eventually_periodic(L, LMAX)
        if ep is None:
            nonper.append((cs, L)); stats['not_eventually_periodic'] += 1; continue
        T, l1 = ep
        tailL = [l for l in L if l >= l1]
        if not tailL:
            stats['finitely_many'] += 1
        else:
            stats['periodic_T%d' % T] += 1
        exc = [l for l in L if l < l1]
        if exc and max(exc) > maxexc:
            maxexc = max(exc); exc_ex = (cs, L)
    print(json.dumps(dict(weights=[wa, wb, delta], coeffs=[min(coeffs), max(coeffs)], LMAX=LMAX,
                          stats=dict(stats), max_exceptional_l=maxexc, exc_example=exc_ex,
                          nonperiodic=nonper[:5])), flush=True)
