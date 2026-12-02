"""deg X_m (m <= MM) for systems sampled from the weight classes of classify.py,
including every system with a periodic pattern of common factors; test whether the
sequence is a quadratic quasi-polynomial with period T <= 6 from some m0 on."""
import itertools, random, json, sys
import flint
from degx import ctx2, degseq
random.seed(17)
ctx = ctx2(); a, b = ctx.gens()
def monos(wa, wb, w):
    return [a**i * b**j for i in range(w // wa + 1) for j in range(w // wb + 1) if i * wa + j * wb == w]
def qp_fit(seq, maxT=6):
    best = None
    n = len(seq)
    for T in range(1, maxT + 1):
        if n - 3 * T < T + 4: break
        bad = [m for m in range(n - 3 * T) if seq[m + 3*T] - 3*seq[m + 2*T] + 3*seq[m + T] - seq[m] != 0]
        m0 = (max(bad) + 1) if bad else 0
        if n - 3 * T - m0 >= T + 2:
            if best is None or m0 < best[1]:
                best = (T, m0)
    return best
MM = int(sys.argv[1])
classes = [(1, 1, 1, range(-2, 3)), (1, 2, 1, range(-3, 4)), (1, 3, 2, range(-2, 3)),
           (2, 3, 1, range(-3, 4)), (1, 1, 2, range(-1, 2)), (1, 2, 3, range(-1, 2))]
res = []
for (wa, wb, delta, coeffs) in classes:
    m1 = monos(wa, wb, wa + delta); m2 = monos(wa, wb, wb + delta); n1 = len(m1)
    allcs = list(itertools.product(coeffs, repeat=n1 + len(m2)))
    random.shuffle(allcs)
    picked = 0
    for cs in allcs:
        f1 = sum((c * m for c, m in zip(cs[:n1], m1)), ctx.from_dict({}))
        f2 = sum((c * m for c, m in zip(cs[n1:], m2)), ctx.from_dict({}))
        if f1.is_zero() or f2.is_zero() or int(f1.gcd(f2).total_degree()) > 0:
            continue
        s = [int(x) for x in degseq(f1, f2, MM, ctx)]
        fit = qp_fit(s)
        res.append(fit)
        print(json.dumps(dict(w=[wa, wb, delta], cs=cs, seq=s, fit=fit)), flush=True)
        picked += 1
        if picked >= 8: break
print('SUMMARY', res)
