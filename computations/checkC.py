"""Check the local formula (weighted Bezout minus Newton numbers at the points at
infinity) against direct degree computations, for weighted homogeneous planar systems."""
import random, sys
from fractions import Fraction as Fr
import flint
from degx import ctx2, degseq
random.seed(23)
Z = flint.fmpz_mpoly_ctx.get(('a', 'b'))
a, b = Z.gens()

def mult(phi, J):
    if J.is_zero():
        return 10**9
    k = 0
    while True:
        q, r = divmod(J, phi)
        if not r.is_zero():
            return int(k)
        J = q; k += 1

def lower_hull(pts):
    pts = sorted(set(pts))
    # keep column minima
    best = {}
    for e, v in pts:
        best[e] = min(v, best.get(e, 10**9))
    P = sorted(best.items())
    hull = []
    for p in P:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    # truncate at first point with v = 0 (convenient polygon)
    out = []
    for p in hull:
        out.append(p)
        if p[1] == 0:
            break
    return out

def newton_number(Hf, Pg):
    # sum over edges of N(f): (vertical length) * min over g-points of (e + v*sigma)
    tot = Fr(0)
    for (e1, v1), (e2, v2) in zip(Hf, Hf[1:]):
        h = v1 - v2
        sigma = Fr(int(e2 - e1), int(h))
        tot += h * min(e + v * sigma for e, v in Pg)
    return tot

def wt(J, wa, wb):
    (i, j) = J.monoms()[0]; i, j = int(i), int(j)
    return i * wa + j * wb

def predict(f1, f2, wa, wb, delta, L):
    A, B = [a], [b]
    for _ in range(L + 1):
        A.append(A[-1].derivative(0) * f1 + A[-1].derivative(1) * f2)
        B.append(B[-1].derivative(0) * f1 + B[-1].derivative(1) * f2)
    preds = []
    for l in range(1, L + 2):
        WA, WB = wa + l * delta, wb + l * delta
        bez = Fr(WA * WB, wa * wb)
        g = A[l].gcd(B[l])
        loss = Fr(0)
        if g.total_degree() > 0:
            _, facs = g.factor()
            for phi, _e in facs:
                Js = [(None, 0)] + [(A[j], wt(A[j], wa, wb)) for j in range(l)] + [(B[j], wt(B[j], wa, wb)) for j in range(l)]
                nu = lambda J: 0 if J is None else mult(phi, J)
                Pf = [(WA - w, nu(J)) for J, w in Js] + [(0, mult(phi, A[l]))]
                Pg = [(WB - w, nu(J)) for J, w in Js] + [(0, mult(phi, B[l]))]
                Hf = lower_hull(Pf)
                ell = newton_number(Hf, lower_hull(Pg))
                ma = phi.monoms()
                if phi == b or phi == -b:
                    w = Fr(1, wa)
                elif phi == a or phi == -a:
                    w = Fr(1, wb)
                else:
                    w = Fr(wt(phi, wa, wb), wa * wb)   # number of geometric points
                loss += w * ell
        preds.append(bez - loss)
    return preds

if __name__ == '__main__':
    C = ctx2(); ca, cb = C.gens()
    tests = [
        ('F_{2,3}', b**2, a**3, 3, 4, 5, cb**2, ca**3),
        ('F_{3,4}', b**3, a**4, 4, 5, 11, cb**3, ca**4),
        ('a^2+b^2,-ab', a**2 + b**2, -a * b, 1, 1, 1, ca**2 + cb**2, -ca * cb),
        ('period3', -a**2 - 2*a*b - 2*b**2, -2*a**2 + 2*a*b + b**2, 1, 1, 1, -ca**2 - 2*ca*cb - 2*cb**2, -2*ca**2 + 2*ca*cb + cb**2),
        ('a^2+b^2,a^2', a**2 + b**2, a**2, 1, 1, 1, ca**2 + cb**2, ca**2),
        ('w12 -b, -a^3', -b, -a**3, 1, 2, 1, -cb, -ca**3),
        ('w12 -3a^2-3b,-3a^3-? ', -3*a**2 - 3*b, 3*a**3 - 3*a*b, 1, 2, 1, -3*ca**2 - 3*cb, 3*ca**3 - 3*ca*cb),
        ('w13 -a^3-b, -a^5-a^2b', -a**3 - b, -a**5 - a**2*b, 1, 3, 2, -ca**3 - cb, -ca**5 - ca**2*cb),
        ('cubic -b^3,-a^3', -b**3, -a**3, 1, 1, 2, -cb**3, -ca**3),
        ('w12 d3 -a^4-b^2, -a^3 b', -a**4 - b**2, -a**3*b, 1, 2, 3, -ca**4 - cb**2, -ca**3*cb),
    ]
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    for name, f1, f2, wa, wb, de, g1, g2 in tests:
        pr = predict(f1, f2, wa, wb, de, L)
        ds = [int(x) for x in degseq(g1, g2, L, C)]
        ok = all(pr[m] == ds[m] for m in range(L + 1))
        print(f'{name:28s} ok={ok} deg={ds[:14]}', '' if ok else f' pred={[str(x) for x in pr[:14]]}', flush=True)
