"""Check Theorem 7.4 (gap form) against direct degree counts.
Points at infinity are roots of the gcd of A_l, B_l, found modulo a prime where they split;
Taylor supports S_a, S_b are computed by evaluating A_i, B_i at the point modulo that prime."""
import random, sys
from fractions import Fraction as Fr
import flint
from degx import ctx2, degseq
from checkC import lower_hull, newton_number
random.seed(5)
Zc = flint.fmpz_mpoly_ctx.get(('a', 'b')); a, b = Zc.gens()

def roots_mod(poly_coeffs, P):
    f = flint.nmod_poly(poly_coeffs, P)
    return [int(r) for r, e in f.roots()]

def theorem74(f1, f2, wa, wb, de, L, P=2**61 - 1):
    A, B = [a], [b]
    for _ in range(L + 40):
        A.append(A[-1].derivative(0) * f1 + A[-1].derivative(1) * f2)
        B.append(B[-1].derivative(0) * f1 + B[-1].derivative(1) * f2)
    out = []
    for l in range(1, L + 2):
        bez = Fr((wa + l * de) * (wb + l * de), wa * wb)
        g = A[l].gcd(B[l]); loss = Fr(0)
        if g.total_degree() > 0:
            pts = []   # (a0, b0, eps)
            _, facs = g.factor()
            for phi, _e in facs:
                if phi == b or phi == -b:
                    pts.append((1, 0, wa, P))
                elif phi == a or phi == -a:
                    pts.append((0, 1, wb, P))
                else:
                    # dehomogenise at a=1: polynomial in b
                    d = {}
                    for (i, j), c in zip(phi.monoms(), phi.coeffs()):
                        d[int(j)] = int(c)
                    co = [d.get(k, 0) for k in range(max(d) + 1)]
                    import sympy
                    Pq = P
                    while True:
                        rts = [r for r in roots_mod(co, Pq) if r != 0]
                        if len(rts) == max(d) - min(d): break
                        Pq = int(sympy.prevprime(Pq))
                    # each geometric point has wa preimages b0 (orbit of mu_wa); count points = len/wa
                    assert len(rts) % wa == 0 and len(rts) == (max(d) - min(d)), (co, len(rts))
                    seen = set()
                    for r in rts:
                        key = pow(r, wa, Pq)
                        if key in seen: continue
                        seen.add(key); pts.append((1, r, 1, Pq))
            for (a0, b0, eps, Pq) in pts:
                ev = lambda J: int(J(a0, b0)) % P if False else int(flint.nmod_mpoly_ctx.get(('a','b'), modulus=Pq).from_dict({k: int(v) % Pq for k, v in J.to_dict().items()})(a0, b0))
                Sa = [i for i in range(l + 40) if ev(A[i]) != 0]
                Sb = [i for i in range(l + 40) if ev(B[i]) != 0]
                assert l not in Sa and l not in Sb
                u = min(i for i in Sa if i >= l) - l; t = l - max(i for i in Sa if i <= l)
                u2 = min(i for i in Sb if i >= l) - l; t2 = l - max(i for i in Sb if i <= l)
                Df = [(0, u), (min(t * de, wa - wb + t2 * de), 0)] + ([(wa - wb + de, u2 + 1)] if t2 >= 2 else [])
                Dg = [(0, u2), (min(t2 * de, wb - wa + t * de), 0)] + ([(wb - wa + de, u + 1)] if t >= 2 else [])
                loss += newton_number(lower_hull(Df), lower_hull(Dg)) / eps
        out.append(bez - loss)
    return out

if __name__ == '__main__':
    C = ctx2(); ca, cb = C.gens()
    tests = [
        ('F_{2,3}', b**2, a**3, 3, 4, 5, cb**2, ca**3),
        ('F_{3,4}', b**3, a**4, 4, 5, 11, cb**3, ca**4),
        ('F_{2,2}', b**2, a**2, 1, 1, 1, cb**2, ca**2),
        ('a^2+b^2,-ab', a**2 + b**2, -a * b, 1, 1, 1, ca**2 + cb**2, -ca * cb),
        ('period3', -a**2 - 2*a*b - 2*b**2, -2*a**2 + 2*a*b + b**2, 1, 1, 1, -ca**2 - 2*ca*cb - 2*cb**2, -2*ca**2 + 2*ca*cb + cb**2),
        ('a^2+b^2,a^2', a**2 + b**2, a**2, 1, 1, 1, ca**2 + cb**2, ca**2),
        ('cubic -b^3,-a^3', -b**3, -a**3, 1, 1, 2, -cb**3, -ca**3),
        ('w12 d3 -a^4-b^2,-a^3b', -a**4 - b**2, -a**3*b, 1, 2, 3, -ca**4 - cb**2, -ca**3*cb),
    ]
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    for name, f1, f2, wa, wb, de, g1, g2 in tests:
        pr = theorem74(f1, f2, wa, wb, de, L)
        ds = [int(x) for x in degseq(g1, g2, L, C)]
        ok = all(pr[m] == ds[m] for m in range(L + 1))
        print(f'{name:26s} ok={ok}', '' if ok else f'deg={ds} pred={[str(x) for x in pr]}', flush=True)
