"""Degree of the prolongation X_m of a planar polynomial system x1'=f1, x2'=f2.

deg X_m = number of common zeros in K^2 of two generic elements of
span(1, A_l, B_l : 0<=l<=m+1), A_l = D^l(a), B_l = D^l(b), D = f1 d/da + f2 d/db.
Computed modulo a large prime with random coefficients; the count is the degree
in a of Res_b(F,G) after a random shear a -> a + t b that makes F monic in b.
"""
import random
import sys
import flint

P = 2**61 - 1  # prime


def ctx2():
    return flint.nmod_mpoly_ctx.get(('a', 'b'), modulus=P)


def jets(f1, f2, L, ctx):
    a, b = ctx.gens()
    A = [a]
    B = [b]
    for _ in range(L):
        A.append(A[-1].derivative(0) * f1 + A[-1].derivative(1) * f2)
        B.append(B[-1].derivative(0) * f1 + B[-1].derivative(1) * f2)
    return A, B


def rnd():
    return random.randrange(1, P)


def count_zeros(F, G, ctx):
    a, b = ctx.gens()
    t = rnd()
    s = rnd()
    # shear and translate
    Fs = F.compose(a + t * b + s, b)
    Gs = G.compose(a + t * b + s, b)
    R = Fs.resultant(Gs, 'b')
    if R.is_zero():
        return None
    return R.degrees()[0]


def degX(f1, f2, m, ctx, A=None, B=None, trials=1):
    if A is None:
        A, B = jets(f1, f2, m + 1, ctx)
    gens = [ctx.from_dict({(0, 0): 1})] + A[:m + 2] + B[:m + 2]
    best = None
    for _ in range(trials):
        F = sum((rnd() * g for g in gens), ctx.from_dict({}))
        G = sum((rnd() * g for g in gens), ctx.from_dict({}))
        c = count_zeros(F, G, ctx)
        best = c if best is None else max(best, c)
    return best


def degseq(f1, f2, M, ctx, trials=1):
    A, B = jets(f1, f2, M + 1, ctx)
    return [degX(f1, f2, m, ctx, A, B, trials) for m in range(M + 1)]


if __name__ == '__main__':
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    ctx = ctx2()
    a, b = ctx.gens()
    for (p, q) in [(2, 2), (3, 3), (2, 3), (1, 2), (1, 3), (1, 1), (2, 1)]:
        print((p, q), degseq(b**p, a**q, 8, ctx))
