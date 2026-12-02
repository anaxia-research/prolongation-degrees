"""Search homogeneous / weighted homogeneous planar systems with small integer
coefficients for common factors of the top jets A_l, B_l (l <= LMAX), and
classify them as structural (dividing gcd(f1,f2) powers, present for all large l)
or sporadic.  Computations modulo a 61-bit prime."""
import itertools, sys, json, time
import flint
P = 2**61 - 1
ctx = flint.nmod_mpoly_ctx.get(('a', 'b'), modulus=P)
a, b = ctx.gens()

def monos(wa, wb, w):
    return [a**i * b**j for i in range(w // wa + 1) for j in range(w // wb + 1) if i * wa + j * wb == w]

def run(wa, wb, delta, coeffs, LMAX, out):
    m1 = monos(wa, wb, wa + delta)
    m2 = monos(wa, wb, wb + delta)
    n1, n2 = len(m1), len(m2)
    stats = {'systems': 0, 'sporadic_systems': 0, 'multi_sporadic': 0}
    examples = []
    for cs in itertools.product(coeffs, repeat=n1 + n2):
        f1 = sum((c * m for c, m in zip(cs[:n1], m1)), ctx.from_dict({}))
        f2 = sum((c * m for c, m in zip(cs[n1:], m2)), ctx.from_dict({}))
        if f1.is_zero() or f2.is_zero():
            continue
        stats['systems'] += 1
        g0 = f1.gcd(f2)
        A, B = a, b
        degs = []
        for l in range(1, LMAX + 1):
            A = A.derivative(0) * f1 + A.derivative(1) * f2
            B = B.derivative(0) * f1 + B.derivative(1) * f2
            if A.is_zero() or B.is_zero():
                degs.append(-1)
                break
            g = A.gcd(B)
            degs.append(int(g.total_degree()))
        # structural part: eventual value pattern; sporadic = l where gcd degree exceeds the
        # minimum over later l (heuristic: compare with value at LMAX and neighbours)
        tail = degs[-6:]
        if all(d == 0 for d in degs):
            continue
        # detect isolated bumps: l with degs[l] > 0 while gcd(f1,f2) = 1 and degs eventually 0
        if g0.total_degree() == 0 and all(d == 0 for d in tail):
            spor = [l + 1 for l, d in enumerate(degs) if d > 0]
            stats['sporadic_systems'] += 1
            if len(spor) >= 2:
                stats['multi_sporadic'] += 1
            if len(examples) < 15 or len(spor) >= 2:
                examples.append((str(f1), str(f2), spor, degs[:12]))
    out.write(json.dumps({'weights': [wa, wb, delta], 'coeffs': list(coeffs), 'LMAX': LMAX,
                          'stats': stats}) + '\n')
    for e in examples:
        out.write('  ' + json.dumps(e) + '\n')
    out.flush()

if __name__ == '__main__':
    LMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    with open('search_sporadic.out', 'w') as out:
        t = time.time()
        run(1, 1, 1, range(-2, 3), LMAX, out)      # homogeneous quadratic
        out.write(f'time {time.time()-t:.1f}\n'); out.flush()
        run(1, 2, 1, range(-3, 4), LMAX, out)      # weights (1,2), delta 1
        run(2, 3, 1, range(-3, 4), LMAX, out)      # weights (2,3), delta 1
        run(1, 1, 2, range(-1, 2), LMAX, out)      # homogeneous cubic, coeffs -1..1
        out.write(f'time {time.time()-t:.1f}\n')
