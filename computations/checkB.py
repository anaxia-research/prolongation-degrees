import flint
ctx = flint.fmpz_mpoly_ctx.get(('a','b'))
a,b = ctx.gens()
bad=[]
for (p,q) in [(1,2),(2,1),(1,3),(3,1),(1,4),(1,5),(2,2),(2,3),(3,5),(1,1)]:
    A,B=a,b
    for l in range(1,26):
        A = A.derivative(0)*b**p + A.derivative(1)*a**q
        B = B.derivative(0)*b**p + B.derivative(1)*a**q
        g = A.gcd(B)
        r=(l-1)%(p+1); s=(l-1)%(q+1)
        ea=(q-s)*(1 if s>=1 else 0); eb=(p-r)*(1 if r>=1 else 0)
        pred = a**ea*b**eb
        # normalise sign
        if g!=pred and g!=-pred:
            bad.append((p,q,l,str(g)))
print('Theorem B mismatches:', bad)
