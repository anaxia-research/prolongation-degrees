import random
from degx import ctx2, degseq
random.seed(3)
ctx=ctx2(); a,b=ctx.gens()
M=14
for c in [5, 2, 1, 0, -1, -2, -3, -5, -8]:
    s=degseq(a**2, c*a*b, M, ctx)
    k=-c
    pred=[ (2*m+3) if c>0 else (m+2+min(m+1,k)) for m in range(M+1)]
    print(c, s, s==pred)
# sporadic example
s=degseq(a**2+b**2, a**2, 30, ctx); print('a^2+b^2,a^2', s, [ (m+2)**2-s[m] for m in range(31)])
