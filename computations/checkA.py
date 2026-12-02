import random, sys
from fractions import Fraction as Fr
from degx import ctx2, degseq
random.seed(7)
def thmA(p,q,m):
    c=p*q-1; r=m%(p+1); s=m%(q+1)
    v=Fr((p*(q+1)+m*c)*(q*(p+1)+m*c),(p+1)*(q+1))-c*(Fr(r*(p-r),p+1)+Fr(s*(q-s),q+1))
    assert v.denominator==1
    return int(v)
ctx=ctx2(); a,b=ctx.gens()
M=int(sys.argv[1]) if len(sys.argv)>1 else 20
bad=[]
for (p,q) in [(1,1),(1,2),(2,1),(1,3),(3,1),(1,4),(1,5),(1,6),(1,7),(1,8),(2,2),(2,3),(3,4),(2,5)]:
    seq=degseq(b**p,a**q,M,ctx)
    ok=all(seq[m]==thmA(p,q,m) for m in range(M+1))
    print((p,q),ok,seq[:12])
    if not ok: bad.append((p,q))
print("bad",bad)
