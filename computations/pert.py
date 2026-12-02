import random
from fractions import Fraction as Fr
from degx import ctx2, degseq
random.seed(5)
ctx=ctx2(); a,b=ctx.gens()
def thmA(p,q,m):
    c=p*q-1; r=m%(p+1); s=m%(q+1)
    return int(Fr((p*(q+1)+m*c)*(q*(p+1)+m*c),(p+1)*(q+1))-c*(Fr(r*(p-r),p+1)+Fr(s*(q-s),q+1)))
M=36
for name,(f1,f2,p,q) in {'b^2, a^3+a':(b**2,a**3+a,2,3), 'b^2+1, a^3':(b**2+1,a**3,2,3),'b^2+a, a^3':(b**2+a,a**3,2,3),
                    'b^2, a^3+b':(b**2,a**3+b,2,3),'b^2+b,a^3':(b**2+b,a**3,2,3),'b^2,a^3+a^2':(b**2,a**3+a**2,2,3),
                    'b^3, a^3+a':(b**3,a**3+a,3,3), 'b^2, a^2+1':(b**2,a**2+1,2,2)}.items():
    s=degseq(f1,f2,M,ctx)
    d=[s[m]-thmA(p,q,m) for m in range(M+1)]
    print(name, 'diff from monomial:', d, flush=True)
