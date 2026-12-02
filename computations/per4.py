import itertools, flint, random
from degx import degseq
P=2**61-1
ctx=flint.nmod_mpoly_ctx.get(('a','b'),modulus=P); a,b=ctx.gens()
ms=[a**2,a*b,b**2]
found={}
for cs in itertools.product(range(-2,3),repeat=6):
    f1=sum((c*m for c,m in zip(cs[:3],ms)),ctx.from_dict({})); f2=sum((c*m for c,m in zip(cs[3:],ms)),ctx.from_dict({}))
    if f1.is_zero() or f2.is_zero() or int(f1.gcd(f2).total_degree())>0: continue
    A,B=a,b; ls=[]
    for l in range(1,16):
        A=A.derivative(0)*f1+A.derivative(1)*f2; B=B.derivative(0)*f1+B.derivative(1)*f2
        if int(A.gcd(B).total_degree())>0: ls.append(l)
    key=tuple(ls)
    if key and key not in found:
        found[key]=(cs,)
for k,v in sorted(found.items()):
    print(k, v)
