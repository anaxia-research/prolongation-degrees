"""Small black-and-white figures for the paper (vector PDF)."""
import numpy as np, sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 7, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                     'xtick.major.size': 2, 'ytick.major.size': 2, 'pdf.fonttype': 42,
                     'mathtext.fontset': 'cm'})
MD = {'Creator': None, 'Producer': None, 'CreationDate': None}
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'paper', 'figures') + os.sep
W, H = 1.9, 1.65   # inches per panel

# (a) loss table for (p,q)=(3,4)
p, q, c = 3, 4, 11
fig, ax = plt.subplots(figsize=(W, H))
vals = np.array([[c*(r*(p-r)/(p+1) + s*(q-s)/(q+1)) for r in range(p+1)] for s in range(q+1)])
ax.imshow(vals, cmap='Greys', vmin=0, vmax=vals.max()*1.6, origin='lower', aspect='auto')
for s in range(q+1):
    for r in range(p+1):
        ax.text(r, s, f'{vals[s, r]:.1f}', ha='center', va='center', fontsize=6)
ax.set_xticks(range(p+1)); ax.set_yticks(range(q+1))
ax.set_xlabel(r'$r\equiv m\ (4)$', labelpad=1); ax.set_ylabel(r'$s\equiv m\ (5)$', labelpad=1)
fig.tight_layout(pad=0.2); fig.savefig(OUT + 'loss.pdf', metadata=MD); plt.close(fig)

# (b) interlacing zeros for (p,q)=(2,3), l=3..9 (x = u^3 on the arc)
u, v = sp.symbols('u v')
p, q = 2, 3; N, M = p+1, q+1
def Xop(h):
    return sp.expand(v**q/N*sp.diff(h, u) - u**p/M*sp.diff(h, v))
def arcpoly(H):
    # H = u^rho v^sigma * form(u^N, v^M); return polynomial in x after x=u^N, v^M=1-x
    P = sp.Poly(H, u, v)
    terms = P.terms()
    rho = min(i for (i, j), _ in terms); sig = min(j for (i, j), _ in terms)
    x = sp.Symbol('x')
    F = sum(cf * x**((i-rho)//N) * (1-x)**((j-sig)//M) for (i, j), cf in terms)
    return sp.Poly(sp.expand(F), x)
def zeros01(Pl):
    r = [complex(z) for z in sp.Poly(Pl).nroots(n=30, maxsteps=200)] if Pl.degree() > 0 else []
    return sorted(z.real for z in r if abs(z.imag) < 1e-9 and -1e-12 < z.real < 1+1e-12)
Phi, Psi = v, u
rows = []
for l in range(0, 10):
    if l >= 3:
        rows.append((l, zeros01(arcpoly(Phi)), zeros01(arcpoly(Psi))))
    Phi, Psi = Xop(Phi), Xop(Psi)
fig, ax = plt.subplots(figsize=(W, H))
for (l, zf, zg) in rows:
    ax.plot([0, 1], [l, l], color='0.7', lw=0.4)
    ax.plot(zf, [l]*len(zf), 'o', ms=2.6, mfc='black', mec='black', mew=0.4)
    ax.plot(zg, [l]*len(zg), 'o', ms=2.6, mfc='white', mec='black', mew=0.5)
ax.set_xlim(-0.03, 1.03); ax.set_ylim(2.4, 9.6)
ax.set_xticks([0, 0.5, 1]); ax.set_yticks(range(3, 10))
ax.set_xlabel(r'$x=u^{3}$', labelpad=1); ax.set_ylabel(r'$l$', labelpad=1)
fig.tight_layout(pad=0.2); fig.savefig(OUT + 'interlace.pdf', metadata=MD); plt.close(fig)
print('interlace rows', [(l, len(a), len(b)) for l, a, b in rows])

# (c) Newton polygons at [0:1:0] for (p,q)=(2,3), m=4 (from the paper's figure data)
fpts = [(0, 1), (0, 4), (4, 0), (4, 3), (4, 6), (5, 2), (5, 5), (9, 1), (9, 4), (10, 0), (10, 3)]
gpts = [(0, 2), (0, 5), (5, 0), (5, 3), (5, 6), (6, 2), (6, 5), (10, 1), (10, 4), (11, 0), (11, 3)]
fig, ax = plt.subplots(figsize=(W, H))
ax.plot(*zip(*fpts), 'o', ms=3, mfc='white', mec='black', mew=0.5, ls='none')
ax.plot(*zip(*gpts), 's', ms=2.4, mfc='black', mec='black', ls='none')
ax.plot([0, 4], [1, 0], 'k-', lw=0.8); ax.plot([0, 5], [2, 0], 'k--', lw=0.8)
ax.set_xlim(-0.6, 11.8); ax.set_ylim(-0.6, 6.6)
ax.set_xticks([0, 4, 5, 10]); ax.set_yticks([0, 1, 2, 4, 6])
ax.set_xlabel(r'$e$', labelpad=1); ax.set_ylabel(r'$j$', labelpad=1)
fig.tight_layout(pad=0.2); fig.savefig(OUT + 'newton.pdf', metadata=MD); plt.close(fig)

# (d) Taylor supports of the solution through (0,1) for a'=a^2+b^2, b'=-ab
import flint
Zc = flint.fmpz_mpoly_ctx.get(('a','b')); fa,fb = Zc.gens()
g1=fa**2+fb**2; g2=-fa*fb
A,B=fa,fb; Sa=[];Sb=[]
for i in range(0,21):
    Sa.append(int(A(0,1))!=0); Sb.append(int(B(0,1))!=0)
    A=A.derivative(0)*g1+A.derivative(1)*g2; B=B.derivative(0)*g1+B.derivative(1)*g2
fig, ax = plt.subplots(figsize=(W, H))
for y,S in ((1,Sa),(0,Sb)):
    xs=list(range(21))
    ax.plot([x for x in xs if S[x]],[y]*sum(S),'o',ms=2.6,mfc='black',mec='black',mew=0.4,ls='none')
    ax.plot([x for x in xs if not S[x]],[y]*(21-sum(S)),'o',ms=2.6,mfc='white',mec='black',mew=0.4,ls='none')
for l in range(3,21,4):
    ax.axvline(l,color='0.75',lw=0.5,zorder=0)
ax.set_yticks([0,1]); ax.set_yticklabels([r'$b_i$',r'$a_i$'])
ax.set_xticks([0,3,7,11,15,19]); ax.set_xlabel(r'$i$',labelpad=1)
ax.set_ylim(-0.7,1.7); ax.set_xlim(-0.8,20.8)
fig.tight_layout(pad=0.2); fig.savefig(OUT + 'lacunae.pdf', metadata=MD); plt.close(fig)

# (e) Newton polygons at [0:1] for a'=a^2, b'=c ab, c generic, m=5 (l=6)
l = 6
fig, ax = plt.subplots(figsize=(W, H))
common = [(l-j, j+1) for j in range(l)] + [(l-j, j) for j in range(l)] + [(l+1, 0)]
ax.plot(*zip(*common), 'o', ms=1.8, color='0.45', ls='none')
ax.plot([0], [l+1], 'o', ms=3, mfc='white', mec='black', mew=0.6)
ax.plot([0], [l], 's', ms=2.6, mfc='black', mec='black')
ax.plot([0, 1, l], [l+1, l-1, 0], 'k-', lw=0.8)
ax.plot([0, l], [l, 0], 'k--', lw=0.8)
ax.set_xlim(-0.5, l+1.6); ax.set_ylim(-0.5, l+1.6)
ax.set_xticks(range(0, l+2, 2)); ax.set_yticks(range(0, l+2, 2))
ax.set_xlabel(r'$e$', labelpad=1); ax.set_ylabel(r'$\nu$', labelpad=1)
fig.tight_layout(pad=0.2); fig.savefig(OUT + 'family_newton.pdf', metadata=MD); plt.close(fig)

# (f) degrees for x1'=x1^2, x2'=-k x1 x2 (k=6) against 2m+3
k = 6; ms = np.arange(0, 15)
fig, ax = plt.subplots(figsize=(W, H))
ax.plot(ms, 2*ms+3, color='0.6', lw=0.6, ls='--')
ax.plot(ms, [m+2+min(m+1, k) for m in ms], 'o-', color='black', ms=2.2, lw=0.6)
ax.set_xlabel(r'$m$', labelpad=1); ax.set_ylabel(r'$\deg X_m$', labelpad=1)
ax.set_xticks([0, 5, 10, 14])
fig.tight_layout(pad=0.2); fig.savefig(OUT + 'family_degrees.pdf', metadata=MD); plt.close(fig)
print('done')
