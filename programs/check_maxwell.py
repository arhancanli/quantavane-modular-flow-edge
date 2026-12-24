# Exact tests for Theorem D (Maxwell field, D = 4). Python standard library only, rational arithmetic.
# Part 1: Lemma 20 (helicity projections, second derivatives in momentum space), at rational momenta with rational norm.
# Part 2: independent of part 1. First-order change of the vacuum two-point functions at two different points x, y in position space,
#         for a flow with a quadratic lapse and for a shift on a bent slice. It must vanish exactly for multiples of the unit matrix.
# Controls: statements that must come out wrong. The last line is RESULT ALL CHECKS PASSED, or the number of checks that did not pass.
import sys
bad_count=0
def check(name,ok):
    global bad_count
    print(('ok   ' if ok else 'BAD  ')+name)
    if not ok: bad_count+=1
from fractions import Fraction as Fr
from itertools import product
class C:  # Gaussian rationals
    __slots__=('r','i')
    def __init__(s,r,i=0): s.r=Fr(r); s.i=Fr(i)
    def __add__(s,o): return C(s.r+o.r,s.i+o.i)
    def __sub__(s,o): return C(s.r-o.r,s.i-o.i)
    def __mul__(s,o): return C(s.r*o.r-s.i*o.i,s.r*o.i+s.i*o.r)
    def conj(s): return C(s.r,-s.i)
    def zero(s): return s.r==0 and s.i==0
    def __eq__(s,o): return s.r==o.r and s.i==o.i
Z=C(0)
# jets: dict of exponent triple -> C, total degree <=2
D=[e for e in product(range(3),repeat=3) if sum(e)<=2]
def jmul(a,b):
    r={}
    for x,u in a.items():
        for y,v in b.items():
            e=tuple(p+q for p,q in zip(x,y))
            if sum(e)<=2: r[e]=r.get(e,Z)+u*v
    return r
def jadd(a,b,s=1):
    r=dict(a)
    for y,v in b.items(): r[y]=r.get(y,Z)+C(s)*v
    return r
def const(c): return {(0,0,0):c}
E=[(1,0,0),(0,1,0),(0,0,1)]
def eps(i,j,k): return (i-j)*(j-k)*(k-i)//2
def helicity(k,n):  # k rational vector with rational norm n
    assert sum(x*x for x in k)==n*n
    kj=[{(0,0,0):C(k[i]),E[i]:C(1)} for i in range(3)]
    # 1/|k| jet: |k|^2 = n^2(1+u), (1+u)^(-1/2) = 1-u/2+3u^2/8
    q={}
    for i in range(3): q=jadd(q,jmul(kj[i],kj[i]))
    u={e:v*C(Fr(1)/(n*n)) for e,v in q.items()}; u[(0,0,0)]=Z
    inv=jadd(jadd(const(C(1)),u,Fr(-1,2)),jmul(u,u),Fr(3,8)); inv={e:v*C(Fr(1)/n) for e,v in inv.items()}
    kh=[jmul(x,inv) for x in kj]
    def P(h):
        M=[[None]*3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                t=const(C(1 if i==j else 0)); t=jadd(t,jmul(kh[i],kh[j]),-1)
                for l in range(3):
                    if eps(i,l,j): t={**t}; t=jadd(t,jmul(const(C(0,h*eps(i,l,j))),kh[l]))
                M[i][j]={e:v*C(Fr(1,2)) for e,v in t.items()}
        return M
    Pp,Pm=P(1),P(-1)
    at=lambda M:[[M[i][j].get((0,0,0),Z) for j in range(3)] for i in range(3)]
    mm=lambda A,B:[[sum((A[i][l]*B[l][j] for l in range(3)),Z) for j in range(3)] for i in range(3)]
    p,m=at(Pp),at(Pm); assert mm(p,p)==p and mm(p,m)==[[Z]*3]*3
    # curl symbol i[k]x must be +n on p
    d1=lambda a:[[Pp[i][j].get(E[a],Z) for j in range(3)] for i in range(3)]
    def d2(a,b):
        e=tuple(x+y for x,y in zip(E[a],E[b])); f=C(2 if a==b else 1)
        return [[Pp[i][j].get(e,Z)*f for j in range(3)] for i in range(3)]
    ok1=all(x.zero() for a in range(3) for r in mm(mm(m,d1(a)),p) for x in r)
    # expected matrix (i,j): -conj(e)_i e_a e_b conj(e)_j/|k|^2, where p_ij = e_i conj(e)_j
    ok2=True; S=[[Z]*3 for _ in range(3)]; T=[[Z]*3 for _ in range(3)]
    for a in range(3):
        for b in range(3):
            L=mm(mm(m,d2(a,b)),p)
            for i in range(3):
                for j in range(3):
                    if not (L[i][j]+p[a][i]*p[b][j]*C(Fr(1)/(n*n))).zero(): ok2=False
                    if a==b: S[i][j]=S[i][j]+L[i][j]
                    if a==b==0: T[i][j]=T[i][j]+L[i][j]
    ok3=all(x.zero() for r in S for x in r); ctl=any(not x.zero() for r in T for x in r)
    return ok1,ok2,ok3,ctl

pts=[((1,2,2),3),((2,3,6),7),((-4,4,7),9),((6,-2,3),7),((3,0,4),5),((12,-15,16),25)]
res=[helicity([Fr(x) for x in k],Fr(n)) for k,n in pts]
check('P_- (d_a P_+) P_+ = 0 at 6 momenta',all(r[0] for r in res))
check('P_- (d_a d_b P_+) P_+ = - conj(e) e_a e_b conj(e)^T/|k|^2 at 6 momenta',all(r[1] for r in res))
check('contraction with the unit matrix gives 0',all(r[2] for r in res))
check('control: contraction with diag(1,0,0) does not give 0',all(r[3] for r in res))

from fractions import Fraction as Q
from itertools import product, combinations
import random
random.seed(7)
def dg(n,r):   # returns g2[a][b], g3[a][b][c] divided by the common factor r^{-(n-1)-6} (so rational)
    m=n-1; s=sum(x*x for x in r); d=lambda a,b:1 if a==b else 0
    R=range(n)
    g2=[[ (-m*d(a,b)*s**2+m*(m+2)*r[a]*r[b]*s) for b in R] for a in R]
    g3=[[[ (m*(m+2)*s*(d(a,b)*r[c]+d(a,c)*r[b]+d(b,c)*r[a]) - m*(m+2)*(m+4)*r[a]*r[b]*r[c]) for c in R] for b in R] for a in R]
    return g2,g3
def corr(n,r):
    g2,g3=dg(n,r); R=range(n); d=lambda a,b:1 if a==b else 0
    l2=sum(g2[a][a] for a in R); l3=[sum(g3[a][a][c] for a in R) for c in R]
    EE=lambda i,j: g2[i][j]-d(i,j)*l2
    dEE=lambda c,i,j: g3[i][j][c]-d(i,j)*l3[c]
    FF=lambda i,j,k,l: -(g2[i][k]*d(j,l)-g2[i][l]*d(j,k)-g2[j][k]*d(i,l)+g2[j][l]*d(i,k))
    dFF=lambda c,i,j,k,l: -(g3[i][k][c]*d(j,l)-g3[i][l][c]*d(j,k)-g3[j][k][c]*d(i,l)+g3[j][l][c]*d(i,k))
    return EE,dEE,FF,dFF
def defect_N(n,x,y,N,dN):   # list over (i;k<l) of d/ds <E_i(x)F_kl(y)>
    R=range(n); r=[a-b for a,b in zip(x,y)]; EE,dEE,FF,dFF=corr(n,r)
    out=[]
    for i in R:
        for k,l in combinations(R,2):
            t=sum(dN(x)[a]*FF(a,i,k,l)+N(x)*dFF(a,a,i,k,l) for a in R)
            t+= dN(y)[k]*EE(i,l)-N(y)*dEE(k,i,l) - dN(y)[l]*EE(i,k)+N(y)*dEE(l,i,k)
            out.append(t)
    return out
def defect_b(n,x,y,b,db):   # d/ds <E_i(x)E_j(y)> for n=3: E is a divergence-free vector density
    R=range(n); r=[p-q for p,q in zip(x,y)]; EE,dEE,_,_=corr(n,r)
    bx,by,Dx,Dy=b(x),b(y),db(x),db(y); dv=sum(Dx[a][a]+Dy[a][a] for a in R)
    return [sum((bx[c]-by[c])*dEE(c,i,j)-EE(c,j)*Dx[c][i]-EE(i,c)*Dy[c][j] for c in R)+dv*EE(i,j) for i in R for j in R]
def rank(M):
    M=[r[:] for r in M]; rk=0
    for c in range(len(M[0])):
        p=next((i for i in range(rk,len(M)) if M[i][c]!=0),None)
        if p is None: continue
        M[rk],M[p]=M[p],M[rk]
        for i in range(rk+1,len(M)):
            if M[i][c]!=0:
                f=M[i][c]/M[rk][c]; M[i]=[u-f*v for u,v in zip(M[i],M[rk])]
        rk+=1
        if rk==len(M): break
    return rk
rq=lambda:Q(random.randint(-9,9),random.randint(1,5))
def points(n,m): return [([rq() for _ in range(n)],[rq() for _ in range(n)]) for _ in range(m)]
expect={2:(3,False),3:(5,True),4:(10,False)}
for n in (2,3,4):
    P=points(n,4); R=range(n); basis=[(a,b) for a in R for b in R if a<=b]
    aff=[(lambda x:Q(1),lambda x:[Q(0)]*n)]+[((lambda x,a=a:x[a]),(lambda x,a=a:[Q(int(c==a)) for c in R])) for a in R]
    z=all(v==0 for N,dN in aff for x,y in P for v in defect_N(n,x,y,N,dN))
    def quad(a,b):
        N=lambda x:x[a]*x[b]
        def dN(x):
            v=[Q(0)]*n; v[a]+=x[b]; v[b]+=x[a]; return v
        return N,dN
    rows=[[v for x,y in P for v in defect_N(n,x,y,*quad(a,b))] for a,b in basis]
    tr=[sum(rows[basis.index((a,a))][q] for a in R) for q in range(len(rows[0]))]
    # multiplier: defect of a quadratic lapse is translation invariant
    x,y=P[0]; c=[rq() for _ in R]; ti=all(defect_N(n,x,y,*quad(a,b))==defect_N(n,[p+q for p,q in zip(x,c)],[p+q for p,q in zip(y,c)],*quad(a,b)) for a,b in basis)
    check(f'D={n+1}: affine lapse leaves the two-point functions invariant',z)
    check(f'D={n+1}: quadratic lapse, rank {expect[n][0]} of {len(basis)}; unit matrix gives 0: {expect[n][1]}',rank(rows)==expect[n][0] and all(v==0 for v in tr)==expect[n][1])
    check(f'D={n+1}: the change depends on x-y only',ti)
# n=3 shift on the bent slice: b~ = b (Z1)^2 - [K(Z,Z)/2 e_1 - Z1 K Z] (kappa=1), parameters K(6), b(3); e = K + sym(e_1 b)
n=3; R=range(3); P=points(3,4); sym=[(a,b) for a in R for b in R if a<=b]
def shift(K,bb):
    def b(z):
        KZ=[sum(K[a][c]*z[c] for c in R) for a in R]; q=sum(z[a]*KZ[a] for a in R)
        return [bb[a]*z[0]**2-(Q(1,2)*q*int(a==0)-z[0]*KZ[a]) for a in R]
    def db(z):  # db[c][a]=d_c b_a
        KZ=[sum(K[a][c]*z[c] for c in R) for a in R]
        return [[2*z[0]*bb[a]*int(c==0)-(KZ[c]*int(a==0)-int(c==0)*KZ[a]-z[0]*K[a][c]) for a in R] for c in R]
    return b,db
def row(K,bb): return [v for x,y in P for v in defect_b(3,x,y,*shift(K,bb))]
rows=[]; es=[]
for a,b in sym:
    K=[[Q(int((i,j) in((a,b),(b,a)))) for j in R] for i in R]; rows.append(row(K,[Q(0)]*3)); es.append(K)
for a in R:
    bb=[Q(int(c==a)) for c in R]; rows.append(row([[Q(0)]*3 for _ in R],bb)); es.append([[int(i==0)*bb[j]+int(j==0)*bb[i] for j in R] for i in R])
# kernel prediction: defect depends on e only, and only on its trace-free part
tf=[[e[i][j]-Q(int(i==j))*sum(e[k][k] for k in R)/3 for i,j in sym] for e in es]
check('shift on the bent slice: 9 parameters, rank 5, equal to the trace-free part of e_ab',rank(rows)==5 and rank(tf)==5 and rank([r+t for r,t in zip(rows,tf)])==5)
# wrong weight control: treat E as if it were a vector without the density term
bad=[Q(0)]; b,db=shift([[Q(int(i==j)) for j in R] for i in R],[Q(0)]*3); x,y=P[0]
EE=corr(3,[p-q for p,q in zip(x,y)])[0]; dv=sum(db(x)[a][a]+db(y)[a][a] for a in R)
check('special conformal shift gives 0',all(v==0 for v in defect_b(3,x,y,b,db)))
check('control: with a wrong density weight it does not',any(dv*EE(i,j)!=0 for i in R for j in R))

print('RESULT ALL CHECKS PASSED' if bad_count==0 else f'RESULT {bad_count} checks did not pass')
sys.exit(1 if bad_count else 0)
