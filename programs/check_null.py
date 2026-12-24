# Tests for Section 13 (null slices). Python standard library only. Parts 1, 3: floating point and exact; part 2: floating point.
# 1. (x-x')^2 = v^T (1+l chi)(1+l' chi) v + O(|v|^3) for two points of a light sheet of a curved surface in Minkowski space, D = 4.
# 2. The angular part of the Fourier transform (eq. (17), Lemma 23) for d = 2, tested against anisotropic Gaussian functions.
# 3. tau_k: the product formula, the Schwarzian derivative at 0, invariance for a cone (exact), change for a sheet with shear.
# Controls: statements that must come out wrong. The last line is RESULT ALL CHECKS PASSED, or the number of checks that did not pass.
import math, random, sys
from fractions import Fraction as Q
bad=0
def check(name,ok):
    global bad
    print(('ok   ' if ok else 'BAD  ')+name)
    if not ok: bad+=1
random.seed(5)
# ---------- 1
T=[[0.31,0.12],[0.12,-0.27]]; S=[[0.45,-0.2],[-0.2,0.7]]; c3=[0.3,-0.5,0.2,0.4]
def surf(u):
    q=lambda M:0.5*sum(M[i][j]*u[i]*u[j] for i in (0,1) for j in (0,1))
    dq=lambda M,i:sum(M[i][j]*u[j] for j in (0,1))
    cub=c3[0]*u[0]**3+c3[1]*u[0]**2*u[1]; d3=[3*c3[0]*u[0]**2+2*c3[1]*u[0]*u[1],c3[1]*u[0]**2]
    y=[q(T)+cub,u[0],u[1],q(S)]
    dy=[[dq(T,i)+d3[i],float(i==0),float(i==1),dq(S,i)] for i in (0,1)]
    # null normal (1,l1,l2,l3): l_i + S_i l3 = T_i, |l| = 1, branch l3 < 0
    a=[dy[i][0] for i in (0,1)]; b=[dy[i][3] for i in (0,1)]
    A=1+b[0]**2+b[1]**2; B=-2*(a[0]*b[0]+a[1]*b[1]); C=a[0]**2+a[1]**2-1
    l3=(-B-math.sqrt(B*B-4*A*C))/(2*A)
    return y,[1.0,a[0]-b[0]*l3,a[1]-b[1]*l3,l3]
chi=[[T[i][j]+S[i][j] for j in (0,1)] for i in (0,1)]     # <d_i l, d_j y> = - <l, d_i d_j y> = T - l3 S at u = 0
mm=lambda A,B:[[sum(A[i][k]*B[k][j] for k in (0,1)) for j in (0,1)] for i in (0,1)]
def one(l): return [[float(i==j)+l*chi[i][j] for j in (0,1)] for i in (0,1)]
def err(h,wrong=False):
    m=0
    for (l,lp) in ((0.2,0.5),(0.6,0.1),(0.4,0.45)):
        for v in ((1.0,0.3),(-0.4,0.9)):
            y,e=surf([h*v[0],h*v[1]]); y0,e0=surf([0.0,0.0])
            d=[y[i]+l*e[i]-y0[i]-lp*e0[i] for i in range(4)]; s=-d[0]**2+d[1]**2+d[2]**2+d[3]**2
            M=mm(one(l),one(l if wrong else lp)); q=sum(M[i][j]*v[i]*v[j] for i in (0,1) for j in (0,1))
            m=max(m,abs(s/h**2-q))
    return m
e=[err(h) for h in (1e-2,5e-3,2.5e-3)]
check('light sheet: error of the quadratic form halves with the distance (%.1e %.1e %.1e)'%tuple(e),e[2]<6e-3 and 0.4<e[1]/e[0]<0.6 and 0.4<e[2]/e[1]<0.6)
check('control: without the mixed term the error stays',err(2.5e-3,True)>0.05)
# ---------- 2
def quad(M,t): c,s=math.cos(t),math.sin(t); return M[0][0]*c*c+2*M[0][1]*c*s+M[1][1]*s*s
det=lambda M:M[0][0]*M[1][1]-M[0][1]**2
inv=lambda M:[[M[1][1]/det(M),-M[0][1]/det(M)],[-M[0][1]/det(M),M[0][0]/det(M)]]
n=4000; ang=[2*math.pi*(i+0.5)/n for i in range(n)]; w=2*math.pi/n
def lhs(M,G): return sum(math.sqrt(det(M))/quad(M,t)*0.5*(math.log(quad(M,t))-math.log(quad(G,t)))+0.5*math.log(quad(G,t)) for t in ang)*w/(4*math.pi**2)
def rhs(M,G): return -sum(math.log(quad(M,t))/quad(inv(G),t) for t in ang)*w/(2*math.pi*math.sqrt(det(G))*4*math.pi)
pairs=[]
for _ in range(6):
    a,b,c=random.uniform(.5,2),random.uniform(-.4,.4),random.uniform(.5,2); p,q,r=random.uniform(.5,3),random.uniform(-.6,.6),random.uniform(.5,3)
    pairs.append(([[a,b],[b,c]],[[p,q],[q,r]]))
check('Fourier transform, angular part, 6 random pairs (M, Gaussian)',max(abs(lhs(M,G)-rhs(inv(M),G)) for M,G in pairs)<1e-10)
check('control: M in place of its inverse is wrong',min(abs(lhs(M,G)-rhs(M,G)) for M,G in pairs)>1e-5)
# ---------- 3 (exact)
def tau(l,k,x): return sum(ki*ki*l/(1+l*xi) for ki,xi in zip(k,x))
ok=True
for _ in range(20):
    k=[Q(random.randint(-5,5),3) for _ in range(3)]; x=[Q(random.randint(-3,3),7) for _ in range(3)]; l,lp=Q(random.randint(1,9),11),Q(random.randint(1,9),13)
    ok&= tau(l,k,x)-tau(lp,k,x)==(l-lp)*sum(ki*ki/((1+l*xi)*(1+lp*xi)) for ki,xi in zip(k,x))
check('tau_k(l)-tau_k(l\') = (l-l\') k M^{-1} k, exact',ok)
def schwarz0(k,x):   # tau' = sum k^2 (1+l x)^-2 : derivatives at 0
    t1=sum(a*a for a in k); t2=-2*sum(a*a*b for a,b in zip(k,x)); t3=6*sum(a*a*b*b for a,b in zip(k,x)); return t3/t1-Q(3,2)*(t2/t1)**2
x=[Q(1,2),Q(-1,3)]
check('Schwarzian at 0: eigenvector 0, normalised sum 3/2 (difference)^2, exact',schwarz0([Q(1),Q(0)],x)==0 and schwarz0([Q(1),Q(1)],x)==Q(3,2)*(x[0]-x[1])**2)
def ratio(k,x,psi,l,lp):  # dd' log of (tau(psi l)-tau(psi l'))  minus  dd' log (tau(l)-tau(l')), for psi l = c l, exact
    d=lambda l:sum(a*a/(1+l*b)**2 for a,b in zip(k,x)); D=lambda a,b:tau(a,k,x)-tau(b,k,x)
    return psi*psi*d(psi*l)*d(psi*lp)/D(psi*l,psi*lp)**2-d(l)*d(lp)/D(l,lp)**2
check('cone (chi = c 1): the dilation leaves the kernel invariant, exact',all(ratio([Q(1),Q(a)],[Q(2,5)]*2,Q(2),Q(1,7),Q(1,5))==0 for a in range(4)))
sh=[ratio([Q(1),Q(a)],[Q(2,5),Q(-1,5)],Q(2),Q(1,70),Q(1,50)) for a in (0,1)]
check('sheet with shear: no change along an eigenvector, change along the diagonal, exact',sh[0]==0 and sh[1]!=0)
lim=float(ratio([Q(1),Q(1)],[Q(2,5),Q(-1,5)],Q(2),Q(1,10**5),Q(2,10**5))); 
check('its value near 0 is ((psi\')^2-1) S(0)/6 = %.5f (found %.5f)'%(3*1.5*.36/6,lim),abs(lim-3*1.5*.36/6)<1e-3)
print('RESULT ALL CHECKS PASSED' if bad==0 else f'RESULT {bad} checks did not pass')
sys.exit(1 if bad else 0)
