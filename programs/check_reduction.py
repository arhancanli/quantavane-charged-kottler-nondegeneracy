"""check_reduction.py: scalar type, exact arithmetic modulo 2^61-1 (random n, K, r_h^2, A, Q^2, k^2, omega^2, r).
From the equations (E1), (E3), (E4), (E6) and the Maxwell equation (Mx) to the two master equations, for every omega^2, omega = 0 included,
and for m = 0 (l = 1) the invariance of u_+ and of (E3) under the remaining gauge fields. A linear form is a vector over (G, Z, a, a').
usage: python3 check_reduction.py [seed]"""
import random, sys
p=(1<<61)-1; T=5
class S:
    __slots__='c',
    def __init__(s,c): s.c=[x%p for x in c]+[0]*(T-len(c))
    def __add__(s,o): o=k(o); return S([a+b for a,b in zip(s.c,o.c)])
    __radd__=__add__
    def __neg__(s): return S([-a for a in s.c])
    def __sub__(s,o): return s+(-k(o))
    def __rsub__(s,o): return k(o)-s
    def __mul__(s,o):
        o=k(o); return S([sum(s.c[i]*o.c[j-i] for i in range(j+1)) for j in range(T)])
    __rmul__=__mul__
    def inv(s):
        a=pow(s.c[0],p-2,p); y=[a]
        for j in range(1,T): y.append(-a*sum(s.c[i]*y[j-i] for i in range(1,j+1))%p)
        return S(y)
    def __truediv__(s,o): return s*k(o).inv()
    def __rtruediv__(s,o): return k(o)*s.inv()
    def d(s): return S([(i+1)*s.c[i+1] for i in range(T-1)])
def k(o): return o if isinstance(o,S) else S([o])
def iv(a): return pow(a%p,p-2,p)
def low(s,o,m=2): return all((a-b)%p==0 for a,b in zip(s.c[:m],k(o).c[:m]))
def finish(tests):
    bad=[a for a,b in tests if not b]
    for a in bad: print('  not as expected:',a)
    print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d CHECK(S) FAILED'%len(bad)); sys.exit(1 if bad else 0)
def run(rnd,case,mut=None):
    R=lambda: rnd.randrange(2,p)
    n,K,L,A,Q2,k2,w2,r0,X0=[R() for _ in range(9)]
    if case=='static': w2=0
    if case=='m0': K=1; k2=n%p
    N=n-1; m=(k2-n*K)%p; x2M=(A*A-4*m*Q2)*iv((n+1)*A)%p
    r=S([r0,1]); X=[X0]                                     # X = r^N : r X' = N X
    for i in range(T-1): X.append((N-i)*X[i]*iv((i+1)*r0)%p)
    X=S(X); s=1/X; qt=Q2*s*s
    f=K+L*r*r-x2M*s+qt; f1=f.d(); H=m+(n*(n+1)*iv(2))%p*x2M*s-n*n%p*qt; B=r*f1-2*f
    c2=2*n*N%p*Q2%p; ko=k2*iv(n)%p
    e=lambda i:[k(1 if j==i else 0) for j in range(4)]
    lc=lambda *t:[sum((a*v[j] for a,v in t),k(0)) for j in range(4)]
    G,Z,a,b=e(0),e(1),e(2),e(3)
    mx=2 if mut!='maxwell' else 3
    Rf=lc(( -(w2*r+k2*iv(2*n)*f1)/f,Z),(2*r*r*w2/f-r*f1*B/(2*f)-2*(n-2)*iv(n)%p*H+2*N*m*iv(n)%p+2*n*N%p*qt,G),(2*k2*N%p*qt,a),(2*n*N%p*qt*r*f,b))
    Rf=[n*y/H for y in Rf]                                   # E6c
    Pf=lc((-1,Rf),(-2*(n-2),G))                              # E1
    dG=lc((B/(2*r*f),G),(1/(2*r),Rf),(ko/(2*r*r*f),Z))       # E4
    dZ=lc((-(n-2)/r,Z),(1,Rf),(2*N,G),(c2*s*s,a))            # E3c
    db=lc((-f1/f+(n-2)/r,b),(w2/(f*f)+k2/(r*r*f),a),(mx*N/(r*r*f),G))  # Maxwell
    M=[dG,dZ,b,db]
    def D(v):
        o=[y.d() for y in v]
        for i in range(4): o=[o[j]+v[i]*M[i][j] for j in range(4)]
        return o
    eq=lambda u,v:all(low(u[j],v[j]) for j in range(4))
    out={}
    out['(E2) follows; so for omega = 0 (E2) gives (E3)']=eq(D(Rf),lc((2,dG),(2*(n-2)/r,G),(w2/(f*f),Z),(-f1/(2*f),Rf),(f1/(2*f),Pf),(-(n-2)/r,Rf),(c2*s*s,b)))
    rn=X/r; W=lc((2*n*rn*r,G),(-n*rn,Z)); Hm=m+n*iv(2)*A%p*s; Hp=1-2*n*Q2%p*iv(A)*s
    out['H = H+ H-']=low(H,Hp*Hm)
    um=lc((A,W),(-4*n*Q2%p*Hm,a)); up=lc((iv(n),W),(A*Hp,a))
    out['2 H r^(n-2) G = k^2 W/(nr) + f(W\' + 2n^2 N Q^2 r^-n a)']=eq(lc((2*H*rn,G)),lc((ko/r,W),(f,D(W)),(f*(n*c2%p)*s/r,a)))
    for nm,u,h in (('u-',um,Hm),('u+',up,Hp)):
        U=k2*(1+2*iv(n)*r*h.d()/h); du=D(u); fdu=[f*y for y in du]; l=(n-2)/r+2*h.d()/h
        out['master equation '+nm]=eq(lc((1,D(fdu)),(-l,fdu)),lc((U/(r*r)+w2/f,u)))
    out['r^(n-2)(2rG\'-R) n = W\' + 2n^2N Q^2 r^-n a']=eq(lc((2*r*rn*n,dG),(-n*rn,Rf)),lc((1,D(W)),(n*c2%p*s/r,a)))
    out['n D0 a = n A u+ - u-, D0 = A^2+4mQ^2']=eq(lc((n*(A*A+4*m*Q2)%p,a)),lc((n*A,up),(-1,um)))
    if case=='m0':                                           # gauge change Y at m = 0: Y'' from E1; invariance of u+
        # dG = kY/n + r f Y'/k ; k*dG = k2 Y/n + r f Y' ; k dZ = 2r^2 f Y' + 2 r f Y - r^2 f' Y ; k da = -Y
        G_=[ko*k(1),r*f]; Z_=[2*r*f-r*r*f1,2*r*r*f]; W_=[n*rn*(2*r*G_[i]-Z_[i]) for i in (0,1)]
        # (E3) is unchanged by the fields of a gauge function y (y, y', y'' independent): (r^(n-2) dZ)' = r^(n-2)(dR + 2N dG) + 2nN Q^2 r^-n da, everything times k, r^(n-2) taken out
        z0,z1=2*r*f-r*r*f1,2*r*r*f; lz=(n-2)/r
        L3=[z0.d()+lz*z0, z0+z1.d()+lz*z1, z1]; R3=[2*N*k(1)-c2*s*s, 4*r*f+r*r*f1+2*N*r*f, 2*r*r*f]
        if K==1: out['m=0, K=1: (E3) is gauge invariant for every y']=all(low(x,y) for x,y in zip(L3,R3))
        out['m=0, control: (E3) with a wrong charge term is not']=not low(L3[0],R3[0]+s*s)
        out['m=0: u+ invariant, u- changes by n A^2 Y/k']=all(low(iv(n)*W_[i]+(-A*Hp if i==0 else 0),0) and low(A*W_[i]+(4*n*Q2%p*Hm if i==0 else 0),n*A*A if i==0 else 0) for i in (0,1))
    return out
if __name__=='__main__':
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; rnd=random.Random(1000+seed); tests=[]
    for case in ('general','static','m0'):
        res={}
        for _ in range(4):
            for a,b in run(rnd,case).items(): res[a]=res.get(a,True) and b
        for a,b in res.items(): print('%-8s %-64s %s'%(case,a,'yes' if b else 'NO')); tests.append((case+': '+a,b))
    c=all(run(rnd,'general','maxwell').values()); print('control: a wrong factor in the Maxwell equation is rejected:',not c); tests.append(('control',not c))
    finish(tests)
