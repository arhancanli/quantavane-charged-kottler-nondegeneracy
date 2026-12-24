"""check_gauge_operator.py: the operator nabla*nabla - Ric on one-forms, scalar type, K = 1 (Section 3 of the paper).
(a) exact modulo 2^61-1: the reduced quadratic form of |nabla xi|^2 - Ric(xi,xi) gives the equation solved by the l = 1 Killing fields of
    anti-de Sitter space; with one wrong coefficient it does not;
(b) floating point: a_T a_eta > 4 k^2 f at 150000 random points (n = 2 to 12, all charges);  (c) the two polynomials of the proof.
usage: python3 check_gauge_operator.py [seed]"""
import random, sys
from check_reduction import S,p,iv,k,finish
seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; rnd=random.Random(7+seed); tests=[]
def sqrtS(s):
    a=pow(s.c[0],(p+1)//4,p)
    if a*a%p!=s.c[0]: return None
    y=S([a])
    for _ in range(4): y=(y+s/y)*iv(2)
    return y
for wrong in (0,1):
    n=rnd.randrange(3,p); K2=n                      # k^2 = n ; kk = k enters only through T -> k T
    while True:
        r0=rnd.randrange(2,p); r=S([r0,1]); f=1+r*r; q=sqrtS(f)
        if q: break
    sg=1                                                              # e^(sg t), sg^2 = -w^2 = 1
    Y=q/r; Tt=r*r*sg*Y; Tr=r*r*Y.d(); eta=r*Y                          # k T_a = r^2 D_a Y (T here means k T)
    f1=f.d(); V=n+1; h=iv(2)
    # Lagrangian with a dual field (e^(-sg t)); weights: T^2 terms carry 1/k^2 ; density r^n
    
    def dens(X):                                                      # returns residuals: coefficient of dual (Tt, Tr, eta) minus derivative of coefficient of dual primes
        Tt,Tr,e=X; A_=Tr.d()+h*f1/f*Tr; B_=sg*Tr-h*f1/f*Tt; C_=Tt.d()-h*f1/f*Tt; D_=sg*Tt+h*f*f1*Tr
        i2=iv(K2)
        #  f^2 A A~ + B B~ + C C~ + D D~/f^2   (B~ = -sg Tr~ - f1/2f Tt~, D~ = -sg Tt~ + f f1/2 Tr~)
        ri2=1/(r*r); TdotDr=f*Tr
        zt=i2*(-(h*f1/f)*B_-(h*f1/f)*C_-sg*D_/(f*f))+i2*(K2*ri2+V)*Tt/f
        zt1=i2*C_
        zr=i2*(f*f*(h*f1/f)*A_-sg*B_+(h*f1/f)*D_)+i2*(K2*ri2+V)*f*Tr+ri2*(2*e*f+i2*n*TdotDr*f)
        zr1=i2*f*f*A_
        mult=(f+K2-(n-1)+(1 if wrong else 0))
        ze=ri2*(2*TdotDr+mult*e)+V*e+(-sg*sg)*e/f; ze1=f*e.d()
        return [z-(z1.d()+n*z1/r) for z,z1 in ((zt,zt1),(zr,zr1),(ze,ze1))]
    res=all(x%p==0 for z in dens((Tt,Tr,eta)) for x in z.c[:2])
    print('(a) Killing field of AdS solves the reduced equation%s:'%(' (control, wrong coefficient)' if wrong else ''),res); tests.append(('(a) %d'%wrong,res!=bool(wrong)))
rn=random.Random(5+seed); worst=9e9; wc=None
for _ in range(150000):
    n=rn.randint(2,12); N=n-1; L=10**rn.uniform(-5,3); qm=1+(n+1)*L/N; q=qm*(1-10**rn.uniform(-7,0)) if rn.random()<.7 else rn.random()*qm
    s=rn.random()**rn.choice((.2,1,3)); s=min(s,1-1e-9); r=s**(-1/N); f=(1-s)*(1-q*s)+L*(r*r-s); kk=n*(1+rn.choice((0,10**rn.uniform(-3,3))))
    aT=N*N/4+kk+n*f+(n+1)*L*r*r+N*N*q*s*s; ae=N*N/4+f+kk-N+(n+1)*L*r*r-N*q*s*s
    v=(aT*ae-4*kk*f)/(aT*aT)/(1-s); assert f>=(1-s)**2*(1-1e-6) and ae>0
    if v<worst: worst=v; wc=(n,L,q,s,kk)
print('(b) min of (a_T a_eta - 4k^2 f)/(a_T^2 (1-s)) =',worst,'at',wc); tests.append(('(b)',worst>0))
P1=min(-s**4+s**3-2*s*s+3.25*s-.4375 for s in [.5+.5*i/999 for i in range(1000)]); P2=min(6-8*s**4+2*s**3-2*s*s+2*s for s in [i/1000 for i in range(1000)])
print('(c) the two polynomials of the proof (n = 2 on [1/2,1], n = 3 on [0,1)): smallest sampled values',P1,P2); tests.append(('(c)',P1>0 and P2>0))
finish(tests)
