"""check_extremal.py: Section 9 (extremal holes), units r_h = 1. usage: [seed]
Part 1, exact modulo 2^61-1, all parameters random residues (n too): the algebra behind Lemmas 10, 11, Proposition 13, Theorem 5.
Part 2, floating point, samples: v_-+ of (me) with the exponent mu_-+ at the cusp has lim p v' > 0 at infinity; C >= 0; the gauge operator."""
import math,random,sys
p=(1<<61)-1; iv=lambda a:pow(a%p,p-2,p); seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; rnd=random.Random(seed); R=lambda:rnd.randrange(2,p); bad=[]
def ok(t,c): print('  %-112s %s'%(t,'yes' if c else 'NO')); (None if c else bad.append(t))
z=lambda a:a%p==0
def one(K):
    o={}; n,A,m=R(),R(),R(); N=n-1; k2=(m+n*K)%p; h=iv(2)
    q=A*(A-2*K)*iv(2*n*A+4*m)%p; L=N*(q-K)*iv(n+1)%p; x=2*(K+n*q)*iv(n+1)%p; f2=N*(n*q-K)%p           # extremal; x = 2M, A = A_0
    o["(35): f(1) = f'(1) = 0, f''(1)/2 = (n-1)(nq-K)"]=z(K+L-x+q) and z(2*L+N*x-2*N*q) and z(2*L-n*N*x+2*N*(2*n-1)*q-2*f2)
    o['(25) at extremality: A_0^2 - (n+1) x A_0 = 4mq']=z(A*A-(n+1)*x*A-4*m*q)
    o['Lemma 10: value of z^2-(n+1)xz-4mq at z = 2nq is -4qk^2']=z(4*n*n*q*q-(n+1)*x*2*n*q-4*m*q+4*q*k2)
    r2,s=R(),R(); v=1-s; f=K+L*r2-x*s+q*s*s; ph=((n+2)*q-K)*iv(n+1)%p
    o['f - phi v^2 = (q-K)/(n+1) [(n-1)(r^2-1) - 2v - v^2]']=z(f-ph*v*v-(q-K)*iv(n+1)*(N*(r2-1)-2*v-v*v))
    t=k2*A*iv(2*m+n*A); RR=(n+2)*A**3+2*(m-K*(n+1)*(n+2))*A*A-4*m*K*(2*n+3)*A-8*m*m*K
    o['step 3 of Lemma 7: (k^2-(n-1)t) phi - t^2 is a multiple of RR(A_0), t = A_0k^2/(2m+nA_0)']=z((k2-N*t)*ph-t*t-k2*RR*iv(2*(n+1)*(2*m+n*A)**2))
    # E6 with E4 inserted, omega = 0: random G, G', R, a, a' and r, s (with r^(2-2n) = s^2)
    r,M_,Q2,G,G1,Rr,a,a1=[R() for _ in range(8)]; s2=R(); fr=R(); f1=R(); B=(r*f1-2*fr)%p; H=(k2+n*h*B)%p
    Z=(2*r*fr*G1-B*G-fr*Rr)*n*r*iv(k2)
    e6=-k2*f1*iv(2*n)*Z*iv(fr)+(-r*f1*B*iv(2*fr)-2*(n-2)*iv(n)*H+2*N*m*iv(n)+2*n*N*Q2*s2)*G+2*N*Q2*s2*(k2*a+n*r*fr*a1)
    r48=-r*r*f1*G1+((2*N*m-2*(n-2)*H)*iv(n)+2*n*N*Q2*s2)*G+2*N*Q2*s2*(k2*a+n*r*fr*a1)
    o['(39): static R from (19) and (18)']=z(e6-H*iv(n)*Rr-(r48-(H*iv(n)-r*f1*h)*Rr))
    o['control: (39) with the opposite sign of r f\'/2 is wrong']=not z(e6-H*iv(n)*Rr-(r48-(H*iv(n)+r*f1*h)*Rr))
    # W from u_-, u_+ and the limits in Theorem 5
    W,ab,J,e=R(),R(),R(),R(); Hm=(m+n*A*h*s)%p; Hp=(1-2*n*Q2*iv(A)*s)%p; A2=(A*A+4*m*Q2)%p; um=A*W-4*n*Q2*Hm*ab; up=W*iv(n)+A*Hp*ab
    o['Lemma 4: (A_0^2+4mQ^2) W = A_0 H_+ u_- + 4nQ^2 H_- u_+  (uses H_+ H_- type product A_0^2 H_+ + 4Q^2 H_-)']=z(A2*W-A*Hp*um-4*n*Q2*Hm*up) and z(A*A*Hp+4*Q2*Hm-A2)
    return o,(n,A,m,k2,q,L,f2,N,K)
res={}
def put(o):
    for a,b in o.items(): res[a]=res.get(a,True) and b
for K in (1,0,-1,1,0,-1): put(one(K)[0])
for K in (1,0,1,0):                                                       # Proposition 13
    o,(n,A,m,k2,q,L,f2,N,K)=one(K); kc=2*N*(K+(n-2)*q); o={}
    for nm,a in (('U_-(1), a = A_0',A),('U_+(1), a = -4mq/A_0',-4*m*q*iv(A))):
        y=k2*(2*m-(n-2)*a)*iv(2*m+n*a); o['quadratic y^2-2(k^2+f2)y+k^2(k^2-kc^2) = 0 for '+nm]=z(y*y-2*(k2+f2)*y+k2*(k2-kc))
        o['control: kc^2 with n-1 in place of n-2 is rejected for '+nm]=not z(y*y-2*(k2+f2)*y+k2*(k2-2*N*(K+N*q)))
    o['U_+(1) = k^2 (1+(2/n) H_+\'/H_+) = u(-4mq/A_0)']=z(k2*(1+2*iv(n)*(2*n*N*q)*iv(A-2*n*q))-y)
    o['U_-(1) = k^2 (1+(2/n) H_-\'/H_-) = u(A_0)']=z(k2*(1-2*iv(n)*(N*n*A*iv(2))*iv(m+n*A*iv(2)))-k2*(2*m-(n-2)*A)*iv(2*m+n*A))
    o['kc^2 = 2(n-1)^2 K + 2(n-2)(n+1) r_h^2; discriminant f2^2+4(n-1)^2 q k^2']=z(kc-2*N*N*K-2*(n-2)*(n+1)*L) and z((k2+f2)**2-k2*(k2-kc)-f2*f2-4*N*N*q*k2)
    put(o)
l=R(); n=R(); mm=(l-1)*(l+n); A=R()
put({'K = 1: RR = (A-A_1)[...], A_1 = 2(l+n)':z((n+2)*A**3+2*(mm-(n+1)*(n+2))*A*A-4*mm*(2*n+3)*A-8*mm*mm-(A-2*(l+n))*((n+2)*A*A+2*(l-1)*(l+2*n+2)*A+4*(l-1)**2*(l+n))),
 'K = 1, q = 1: A_1 solves A^2 - 2(1+n) A = 4m':z(4*(l+n)**2-4*(1+n)*(l+n)-4*mm)})
print('Part 1, exact'); [ok(a,b) for a,b in res.items()]
# ---------------------------------------------------------------- Part 2
def master(n,K,q,k2,sg,mu=None):
    """integrates (p u')' = U u/(r^2 h^2) from u = rho^mu to large r; returns mu, lim p u' (scaled)"""
    N=n-1; m=k2-n*K; L=N*(q-K)/(n+1); x=2*(K+n*q)/(n+1); A=(K+n*q)+math.sqrt((K+n*q)**2+4*m*q); f2=N*(n*q-K)
    def H(r):
        s=r**-N; return (m+n*A/2*s,-N*n*A/2*s/r) if sg<0 else (1-2*n*q/A*s,N*2*n*q/A*s/r)
    h,h1=H(1.); y=k2*(1+2/n*h1/h); g=(-1+math.sqrt(1+4*y/f2))/2
    c3=(n*N*(n+1)*x-q*(2*n-2)*(2*n-1)*(2*n))/6/f2
    def rhs(t,u,P):
        rho=math.exp(t); r=1+rho; s=r**-N; f=f2*rho*rho*(1+c3*rho) if rho<1e-3 else K+L*r*r-x*s+q*s*s
        h,h1=H(r); hh=r**(n-2)*h*h; return rho*P*hh/f,rho*k2*(1+2/n*r*h1/h)*u/(r*r*hh)
    t=math.log(1e-6); u=1.; P=f2*g*1e-6/(h*h); T=math.log(1e4); M=600; d=(T-t)/M
    for _ in range(M):
        a=rhs(t,u,P); b=rhs(t+d/2,u+d/2*a[0],P+d/2*a[1]); c=rhs(t+d/2,u+d/2*b[0],P+d/2*b[1]); e=rhs(t+d,u+d*c[0],P+d*c[1])
        u+=d/6*(a[0]+2*b[0]+2*c[0]+e[0]); P+=d/6*(a[1]+2*b[1]+2*c[1]+e[1]); t+=d
    return g,P
def minC(n,K,q,k2):
    N=n-1; m=k2-n*K; L=N*(q-K)/(n+1); x=2*(K+n*q)/(n+1); A=(K+n*q)+math.sqrt((K+n*q)**2+4*m*q); ph=((n+2)*q-K)/(n+1); th=ph*(-N+math.sqrt(N*N+4*k2/ph))/2; B1=n*A/(2*m); lo=9e9
    for i in range(1,200):
        s=i/200; r=s**(-1/N); f=K+L*r*r-x*s+q*s*s; w=B1*s/(1+B1*s); P1=th*(1-s); lo=min(lo,k2*(1-2*N/n*w)+th*N*s-N*P1+2*N*w*P1-P1*P1/f)
    return lo
print('Part 2, floating point\n   n  K      q     k^2      kc^2     mu_-    lim p_-v_-\'     mu_+    lim p_+v_+\'')
g1=g2=True
for n,K,q,k2 in [(3,1,1.5,8),(3,1,5,8),(3,1,50,15),(4,1,2,10),(4,1,2,18),(6,1,3,14),(3,0,1,1),(3,0,1,6),(5,0,2,7),(2,0,1,.5),(2,1,3,6)]:
    a=master(n,K,q,k2,-1); b=master(n,K,q,k2,1); kc=2*(n-1)*(K+(n-2)*q); good=a[1]>0 and b[1]>0; g1&=good; g2&=(a[0]<-1e-12)==(k2<kc-1e-9)
    print('  %2d %2d %6.2f %7.2f %8.2f %9.5f %12.4e %9.5f %12.4e'%(n,K,q,k2,kc,a[0],a[1],b[0],b[1]))
ok('lim p v\' > 0 in all samples',g1); ok('mu_- < 0 exactly for k^2 < kc^2 in all samples',g2)
rn=random.Random(seed); lo=9e9
for _ in range(300):
    n=rn.choice([2,3,4,5,7]); K=rn.choice([1,0,-1]); q=max(K,0)+10**rn.uniform(-2,2); k2=max(n*K,0)+(2 if K<0 else 0)+10**rn.uniform(-1,2); lo=min(lo,minC(n,K,q,k2)/k2)
ok('C >= 0 on a grid, 300 samples, K = 1, 0, -1 (smallest C/k^2: %.5f)'%lo,lo>-1e-9)
lo=9e9
for _ in range(20000):
    n=rn.choice([2,3,4,5,7]); N=n-1; q=1+10**rn.uniform(-4,3); L=N*(q-1)/(n+1); s=rn.uniform(1e-3,.999); r=s**(-1/N); k2=n*(1+rn.choice([0,rn.random(),5*rn.random()]))
    f=1+L*r*r-(1+L+q)*s+q*s*s; aT=N*N/4+k2+n*f+(n+1)*L*r*r+N*N*q*s*s; ae=N*N/4+k2-N+f+(n+1)*L*r*r-N*q*s*s; lo=min(lo,ae/(1+f),(aT*ae-4*k2*f)/(1+f)**2)
ok('Lemma 11, K = 1, scalar type: a_eta > 0 and a_T a_eta > 4 k^2 f, 20000 points (smallest scaled value %.5f)'%lo,lo>0)
print('RESULT','ALL CHECKS PASSED' if not bad else 'FAILED'); sys.exit(1 if bad else 0)
