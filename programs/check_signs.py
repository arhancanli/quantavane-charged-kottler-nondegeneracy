"""check_signs.py: (a) vector type: the system (V) against the two potentials printed by Kodama and Ishibashi (trace and determinant), exact fractions;
(b) the equations (V1), (V2) on the slowly rotating Kerr-Newman-anti-de Sitter solution (n = 2), (b2) on an exact solution for every n; exact fractions;
(c) k = 0: the Jacobian d(beta,Phi)/d(M,e) by central differences against the formula that vanishes only on the critical curve;
(d) C >= 0 for the field u_- at random points, two formulas for C;  (e) f >= (1-s)^2 for K = 1. (c), (d), (e) in floating point.
usage: python3 check_signs.py [seed]"""
from fractions import Fraction as Fr
import random, math, sys
from check_reduction import finish
seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; rn=random.Random(3+seed); tests=[]; ok=True; R=lambda a=1,b=9:Fr(rn.randint(a,b),rn.randint(1,7))
for t in range(40):
    n=rn.randint(2,9); N=n-1; K=rn.choice((1,0,-1)); r,M,Q2,mV,L=R(),R(),R(),R(),R(); s=1/r**N
    f=K+L*r*r-2*M*s+Q2*s*s; rf1=2*L*r*r+2*N*M*s-2*N*Q2*s*s
    # r^a normal form: extra potential a(r f' + (a-1) f)/r^2 with a = -n/2 for z and n/2 - 1 for y (times r^2)
    ex=lambda a:a*(rf1+(a-1)*f)
    Vz=ex(Fr(-n,2))+mV; Vy=ex(Fr(n,2)-1)+mV+2*N*K+2*n*N*Q2*s*s; cc=mV*2*n*N*Q2*s*s          # coupling product times r^4
    kV=mV+N*K; base=kV+Fr(n*n-2*n+4,4)*K+Fr(n*(n-2),4)*L*r*r+Fr(n*(5*n-2),4)*Q2*s*s-Fr(n*n+2,2)*M*s    # (V+ + V-)/2 as printed
    D2=((n*n-1)**2*M*M+2*n*N*mV*Q2)*s*s                                                    # ((V+ - V-)/2)^2
    ok&=(Vz+Vy==2*base) and (Vz*Vy-cc==base*base-D2)
print('(a) vector potentials reproduced:',ok); a_ok=ok
b_ok=True; c_no=True
for t in range(20):
    r,M,Q2=R(),R(),R(); al=R(); be=-al; f=lambda r:1+r*r-2*M/r+Q2/r**2                     # y = be*e/r, B_t = al(-2M/r^3+Q2/r^4), c e^2 = -2 Q2
    b=al*(6*M/r**4-4*Q2/r**5); v1=al*4*Q2/r**2; dv=v1+2*(-2*Q2)*be*(-1/r**2)               # (r^4 b + 2 c e y)' ; r^4 b = al(6M - 4Q2/r)
    lhs=-be*(-2/r**3+6*M/r**4-4*Q2/r**5); rhs=2*be/r**3+b                                   # (f y')'/e and (2y/r^2 + e b)/e
    b_ok&=(dv==0 and lhs==rhs); c_no&=not(al*4*Q2/r**2-2*(-2*Q2)*be*(-1/r**2)==0)
print('(b) slowly rotating Kerr-Newman-AdS solves (31):',b_ok,' control (other sign) fails:',c_no)
g_ok=True
for t in range(40):                                        # exact solution for m_V = 0 and every n, K: y = e z0 r^-N, b = Y0 r^(-n-2)(1 - n Q^2 r^-N/((n+1)M))
    n=rn.randint(2,9); N=n-1; K=rn.choice((1,0,-1)); r,M,Q2=R(),R(),R(); z0=R(); Y0=-2*N*(n+1)*M*z0; f=1; s=1/r**N
    f=K+r*r-2*M*s+Q2*s*s; f1=2*r+2*N*M*s/r-2*N*Q2*s*s/r; y1=-N*z0*s/r; y2=N*n*z0*s/r**2       # y/e and derivatives
    b=Y0*(1-n*Q2*s/((n+1)*M))/r**(n+2); lhs=r**(n-2)*(f*y2+f1*y1+(n-2)*f*y1/r); rhs=r**(n-2)/r**2*2*N*K*z0*s+b
    dv=Y0*n*N*Q2*s/((n+1)*M)/r+(-2*n*N*Q2)*y1                                                  # derivative of r^(n+2) b + 2 c e y, c e^2 = -nN Q^2
    g_ok&=(lhs==rhs and dv==0)
print('(b2) exact solution with m_V = 0 for n = 2 to 9 and every K:',g_ok)
k_ok=True; cnt=0; worst=0; rat=[]
def hole(M,Q,K,n,r):                                      # Newton from the known horizon (f' > 0 beyond it, so it stays the largest zero)
    N=n-1; F=lambda r:K+r*r-2*M/r**N+Q*Q/r**(2*N); f1=lambda r:2*r+2*N*M/r**(N+1)-2*N*Q*Q/r**(2*N+1)
    for _ in range(60):
        d=F(r)/f1(r); r-=d
        if abs(d)<1e-15*r: break
    return r,4*math.pi/f1(r),Q/r**N
for t in range(3000):
    n=rn.randint(2,7); N=n-1; K=rn.choice((1,1,0,-1)); rh=10**rn.uniform(-1,1); q=rn.random()*((n+1)*rh*rh+N*K)/N; D=(n+1)*rh*rh+N*(K-q)
    if q<=0 or D<.05: continue
    M=.5*rh**N*(K+rh*rh+q); Q=math.sqrt(q)*rh**N; det=.5*rh**(2*N)*D/rh; pred=4*math.pi*(N*(K-q)-(n+1)*rh*rh)/D**2/det; Js=[]
    for h0 in (1e-3,1e-4):                                # step small against the scale on which D changes
        h=h0*D/((n+1)*rh*rh+N*N*q+D); dM=h*det/rh**N*rh; dQ=.1*h*D*rh**N/(n+1)/max(math.sqrt(q),1e-3); g=lambda m,z:hole(M+m,Q+z,K,n,rh)
        a,b,c,d=g(dM,0),g(-dM,0),g(0,dQ),g(0,-dQ); bM,pM=[(a[i]-b[i])/(2*dM) for i in (1,2)]; bQ,pQ=[(c[i]-d[i])/(2*dQ) for i in (1,2)]
        Js.append(bM*pQ-bQ*pM); S=abs(pred)+abs(bM*pQ)
    e=[abs(J-pred)/S for J in Js]; x=abs((100*Js[1]-Js[0])/99-pred)/S; worst=max(worst,x); cnt+=1
    if e[0]>1e-5: rat.append(e[0]/e[1])
k_ok=worst<1e-3 and all(50<y<250 for y in rat)
print('(c) Jacobian formula, %d holes: largest error after h^2 extrapolation %.1e; error ratio for h/10 in %d large cases: %.0f to %.0f'%(cnt,worst,len(rat),min(rat),max(rat)),k_ok)
w=9e9; bad=0
for t in range(60000):
    n=rn.randint(2,12); N=n-1; K=rn.choice((1,0,-1)); L=10**rn.uniform(-4,3)
    if (n+1)*L+N*K<=0: continue
    q=((n+1)*L+N*K)/N*(1-10**rn.uniform(-6,0)); x=K+L+q; k2=(n if K==1 else 0)+10**rn.uniform(-3,3); m=k2-n*K
    A=.5*((n+1)*x+math.sqrt(((n+1)*x)**2+16*m*q)); 
    if A<=1e-12: continue
    qe=A*(A-2*K)/(2*n*A+4*m); ph=1.0 if (K==1 and qe<1) else ((n+2)*qe-K)/(n+1); th=(-N+math.sqrt(N*N+4*k2/ph))*ph/2
    s=rn.random()**rn.choice((.3,1,3)); r=s**(-1/N); f=(1-s)*(K-q*s)+L*(r*r-s); B1=n*A/(2*m)
    C1=th-B1*(k2/n-th); C=2*N*s/(1+B1*s)*C1+th*th*(1/ph-(1-s)**2/f); sc=k2+th*th/ph
    U=k2*(m-(n-2)*A*s/2)/(m+n*A*s/2); wv=(n*A/2)*s/(m+n*A*s/2); Cd=U+th*N*s-N*th*(1-s)+2*N*wv*th*(1-s)-(th*(1-s))**2/f
    if abs(C-Cd)>1e-6*(sc+abs(U)): bad+=1
    w=min(w,C/sc)
print('(d) min C/scale =',w,' two formulas for C differ at',bad,'points')
h_ok=True; hw=9e9
for t in range(60000):                                     # Hardy: f >= (1-s)^2 for K = 1 (used for tensor type and in Section 3)
    n=rn.randint(2,12); N=n-1; L=10**rn.uniform(-5,3); q=(1+(n+1)*L/N)*rn.random()**.2; s=rn.random()**rn.choice((.3,1,3)); r=s**(-1/N); f=(1-s)*(1-q*s)+L*(r*r-s)
    hw=min(hw,(f-(1-s)**2)/((1-s)**2+f+1e-300))
h_ok=hw>-1e-9; print('(e) min (f-(1-s)^2)/scale =',hw)
for nm,v in (('(a)',a_ok),('(b)',b_ok),('(b) control',c_no),('(b2)',g_ok),('(c)',k_ok),('(d)',w>-1e-9 and bad==0),('(e)',h_ok)): tests.append((nm,v))
finish(tests)
