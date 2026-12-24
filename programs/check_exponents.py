"""check_exponents.py: Proposition 13. Static perturbations of the near-horizon metric AdS2 x N of an extremal charged Kottler hole, K = 1 and 0.
From the full metric a^2(-dt^2) + B^2 drho^2 + C^2 dtheta^2 + E^2 dOmega_(n-1) by warped product formulas; exact modulo 2^61-1,
all parameters random residues (n too). For the perturbation rho^g S(theta) the linear system for (F^t_t, F^r_r, G, a_t) is singular if and only if g is an exponent.
Claim: y = f2 g(g+1), (y-k^2-f2)^2 = f2^2 + 4(n-1)^2 q k^2, f2 = (n-1)(nq-K).
Controls: a random k^2 is not singular; the variant with 4n(n-1) q k^2 under the root is not singular.  usage: [seed]"""
import random,sys
p=(1<<61)-1; NV=5                                   # value + 4 unknown amplitudes (first order)
iv=lambda a:pow(a%p,p-2,p)
O=3                                                 # Taylor orders 0..2 in rho and theta
class J:
    __slots__='c',
    def __init__(s,c): s.c=c                        # c[i][j][v]
    @staticmethod
    def k(a): z=[[[0]*NV for _ in range(O)] for _ in range(O)]; z[0][0][0]=a%p; return J(z)
    def __add__(s,o):
        o=o if isinstance(o,J) else J.k(o); return J([[[(x+y)%p for x,y in zip(s.c[i][j],o.c[i][j])] for j in range(O)] for i in range(O)])
    __radd__=__add__
    def __neg__(s): return s*(-1)
    def __sub__(s,o): return s+(-1)*o if isinstance(o,J) else s+(-o)
    def __rsub__(s,o): return (-1)*s+o
    def __mul__(s,o):
        if not isinstance(o,J): return J([[[x*o%p for x in v] for v in w] for w in s.c])
        z=[[[0]*NV for _ in range(O)] for _ in range(O)]
        for i in range(O):
            for j in range(O):
                u=s.c[i][j]
                if not any(u): continue
                for a in range(O-i):
                    for b in range(O-j):
                        w=o.c[a][b]; t=z[i+a][j+b]; t[0]+=u[0]*w[0]
                        for v in range(1,NV): t[v]+=u[0]*w[v]+u[v]*w[0]
        return J([[[x%p for x in v] for v in w] for w in z])
    __rmul__=__mul__
    def inv(s):
        y=J.k(iv(s.c[0][0][0]))
        for _ in range(4): y=y*(2-s*y)
        return y
    def d(s,v):
        z=[[[0]*NV for _ in range(O)] for _ in range(O)]
        for i in range(O):
            for j in range(O):
                if v==0 and i+1<O: z[i][j]=[(i+1)*x%p for x in s.c[i+1][j]]
                if v==1 and j+1<O: z[i][j]=[(j+1)*x%p for x in s.c[i][j+1]]
        return J(z)
def rser(c): z=J.k(0); [z.c[i][0].__setitem__(0,c[i]%p) for i in range(O)]; return z
def tser(c): z=J.k(0); [z.c[0][j].__setitem__(0,c[j]%p) for j in range(O)]; return z
def unk(v): z=J.k(0); z.c[0][0][v]=1; return z
def rank(M):
    M=[r[:] for r in M]; rk=0
    for c in range(len(M[0])):
        q=next((i for i in range(rk,len(M)) if M[i][c]%p),None)
        if q is None: continue
        M[rk],M[q]=M[q],M[rk]; w=iv(M[rk][c]); M[rk]=[x*w%p for x in M[rk]]
        for i in range(len(M)):
            if i!=rk and M[i][c]: t=M[i][c]; M[i]=[(x-t*y)%p for x,y in zip(M[i],M[rk])]
        rk+=1
    return rk
def system(rnd,n,K,s0,c0,b0,g,k2):
    f2=iv(b0*b0); q=(f2*iv(n-1)+K)*iv(n)%p; La=(n-1)*(q-K)%p          # La=(n+1)L
    rows=[]; R0=rnd.randrange(2,p); h=iv(2)
    rh=rser([R0,1,0]); po=rser([1,g*iv(R0),g*(g-1)*h*iv(R0*R0)])        # (rho/R0)^g
    for _ in range(3):
        S0,S1=rnd.randrange(p),rnd.randrange(p)
        S=tser([S0,S1,h*(-(n-1)*c0*iv(s0)*S1-k2*S0)]); sn=tser([s0,c0,-K*s0*h])
        X,Y,G,A=[unk(v)*po*S for v in range(1,5)]
        a=rh+h*(rh*X); B=(b0*rh.inv())*(1+h*Y); C=1+G; E=sn*(1+G)       # C=r(1+GS), r=1
        cE=n*(n-1)*q%p*b0*b0%p                                          # c e0^2 with e0 = 1:  c|E|^2 = n(n-1)q
        At=rh+rh*A; Er,Et=At.d(0),At.d(1); ai,Bi,Ci,Ei=a.inv(),B.inv(),C.inv(),E.inv()
        def hess(u):
            u0,u1=u.d(0),u.d(1)
            return (u0.d(0)-B.d(0)*Bi*u0+B*B.d(1)*Ci*Ci*u1, u1.d(1)-C.d(1)*Ci*u1+C*C.d(0)*Bi*Bi*u0, u0.d(1)-B.d(1)*Bi*u0-C.d(0)*Ci*u1)
        lap=lambda H:H[0]*Bi*Bi+H[1]*Ci*Ci
        dot=lambda u,v:u.d(0)*v.d(0)*Bi*Bi+u.d(1)*v.d(1)*Ci*Ci
        Ha,HE=hess(a),hess(E); m=n-1
        K2=-1*(Bi*Ci*((C.d(0)*Bi).d(0)+(B.d(1)*Ci).d(1)))
        ee=cE*((Er*Er*Bi*Bi+Et*Et*Ci*Ci)*ai*ai); ni=iv(n)
        eq=[-1*(lap(Ha)*ai)-m*(dot(a,E)*ai*Ei)+La-(ni-1)*ee,
            K2-Ha[0]*Bi*Bi*ai-m*(HE[0]*Bi*Bi*Ei)+La+cE*(Er*Er*Bi*Bi*ai*ai)-ni*ee,
            K2-Ha[1]*Ci*Ci*ai-m*(HE[1]*Ci*Ci*Ei)+La+cE*(Et*Et*Ci*Ci*ai*ai)-ni*ee,
            -1*(Ha[2]*ai)-m*(HE[2]*Ei)+cE*(Er*Et*ai*ai),
            (m-1)*((1-dot(E,E))*Ei*Ei)-lap(HE)*Ei-dot(E,a)*Ei*ai+La-ni*ee]
        P,Q_=C*ai*Bi*Er,B*ai*Ci*Et
        eq.append(P.d(0)+Q_.d(1)+m*(E.d(0)*Ei*P+E.d(1)*Ei*Q_))
        for e in eq:
            assert e.c[0][0][0]==0,'background equation'
            rows.append(e.c[0][0][1:])
    return rank(rows),f2,q
def sq(a):
    a%=p; r=pow(a,(p+1)//4,p); return r if r*r%p==a else None
seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; rnd=random.Random(seed); R=lambda:rnd.randrange(2,p); bad=[]
def ok(t,c): print('  %-92s %s'%(t,'yes' if c else 'NO')); (None if c else bad.append(t))
def case(name,n,K):
    done=0; res=[]; ctl=[]; var=[]
    while done<3:
        N_=n or R(); s0=R(); c0=sq(1-K*s0*s0)
        if c0 is None: continue
        b0,g=R(),R(); f2=iv(b0*b0); q=(f2*iv(N_-1)+K)*iv(N_)%p; y=f2*g%p*(g+1)%p
        def roots(w4):                                     # (y-k^2-f2)^2 = f2^2 + w4 q k^2, solved for k^2
            hb=(y-f2+w4*q*iv(2))%p; w=sq(hb*hb-(y-f2)**2+f2*f2); return None if w is None else ((hb+w)%p,(hb-w)%p)
        k,v=roots(4*(N_-1)**2),roots(4*N_*(N_-1))
        if k is None or v is None: continue
        res+=[system(rnd,N_,K,s0,c0,b0,g,k2)[0]==3 for k2 in k]
        ctl.append(system(rnd,N_,K,s0,c0,b0,g,R())[0]==4); var+=[system(rnd,N_,K,s0,c0,b0,g,k2)[0]==4 for k2 in v]
        done+=1
    ok(name+': k^2 from the claimed formula: a static solution rho^g exists, one-dimensional',all(res)); ok(name+': control, random k^2: none',all(ctl))
    ok(name+': control, 4n(n-1) in place of 4(n-1)^2 under the root: none',all(var))
case('n random, K=1',None,1); case('n random, K=0',None,0); case('n=2, K=1',2,1); case('n=2, K=0',2,0); case('n=3, K=1',3,1)
print('RESULT','ALL CHECKS PASSED' if not bad else 'FAILED'); sys.exit(1 if bad else 0)
