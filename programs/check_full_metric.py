"""check_full_metric.py: the linearised Einstein-Maxwell equations computed from the full metric and potential in Riemannian signature,
with e^(sg t), sg^2 = -omega^2, and c e^2 = -n(n-1)Q^2; Taylor polynomials in t, r, theta, exact modulo 2^61-1. It does not use the master
equations or the printed equations of other papers. Tested: every solution of the reduced equations of the paper solves all components.
Scalar type and l = 1 (omega = 0 included), vector type, tensor type; D = 4 with arbitrary K, D = 5, 6 with K = 0.
usage: python3 check_full_metric.py [seed]"""
import random, sys
p=(1<<61)-1; iv=lambda a:pow(a%p,p-2,p)
mon=[(a,b,c) for a in range(3) for b in range(3) for c in range(3) if a+b+c<=2]; ix={m:i for i,m in enumerate(mon)}; NM=len(mon)
MT=[(i,j,ix[tuple(x+y for x,y in zip(a,b))]) for i,a in enumerate(mon) for j,b in enumerate(mon) if sum(a)+sum(b)<=2]
class J:                                   # a + eps b, polynomials of total degree <= 2 in (t,r,theta)
    __slots__=('a','b')
    def __init__(s,a,b=None): s.a=a; s.b=b
    def __add__(s,o): return J([(x+y)%p for x,y in zip(s.a,o.a)], o.b if s.b is None else s.b if o.b is None else [(x+y)%p for x,y in zip(s.b,o.b)])
    def sc(s,c): return J([x*c%p for x in s.a],None if s.b is None else [x*c%p for x in s.b])
    def __sub__(s,o): return s+o.sc(-1)
    def __mul__(s,o):
        def m(x,y):
            r=[0]*NM
            for i,j,k in MT:
                if x[i] and y[j]: r[k]+=x[i]*y[j]
            return [v%p for v in r]
        a=m(s.a,o.a); b=None
        if s.b is not None: b=m(s.b,o.a)
        if o.b is not None: c=m(s.a,o.b); b=c if b is None else [(x+y)%p for x,y in zip(b,c)]
        return J(a,b)
    def d(s,v):
        if v>2: return O
        def D(x):
            r=[0]*NM
            for i,mm in enumerate(mon):
                if mm[v]: q=list(mm); q[v]-=1; r[ix[tuple(q)]]=x[i]*mm[v]%p
            return r
        return J(D(s.a),None if s.b is None else D(s.b))
    def inv(s):
        y=C(iv(s.a[0]))
        for _ in range(3): y=y*(C(2)-s*y)
        return y
    def eps(s): return J([0]*NM,s.a[:])
def C(c): return J([c%p]+[0]*(NM-1))
O=C(0)
def ser(c,v):                              # one-variable series -> jet
    a=[0]*NM
    for i in range(3): m=[0,0,0]; m[v]=i; a[ix[tuple(m)]]=c[i]%p
    return J(a)
T_=7
def smul(a,b): return [sum(a[i]*b[j-i] for i in range(j+1))%p for j in range(T_)]
def sadd(*x): return [sum(c)%p for c in zip(*x)]
def ssc(a,c): return [x*c%p for x in a]
def sinv(a):
    y=[iv(a[0])]
    for j in range(1,T_): y.append(-y[0]*sum(a[i]*y[j-i] for i in range(1,j+1))%p)
    return y
def sd(a): return [(i+1)*a[i+1]%p for i in range(T_-1)]+[0]
rnd=random.Random(11); R=lambda:rnd.randrange(2,p)
def reseed(k): rnd.seed(k)
def solve(step,y0,ncomp):                 # first-order linear system y' = step(y) as power series
    y=[[a]+[0]*(T_-1) for a in y0]
    for j in range(T_-1):
        d=step(y)
        for c in range(ncomp): y[c][j+1]=d[c][j]*iv(j+1)%p
    return y
def run(kind,n,curved,mut=0,static=False,orient=1,par=None,unk=None,Yi=None):
    """returns (violated background equations, violated perturbed equations). With unk = (u, o) only the Taylor coefficient o of the field
    number u of (F^t_t, F^r_r, F_tr, G, a_t, a_r) is 1 and the values of all perturbed equations at the point are returned instead."""
    N=n-1; L,M,Q2,e,k2,sg,r0,s0,s1=par or [R() for _ in range(9)]
    if static: sg=0
    if curved: assert n==2; K=(1-s1*s1)*iv(s0*s0)%p
    else: K=0; s0,s1=1,0
    if kind=='l1': k2=n*K%p
    w2=-sg*sg%p; c=-n*N*Q2*iv(e*e)%p; ik=iv(k2)
    rs=[r0,1]+[0]*(T_-2); ri=sinv(rs)
    def pw(k):
        o=[1]+[0]*(T_-1)
        for _ in range(abs(k)): o=smul(o,rs if k>0 else ri)
        return o
    f=sadd(ssc(pw(0),K),ssc(pw(2),L),ssc(pw(-N),-2*M),ssc(pw(-2*N),Q2)); fi=sinv(f); f1=sd(f); B=sadd(smul(rs,f1),ssc(f,-2))
    D=n+2; g=[[O]*D for _ in range(D)]; A=[O]*D
    a0=[0]*T_; pn=pw(-n)
    for i in range(T_-1): a0[i+1]=e*pn[i]*iv(i+1)%p
    s=[s0,s1]
    for i in range(T_-2): s.append(-K*s[i]*iv((i+1)*(i+2))%p)
    st=ssc(sd(s),1); cot=smul(st,sinv(s))
    Y=list(Yi or (R(),R()))                            # Y'' = -(s'/s) Y' - k_Y^2 Y
    for i in range(T_-2):
        y1=[(j+1)*Y[j+1]%p if j+1<len(Y) else 0 for j in range(T_)]; Y.append((-sum(cot[a]*y1[i-a] for a in range(i+1))-k2*Y[i])*iv((i+1)*(i+2))%p)
    ex=J([0]*NM); ex=ser([1,sg,sg*sg*iv(2)],0); Rj=lambda x:ser(x,1); Th=lambda x:ser(x,2)
    g[0][0]=Rj(f); g[1][1]=Rj(fi); r2=Rj(pw(2)); g[2][2]=r2; g[3][3]=r2*Th(smul(s,s))
    for i in range(4,D): g[i][i]=r2
    A[0]=Rj(a0); g0=[g[i][i] for i in range(D)]
    if kind in('scalar','l1'):
        if unk is None:
            m=(k2-n*K)%p; H=sadd(ssc(pw(0),m),ssc(pw(-N),n*(n+1)*M),ssc(pw(-2*N),-n*n*Q2)); nH=ssc(sinv(H),n); qt=ssc(pw(-2*N),Q2)
            cZ=ssc(smul(sadd(ssc(rs,w2),ssc(f1,k2*iv(2*n))),fi),-1)
            cG=sadd(ssc(smul(pw(2),fi),2*w2),ssc(smul(smul(smul(rs,f1),B),fi),-iv(2)),ssc(H,-2*(n-2)*iv(n)),ssc(pw(0),2*N*m*iv(n)),ssc(qt,2*n*N))
            ca=ssc(qt,2*k2*N); cb=ssc(smul(smul(qt,rs),f),2*n*N)
            RR=lambda y:smul(nH,sadd(smul(cZ,y[1]),smul(cG,y[0]),smul(ca,y[2]),smul(cb,y[3])))
            def step(y):
                G,Z,al,b=y; Rr=RR(y)
                dG=smul(ssc(smul(ri,fi),iv(2)),sadd(smul(B,G),smul(f,Rr),ssc(smul(ri,Z),k2*iv(n))))
                dZ=sadd(ssc(smul(ri,Z),-(n-2)),Rr,ssc(G,2*N+mut),ssc(smul(pw(-2*N),al),2*n*N*Q2))
                db=sadd(smul(b,sadd(ssc(smul(f1,fi),-1),ssc(ri,n-2))),smul(sadd(ssc(smul(fi,fi),w2),ssc(smul(pw(-2),fi),k2)),al),ssc(smul(smul(pw(-2),fi),G),2*N))
                return [dG,dZ,b,db]
            y=solve(step,[R() for _ in range(4)],4); G,Z,al,b=y; Rr=RR(y); P=sadd(ssc(Rr,-1),ssc(G,-2*(n-2)))
            Ft=ssc(smul(fi,Z),sg); At=ssc(smul(smul(pw(2-n),f),b),-e); Ar=ssc(smul(smul(pw(2-n),fi),al),sg*e)
        else: P,Rr,Ft,G,At,Ar=[[1 if (u,o)==unk else 0 for o in range(T_)] for u in range(6)]
        YE=(Th(Y)*ex); h=lambda i,j,x:g.__setitem__(i,g[i][:j]+[g[i][j]+x.eps()]+g[i][j+1:])
        h(0,0,Rj(smul(f,P))*YE); h(1,1,Rj(smul(fi,Rr))*YE); x=Rj(Ft)*YE; h(0,1,x); h(1,0,x)
        for i in range(2,D): h(i,i,g0[i]*Rj(ssc(G,2))*YE)
        A[0]=A[0]+(Rj(At)*YE).eps(); A[1]=(Rj(Ar)*YE).eps()
    if kind=='vector':
        mV=(k2-2*N*K)%p                    # Hodge eigenvalue k2 = m_V + 2NK
        V=smul(s,sd(Y)) if curved else Y   # V = *dY or cos(k theta) d phi
        def step(y):
            z,z1,u,u1=y; q=smul(pw(-n-2),sadd(z,u))
            # r^-n f z'' = m_V r^(-n-2)(z+y) - (r^-n f)' z' + w^2 r^-n z/f  ;  same for y with r^(n-2)
            dz=sadd(smul(smul(pw(n),fi),ssc(q,mV)),smul(sadd(ssc(ri,n),ssc(smul(f1,fi),-1)),z1),ssc(smul(smul(fi,fi),z),w2))
            du=sadd(smul(smul(pw(2-n),fi),sadd(ssc(smul(pw(n-4),u),k2),ssc(q,(2*n*N+mut)*Q2))),smul(sadd(ssc(ri,-(n-2)),ssc(smul(f1,fi),-1)),u1),ssc(smul(smul(fi,fi),u),w2))
            return [z1,dz,u1,du]
        y=solve(step,[R() for _ in range(4)],4); z,z1,u,u1=y; v0=-2*c*e*iv(mV)*orient%p
        Bt=ssc(smul(smul(pw(-n),f),z1),v0); Br=ssc(smul(smul(pw(-n),fi),z),-v0*sg)     # B^a = r^-n eps^(ba) D_b v / m_V, eps^(rt) = orient
        VE=Th(V)*ex; x=(r2*Rj(Bt)*VE).eps(); g[0][3]=x; g[3][0]=x; x=(r2*Rj(Br)*VE).eps(); g[1][3]=x; g[3][1]=x; A[3]=(Rj(u)*VE).eps()
    if kind=='tensor':
        def step(y):
            q,q1=y; return [q1,sadd(smul(sadd(ssc(ri,-n),ssc(smul(f1,fi),-1)),q1),ssc(smul(smul(fi,fi),q),w2),ssc(smul(smul(pw(-2),fi),q),k2+mut))]
        q=solve(step,[R(),R()],2)[0]; x=r2*Rj(ssc(q,2))*Th(Y)*ex; g[3][3]=g[3][3]+x.eps(); g[4][4]=g[4][4]-x.eps()
    # inverse metric to first order in eps (background diagonal)
    gi0=[J(g[i][i].a).inv() for i in range(D)]; gi=[[O]*D for _ in range(D)]; z0=[0]*NM
    for i in range(D):
        for j in range(D):
            x=gi0[i] if i==j else O
            if g[i][j].b is not None: x=x-(gi0[i]*J(g[i][j].b)*gi0[j]).eps()
            gi[i][j]=x
    nz=lambda x:x.b is not None or any(x.a)
    dg=[[[g[i][j].d(k) for k in range(D)] for j in range(D)] for i in range(D)]; h2=iv(2)
    low=[[[ (dg[l][i][j]+dg[l][j][i]-dg[i][j][l]).sc(h2) for j in range(D)] for i in range(D)] for l in range(D)]
    def S(it):
        r=O
        for x,y in it:
            if nz(x) and nz(y): r=r+x*y
        return r
    Ga=[[[S((gi[a][l],low[l][i][j]) for l in range(D)) for j in range(D)] for i in range(D)] for a in range(D)]
    tr=[S((Ga[l][i][l],C(1)) for l in range(D)) for i in range(D)]
    F=[[A[j].d(i)-A[i].d(j) for j in range(D)] for i in range(D)]
    Fu=[[S((gi[i][a],F[a][j]) for a in range(D)) for j in range(D)] for i in range(D)]           # F^i_j
    Fuu=[[S((Fu[i][a],gi[a][j]) for a in range(D)) for j in range(D)] for i in range(D)]
    F2=S((F[i][j],Fuu[i][j]) for i in range(D) for j in range(D)); bad=[]; bg=[]
    for i in range(D):
        for j in range(i,D):
            Rij=O
            for l in range(D): Rij=Rij+Ga[l][i][j].d(l)
            Rij=Rij-tr[i].d(j)+S((tr[l],Ga[l][i][j]) for l in range(D))-S((Ga[l][j][a],Ga[a][i][l]) for l in range(D) for a in range(D))
            FF=S((F[a][i],Fu[a][j]) for a in range(D))
            E=Rij+g[i][j].sc((n+1)*L)-(FF-(F2*g[i][j]).sc(iv(2*n))).sc(c)
            if E.a[0]: bg.append((i,j))
            v=E.b[0] if E.b is not None else 0
            if unk is not None: bad.append(v)
            elif v: bad.append((i,j))
    for j in range(D):
        # sqrt(g) through its logarithmic derivative = tr
        x=O
        for m in range(D): x=x+Fuu[m][j].d(m)
        x=x+S((tr[m],Fuu[m][j]) for m in range(D))
        if x.a[0]: bg.append(('J',j))
        v=x.b[0] if x.b is not None else 0
        if unk is not None: bad.append(v)
        elif v: bad.append(('J',j))
    return bg,bad
def finish(tests):
    bad=[a for a,b in tests if not b]
    for a in bad: print('  not as expected:',a)
    print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d CHECK(S) FAILED'%len(bad)); sys.exit(1 if bad else 0)
if __name__=='__main__':
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; reseed(100+seed); tests=[]
    T=[('scalar',2,1),('scalar',2,1,0,True),('scalar',3,0),('scalar',3,0,0,True),('scalar',4,0),('l1',2,1),('l1',2,1,0,True),('vector',2,1),('vector',2,1,0,True),('vector',3,0),('tensor',3,0),('tensor',4,0)]
    for x in T:
        bg,bad=run(*x); ok=not bg and not bad; tests.append((str(x),ok))
        print('%-7s D = %d, %s, omega %s: background and perturbed equations hold: %s'%(x[0],x[1]+2,'any K' if x[2] else 'K = 0','= 0' if len(x)>4 else 'not 0',ok))
    for x,t in ((('scalar',2,1,1),'(E3) with a changed coefficient'),(('vector',2,1,1),'the Maxwell equation of the vector type with a changed coefficient'),(('vector',3,0,0,False,-1),'the vector type with the other relative sign of metric and potential'),(('tensor',3,0,1),'the tensor equation with a changed coefficient')):
        bg,bad=run(*x); ok=not bg and bool(bad); tests.append(('control: '+t,ok)); print('control:',t,'is rejected:',ok)
    finish(tests)
