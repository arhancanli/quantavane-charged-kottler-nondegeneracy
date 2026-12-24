"""check_dyonic.py: Section 10 (dyonic holes, n = 2). usage: [seed]
Part 1, exact modulo 2^61-1 with random parameters: the conditions at infinity, the boundary terms, the relation (om^2+1) W_0 = -8 Q^2 a_1 for l = 1 in two ways,
the exceptional curve. Part 2, floating point, samples, not extremal: l_S = X_0/X_1 and l_V = y_0/y_1 of the electric hole are positive, and l_S for m -> 0,
which does not use the relation for l = 1, tends to the value for l = 1, which does."""
import math,random,sys
p=(1<<61)-1; iv=lambda a:pow(a%p,p-2,p); seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; rnd=random.Random(seed); R=lambda:rnd.randrange(2,p); bad=[]
def ok(t,c): print('  %-112s %s'%(t,'yes' if c else 'NO')); (None if c else bad.append(t))
z=lambda a:a%p==0
def rank(M):
    M=[r[:] for r in M]; rk=0
    for c in range(len(M[0])):
        t=next((i for i in range(rk,len(M)) if M[i][c]%p),None)
        if t is None: continue
        M[rk],M[t]=M[t],M[rk]; w=iv(M[rk][c]); M[rk]=[y*w%p for y in M[rk]]
        for i in range(rk+1,len(M)):
            if M[i][c]: q=M[i][c]; M[i]=[(y-q*u)%p for y,u in zip(M[i],M[rk])]
        rk+=1
    return rk
print('Part 1, exact')
u,v,c,s=R(),R(),R(),R(); y0,X0,y1,X1=s*u,-c*u,c*v,s*v
ok('(44): c y_0 + s X_0 = 0 and c X_1 - s y_1 = 0 give y_0 y_1 + X_0 X_1 = 0',z(c*y0+s*X0) and z(c*X1-s*y1) and z(y0*y1+X0*X1))
ok('   control: the opposite sign in the second condition does not',not z(y0*(-y1)+X0*X1))
Q2,W0,a0,a1,A,m=[R() for _ in range(6)]; D=A*A+4*m*Q2; h=iv(2); up,um,dup,dum=W0*h+A*a0,A*W0-8*Q2*m*a0,A*a1,-8*Q2*m*a1
ok('boundary terms, m > 0: (m/16Q^2) p_-u_-\'u_- + p_+u_+\'u_+ = D a_0 a_1, W_0 cancels',z(m*iv(16*Q2)*dum*um*iv(m*m)+dup*up-D*a0*a1))
w2=R(); W=-8*Q2*a1*iv(w2+1)
ok('l = 1: u_+\'u_+/A_0^2 = a_0a_1 - 4Q^2 a_1^2/(A_0(om^2+1))',z(A*a1*(W*h+A*a0)*iv(A*A)-a0*a1+4*Q2*a1*a1*iv(A*(w2+1))))
rh,qe,Qm2,K=R(),R(),R(),R()
ok('r_h^2 d(4 pi T)/dr_h = 3r_h^2 - (K - q_e - 3q_m) at fixed Phi_e, Q_m',z(rh**2*(3-(K-qe)*iv(rh**2)+3*Qm2*iv(rh**4))-(3*rh**2-(K-qe-3*Qm2*iv(rh**2)))))
# first way: formal series in x = 1/r for G,Z,R,a in (14), (17) to (19), l = 1; a = a_0 - a_1 x + ...
def series(w2,M,Q2,sign):
    N=8; names=[(u,i) for u in 'GZRa' for i in range(-1,N)]; idx={u:i for i,u in enumerate(names)}; rows={}
    f={-2:1,0:1,1:-2*M,2:Q2}; f1={-1:2,2:2*M,3:-2*Q2}; B={0:-2,1:6*M,2:-4*Q2}; H={1:6*M,2:-4*Q2}
    def mul(P,q):
        o={}
        for i,a in P.items():
            for j,b in q.items(): o[i+j]=(o.get(i+j,0)+a*b)%p
        return o
    def add(eq,P,u,der=0):                                              # P * (d/dr)^der u
        for i in range(-1,N):
            if u in 'GRa' and i<0: continue
            c,j=1,i
            for _ in range(der): c,j=-c*j,j+1
            for e,a in P.items(): k=(eq,e+j); rows.setdefault(k,{}); rows[k][idx[(u,i)]]=(rows[k].get(idx[(u,i)],0)+a*c)%p
    sc=lambda P,c,s=0:{i+s:a*c%p for i,a in P.items()}
    add('E4',sc(f,2,-1),'G',1); add('E4',sc(B,-1),'G'); add('E4',sc(f,-1),'R'); add('E4',{1:-1},'Z')
    add('E3',{0:1},'Z',1); add('E3',{0:-1},'R'); add('E3',{0:-2},'G'); add('E3',{2:-4*Q2},'a')
    add('E6',sc(mul(H,f),iv(2)),'R'); add('E6',{-1:w2},'Z'); add('E6',sc(f1,iv(2)),'Z'); add('E6',{-2:-2*w2},'G'); add('E6',sc(mul(f1,B),iv(2),-1),'G'); add('E6',sc(f,-4*Q2,2),'G')
    add('E6',sc(f,-4*Q2,2),'a'); add('E6',sc(mul(f,f),-4*Q2,1),'a',1)
    add('Mx',mul(f,f),'a',2); add('Mx',mul(f,f1),'a',1); add('Mx',{0:-w2},'a'); add('Mx',sc(f,-2,2),'a'); add('Mx',sc(f,-2,2),'G')
    use=[[r.get(i,0) for i in range(len(names))] for (eq,o),r in rows.items() if o<={'E4':3,'E3':4,'E6':2,'Mx':2}[eq]]
    e=lambda t:[sum(c for (k,c) in t if idx[k]==i)%p for i in range(len(names))]
    use.append(e([(('G',0),1)]))                                        # G -> 0
    # W_0 = 2(2 G_1 - Z_0), a_1 = -(coefficient of x in a):  (om^2+1) W_0 + sign 8 Q^2 a_1 = 0
    T=e([(('Z',0),-2*(w2+1)),(('G',1),4*(w2+1)),(('a',1),-sign*8*Q2)]); r0=rank(use)
    return rank(use+[T])==r0, rank(use+[e([(('a',1),1)])])==r0+1
a,b=series(R(),R(),R(),1); ok('(45), first way: (om^2+1) W_0 = -8Q^2 a_1 follows from (14), (17) to (19) and G -> 0',a); ok('   a_1 is not forced to vanish',b)
ok('   control: the opposite sign is rejected',not series(R(),R(),R(),-1)[0])
# second way: (22), (14) and (23) for u_+ to the order r^-2; unknowns W0,w1,w2,a0,a1,a^(2): W = W0+w1/r+w2/r^2, a = a0-a1/r+a2/r^2
w2_,M,Q2=R(),R(),R(); A=6*M; et=4*Q2*iv(A)
U=[[h,0,0,A,0,0],[0,h,0,-A*et,-A,0],[0,0,h,0,A*et,A]]                   # u_+ = W/2 + A_0 a - 4Q^2 a/r, coefficients of 1, 1/r, 1/r^2
rows=[[0,1,0,-8*Q2,0,0],[1,0,-2,0,-8*Q2,0],[0,0,0,-(w2_+2),0,2],[(2*U[2][i]+2*et*U[1][i]-(2+w2_)*U[0][i])%p for i in range(6)]]
rows=[[x%p for x in r] for r in rows]
ok('(45), second way: from (22), (14) and (23) for u_+',rank(rows+[[w2_+1,0,0,0,8*Q2,0]])==rank(rows)==4 and rank(rows+[[w2_+1,0,0,0,-8*Q2%p,0]])==5)
# ---------------------------------------------------------------- Part 2: r_h = 1, f = K + L r^2 - (K+L+q)/r + q/r^2, om = j f'(1)/2
def integ(rhs,t0,t1,N,v):
    d=(t1-t0)/N; t=t0
    for _ in range(N):
        a=rhs(t,v); b=rhs(t+d/2,[x+d/2*y for x,y in zip(v,a)]); c=rhs(t+d/2,[x+d/2*y for x,y in zip(v,b)]); e=rhs(t+d,[x+d*y for x,y in zip(v,c)])
        v=[x+d/6*(p_+2*q_+2*r_+s_) for x,p_,q_,r_,s_ in zip(v,a,b,c,e)]; t+=d
    return v
def lengths(K,L,q,m,j,rmax=3e4,M=300,vec=True):
    x=K+L+q; k2=m+2*K; f1=2*L+x-2*q; om=j*f1/2; A=1.5*x+math.sqrt(2.25*x*x+4*m*q); g=j/2; T=(math.log(1e-5),math.log(rmax),M); R0=1+rmax
    F=lambda rho:rho*(L*((1+rho)**3+(1+rho)**2+1+rho)+K*(1+rho)-q)/(1+rho)**2
    def master(sg):
        H=(lambda r:(m+A/r,-A/r/r)) if sg<0 else (lambda r:(1-4*q/A/r,4*q/A/r/r))
        def rhs(t,v):
            rho=math.exp(t); r=1+rho; ff=F(rho); h,h1=H(r); hh=h*h; return [rho*v[1]*hh/ff,rho*(k2*(1+r*h1/h)/(r*r*hh)+om*om/(ff*hh))*v[0]]
        h,h1=H(1.); u,P=integ(rhs,*T,[1.,f1*g/h**2 if j else 1e-5*k2*(1+h1/h)/h**2]); hi=H(1e99)[0]; return u+P*hi*hi/(L*R0),P
    vp,Dp=master(1); b=A/Dp                                             # a_1 = 1: lim p_+u_+' = A_0, lim p_-u_-' = -8Q^2/m
    if m>0: vm,Dm=master(-1); lS=(2*A*b*vp+8*q/(m*Dm)*vm)/(2*(A*A+4*m*q)); lw=None
    else: mo=4*q/(A*(om*om/L+1)); lS=b*vp/A+mo; lw=b*vp/A-mo            # W_0 = -8q/(om^2/L+1); lw: opposite sign
    lV=None
    if vec:
        def rv(t,v):
            rho=math.exp(t); r=1+rho; ff=F(rho); a,Z,y,Y=v; s=a+y; return [rho*Z*r*r/ff,rho*(om*om*a/(r*r*ff)+m*s/r**4),rho*Y/ff,rho*(om*om*y/ff+(m+2*K)*y/r**2+4*q*s/r**4)]
        e=1e-5; S=[integ(rv,*T,[z0,f1*g*z0 if j else e*m*(z0+y0),y0,f1*g*y0 if j else e*((m+2*K)*y0+4*q*(z0+y0))]) for z0,y0 in((1.,0.),(0.,1.))]
        al=-S[1][1]/S[0][1]; Y0=al*S[0][2]+S[1][2]; Y1=al*S[0][3]+S[1][3]; lV=(Y0+Y1/(L*R0))/Y1
    return lS,lV,lw
print('Part 2, floating point'); rn=random.Random(seed+2); lo=[9e9,9e9]; cnt=0
while cnt<14:
    K=rn.choice([1,1,0,-1]); L=10**rn.uniform(-1,1); qm=3*L+K
    if qm<=0: continue
    m=rn.choice([4.,10.,18.]) if K==1 else (10**rn.uniform(0,1) if K==0 else 2+10**rn.uniform(0,1)); a=lengths(K,L,qm*rn.uniform(.05,.97),m,rn.choice([0,1])); lo=[min(lo[0],a[0]),min(lo[1],a[1])]; cnt+=1
ok('l_S > 0 and l_V > 0 in 14 samples (smallest %.4f, %.4f)'%tuple(lo),min(lo)>0)
print('    L     q    om/(2pi/beta)   l_S, m = 1e-3    l = 1    l = 1 with the opposite sign in (45)'); g1=g2=True
for L,q,j in ((1.5,.95,0),(1.5,.95,1),(1.8,6.2,0),(.13,1.17,1)):
    a=lengths(1,L,q,1e-3,j,3e9,700,False)[0]; b,_,w=lengths(1,L,q,0.,j,3e9,700,False); print('  %5.2f %5.2f   %d  %18.5f %12.5f %12.5f'%(L,q,j,a,b,w)); g1&=abs(a-b)<3e-3; g2&=abs(a-w)>.05
ok('l_S for m = 1e-3 is close to the value for l = 1',g1); ok('   control: with the opposite sign in (45) it is not',g2)
print('RESULT','ALL CHECKS PASSED' if not bad else 'FAILED'); sys.exit(1 if bad else 0)
