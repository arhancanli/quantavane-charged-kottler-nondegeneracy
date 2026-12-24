"""check_converse.py: the converse of check_full_metric.py for omega not 0. For ARBITRARY Taylor coefficients of F^t_t, F^r_r, F_tr, G, a_t, a_r
the reduced equations are linear combinations of the components of the full linearised equations at a point ((E2) after adding the radial
derivative of (E1)); exact modulo 2^61-1. For l = 1 this holds for (E3), (E4) and the Maxwell equations, but not for (E1), (E2), (E6).
usage: python3 check_converse.py [seed]"""
import sys
from check_full_metric import *
from check_full_metric import p,iv,T_,smul,sadd,ssc,sinv,sd,R,reseed,run,finish
def rank(M):
    M=[r[:] for r in M]; rk=0
    for c in range(len(M[0])):
        q=next((i for i in range(rk,len(M)) if M[i][c]%p),None)
        if q is None: continue
        M[rk],M[q]=M[q],M[rk]; v=iv(M[rk][c]); M[rk]=[x*v%p for x in M[rk]]
        for i in range(len(M)):
            if i!=rk and M[i][c]: t=M[i][c]; M[i]=[(x-t*y)%p for x,y in zip(M[i],M[rk])]
        rk+=1
    return rk
def cand(n,curved,par,unk):               # the reduced equations at r0 for one basis jet
    N=n-1; L,M,Q2,e,k2,sg,r0,s0,s1=par
    if curved: K=(1-s1*s1)*iv(s0*s0)%p
    else: K=0
    w2=-sg*sg%p; rs=[r0,1]+[0]*(T_-2); ri=sinv(rs)
    def pw(k):
        o=[1]+[0]*(T_-1)
        for _ in range(abs(k)): o=smul(o,rs if k>0 else ri)
        return o
    f=sadd(ssc(pw(0),K),ssc(pw(2),L),ssc(pw(-N),-2*M),ssc(pw(-2*N),Q2)); fi=sinv(f); f1=sd(f); B=sadd(smul(rs,f1),ssc(f,-2)); m=(k2-n*K)%p
    P,Rr,Ft,G,At,Ar=[[(1 if (u,o)==unk else 0) for o in range(T_)] for u in range(6)]
    Z=ssc(smul(f,Ft),iv(sg)); h=iv(2)
    # omega = -(r^n)(d_r a_t - d_t a_r) + e(n G - F^c_c/2) up to a common sign fixed by the Maxwell equation; al = -omega/(e k^2)
    curl=sadd(sd(At),ssc(Ar,-sg)); om=sadd(ssc(smul(pw(n),curl),-1),ssc(sadd(ssc(G,n),ssc(sadd(P,Rr),-h)),-e)); om=ssc(om,-1); al=ssc(om,-iv(e*k2)); b=sd(al)
    o={}
    o['E1']=sadd(P,Rr,ssc(G,2*(n-2)))
    o['Maxwell t: a_t = -e r^(2-n) f al\'']=sadd(At,ssc(smul(smul(pw(2-n),f),b),e))
    o['Maxwell r: a_r = iw e r^(2-n) al/f']=sadd(Ar,ssc(smul(smul(pw(2-n),fi),al),-sg*e))
    o['E4']=sadd(ssc(smul(smul(rs,f),sd(G)),2),ssc(smul(B,G),-1),ssc(smul(f,Rr),-1),ssc(smul(ri,Z),-k2*iv(n)))
    o['E3']=sadd(sd(Z),ssc(smul(ri,Z),n-2),ssc(Rr,-1),ssc(G,-2*N),ssc(smul(pw(-2*N),al),-2*n*N*Q2))
    o['E2']=sadd(sd(Rr),ssc(sd(G),-2),ssc(smul(ri,G),-2*(n-2)),ssc(smul(smul(fi,fi),Z),-w2),ssc(smul(smul(f1,fi),sadd(Rr,ssc(P,-1))),h),ssc(smul(ri,Rr),n-2),ssc(smul(pw(2-2*n),b),-2*n*N*Q2))
    H=sadd(ssc(pw(0),m),ssc(pw(-N),n*(n+1)*M),ssc(pw(-2*N),-n*n*Q2)); qt=ssc(pw(-2*N),Q2)
    cZ=ssc(smul(sadd(ssc(rs,w2),ssc(f1,k2*iv(2*n))),fi),-1)
    cG=sadd(ssc(smul(pw(2),fi),2*w2),ssc(smul(smul(smul(rs,f1),B),fi),-iv(2)),ssc(H,-2*(n-2)*iv(n)),ssc(pw(0),2*N*m*iv(n)),ssc(qt,2*n*N))
    o['E6']=sadd(ssc(smul(H,Rr),iv(n)),ssc(smul(cZ,Z),-1),ssc(smul(cG,G),-1),ssc(smul(qt,al),-2*k2*N),ssc(smul(smul(smul(qt,rs),f),b),-2*n*N))
    r={k:v[0] for k,v in o.items()}; r["E1'"]=o['E1'][1]; r['control: E4 with k^2+1']=(o['E4'][0]-smul(ri,Z)[0]*iv(n))%p
    return r
if __name__=='__main__':
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 1; reseed(200+seed); tests=[]; Us=[(u,o) for u in range(6) for o in range(3)]
    for n,cu,l1 in ((2,1,0),(3,0,0),(4,0,0),(2,1,1)):
        par=[R() for _ in range(9)]
        if l1:
            s0,s1=par[7],par[8]; K=(1-s1*s1)*iv(s0*s0)%p; par[4]=n*K%p; Y0=R(); YS=[(Y0,-K*Y0*s0*iv(s1)%p)]   # l = 1: Y = cos theta
        else: YS=[(R(),R()),(R(),R())]
        cols=[sum((run('scalar',n,cu,par=par,unk=u,Yi=Yi)[1] for Yi in YS),[]) for u in Us]
        A=[list(x) for x in zip(*cols)]; C_=[cand(n,cu,par,u) for u in Us]; r0=rank(A); A1=A+[[c["E1'"] for c in C_]]; r1=rank(A1)
        print('D = %d, %s%s: rank of the equations at the point %d'%(n+2,'any K' if cu else 'K = 0',', l = 1' if l1 else '',r0))
        for k in C_[0]:
            if k=="E1'": continue
            row=[c[k] for c in C_]; s=rank(A+[row])==r0; t=rank(A1+[row])==r1
            if l1: want=not(k in('E1','E2','E6') or k.startswith('control')); got=s
            else: want=not k.startswith('control'); got=t if k=='E2' else s
            tests.append(('n=%d l1=%d %s'%(n,l1,k),got==want)); print('   %-40s follows: %-5s expected: %s'%(k,got,want))
    finish(tests)
