"""usage: dqmc_check.py [blocks, 3000]   (needs ./dqmc, see dqmc_runs.sh)   Checks of dqmc.cpp: U = 0 against Fermi functions, 2x2 cluster against exact diagonalization."""
import os, subprocess, sys, numpy as np, itertools
def run(*a):
    o=subprocess.run([os.path.dirname(os.path.abspath(__file__))+"/dqmc",*map(str,a)],capture_output=True,text=True,check=True).stdout.splitlines()
    return np.array([l.split()[1:] for l in o if l[0]!='#'],float)
L,beta=4,3.
k=2*np.pi*np.arange(L)/L; e=-2*(np.cos(k)[:,None]+np.cos(k)[None,:]); f=1/(1+np.exp(beta*e))
def lind(a,b):
    e2=np.roll(e,(-a,-b),(0,1)); f2=1/(1+np.exp(beta*e2)); d=e2-e
    with np.errstate(all='ignore'): x=np.where(abs(d)>1e-9,(f-f2)/d,beta*f*(1-f))
    return 2*x.mean()
qs=[(i,j) for i in range(L//2+1) for j in range(i+1)]
for S in (30,60):
    r=run(L,beta,0,S,0,1,1,1)[0]; print("U=0 slices",S,"max rel. deviation m, n, 2Sx:",*(max(abs(r[3*i+c]/lind(*q)-1) for i,q in enumerate(qs)) for c in (0,1,2)))
# 2x2 cluster with periodic boundaries (bonds counted twice, as in dqmc), U = 2
L,N,U=2,4,2.; dim=4**N
K=np.zeros((N,N))
for x in range(L):
    for y in range(L):
        for dx,dy in((1,0),(0,1)):
            i,j=x*L+y,((x+dx)%L)*L+(y+dy)%L; K[i,j]-=1; K[j,i]-=1
I,Z,A=np.eye(2),np.diag([1.,-1.]),np.array([[0,1.],[0,0]])
def op(p):
    m=np.eye(1)
    for q in range(2*N): m=np.kron(m,Z if q<p else A if q==p else I)
    return m
c=[op(p) for p in range(2*N)]; n=[x.T@x for x in c]
H=sum(K[i,j]*c[i+s*N].T@c[j+s*N] for i in range(N) for j in range(N) for s in(0,1) if K[i,j])+U*sum((n[i]-.5*np.eye(dim))@(n[i+N]-.5*np.eye(dim)) for i in range(N))
w,v=np.linalg.eigh(H); p=np.exp(-beta*(w-w[0])); p/=p.sum()
ex=[]
for a,b in[(0,0),(1,0),(1,1)]:
    ph=[np.cos(np.pi*(a*(i//L)+b*(i%L))) for i in range(N)]
    for s in(-1,1):
        O=sum(ph[i]*(n[i]+s*n[i+N]) for i in range(N)); O=v.T@O@v
        if s==1: O=O-(np.trace(np.diag(p)@O))*np.eye(dim)
        dw=w[:,None]-w[None,:]
        with np.errstate(all='ignore'): g=np.where(abs(dw)>1e-9,(p[None,:]-p[:,None])/dw,beta*p[:,None])
        ex.append((O**2*g).sum()/N)
    ex.append(ex[-2])
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(2) as P: R=dict(zip((30,60),P.map(lambda S: run(2,beta,U,S,500,20,int(sys.argv[1]) if len(sys.argv)>1 else 3000,7),(30,60))))
print("2x2, U=2, beta=3: exact",np.round(ex,5))
for S,r in R.items(): print("  slices",S,np.round(r.mean(0),5),"+-",np.round(r.std(0,ddof=1)/len(r)**.5,5))
m=[(4*R[60].mean(0)-R[30].mean(0))/3][0]; err=np.hypot(4*R[60].std(0,ddof=1),R[30].std(0,ddof=1))/3/len(R[30])**.5
print("  dtau -> 0  ",np.round(m,5),"+-",np.round(err,5)," pulls",np.round((m-ex)/err,1))
