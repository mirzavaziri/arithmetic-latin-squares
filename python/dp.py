# class count via per-node closed form kappa + recursion over tree depth (columns exchangeable)
from functools import lru_cache
from itertools import product
from math import comb, factorial
import sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
@lru_cache(None)
def kappa(q,r,s,t,a,b):
    # classes of the q x r grid (rows=c2, cols=c3): cols S (first s, first a of them forced constant), rows T (first t, first b forced)
    par=list(range(q*r))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]];x=par[x]
        return x
    def u(x,y): par[f(x)]=f(y)
    for c in range(a):
        for i in range(q): u(i*r+c,0*r+c)
    for i in range(b):
        for c in range(r): u(i*r+c,i*r+0)
    for c in range(s):
        for i2 in range(t):
            cells=[i*r+c for i in range(q) if i!=i2]+[i2*r+c2 for c2 in range(r) if c2!=c]
            for x in cells: u(x,cells[0])
    return sum(1 for x in range(q*r) if f(x)==x)
def kappa_closed(q,r,s,t,a,b):
    if s==0 and t==0: return q*r
    if t==0: return q*r-a*(q-1)
    if s==0: return q*r-b*(r-1)
    return 1+(q-t)*(r-s)+(1 if (s==1 and t==1 and a==0 and b==0) else 0)
def make(p,q,r,bq,br):
    T=list(product((0,1,2),repeat=p))  # child status per column: 0 zero, 1 const, 2 nonconst
    def tw(tau,b):  # weight of tuple for a parent-nonconst column
        if all(x==0 for x in tau): return 0
        c=sum(1 for x in tau if x==1)
        w=(b-1)**c
        if c==p: w-=(b-1)
        return w
    def tables(n,b):  # distribute n labelled N-columns over tuple types: yield (ways*weight, per-child counts (z,c,N))
        types=[(tau,tw(tau,b)) for tau in T if tw(tau,b)]
        out={}
        def go(i,left,ways,cnt):
            if i==len(types):
                if left==0:
                    k=tuple(cnt);out[k]=out.get(k,0)+ways
                return
            tau,w=types[i]
            for j in range(left+1):
                nc=[list(x) for x in cnt]
                for ch in range(p): nc[ch][tau[ch]]+=j
                go(i+1,left-j,ways*comb(left,j)*w**j,tuple(tuple(x) for x in nc))
        go(0,n,1,tuple((0,0,0) for _ in range(p)))
        return out
    tab_cache={}
    def tabs(n,b):
        if (n,b) not in tab_cache: tab_cache[(n,b)]=tables(n,b)
        return tab_cache[(n,b)]
    @lru_cache(None)
    def W(d,rho,sig):  # rho=(n0,nc,nN), sig=(k0,kc,kN); fixed labelled statuses and fixed const values
        if d==0:
            if rho[2] or sig[2]: return 0
            return 1 if rho[1]*sig[1]==0 else 0
        n0,nc,nN=rho;k0,kc,kN=sig
        tot=0
        for tr,wr in tabs(nN,bq).items():
            for ts,ws in tabs(kN,br).items():
                pr=wr*ws
                for ch in range(p):
                    cr=(n0+tr[ch][0],nc+tr[ch][1],tr[ch][2]);cs=(k0+ts[ch][0],kc+ts[ch][1],ts[ch][2])
                    pr*=W(d-1,cr,cs)
                    if not pr:break
                tot+=pr
        return p**kappa(q,r,nc+nN,kc+kN,nN,kN)*tot
    def F(e,l,m):
        res=[0,0,0,0]
        for n0 in range(m+1):
            for nc in range(m-n0+1):
                nN=m-n0-nc;mr=factorial(m)//(factorial(n0)*factorial(nc)*factorial(nN))*(bq-1)**nc
                for k0 in range(l+1):
                    for kc in range(l-k0+1):
                        kN=l-k0-kc;ms=factorial(l)//(factorial(k0)*factorial(kc)*factorial(kN))*(br-1)**kc
                        w=mr*ms*W(e-1,(n0,nc,nN),(k0,kc,kN))
                        res[0]+=w
                        if n0==m: res[1]+=w
                        if k0==l: res[2]+=w
                        if n0==m and k0==l: res[3]+=w
        return res
    return F
def nonlayered(p,e,b1,q,bq,r,br):
    from f0 import surj
    F=make(p,q,r,bq,br);tot=0
    for s1 in range(1,q+1):
        for t1 in range(1,r+1):
            al,noR2,noR3,none=F(e,q-s1,r-t1)
            tot+=comb(q,s1)*comb(r,t1)*surj(b1,s1,t1)*(al**p-noR2**p-noR3**p+none**p)
    return b1*bq*br*tot
if __name__=="__main__":
    a=list(map(int,sys.argv[1:]));print(nonlayered(*a))
