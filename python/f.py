from math import comb,prod
import f0
from f0 import fac,rods,surj
from functools import lru_cache
def rods2(p,b1,q,bq,r,br):
    """non-layered count: first prime has two digits (p,b1 then p); q,r one digit"""
    none=p**(q*r)
    def T2(m):return (p**q)**(r-m)*(bq*p**q+(bq**p-bq)*p)**m
    def T3(l):return (p**r)**(q-l)*(br*p**r+(br**p-br)*p)**l
    def W(s,t):
        return sum((-1)**(s-j+t-k)*comb(s,j)*comb(t,k)*((bq**j+br**k-1)**p-bq**(j*p)-br**(k*p)+1) for j in range(s+1) for k in range(t+1))
    tot=0
    for s1 in range(1,q):
        for t1 in range(1,r):
            l,m=q-s1,r-t1
            both=sum(comb(m,s)*comb(l,t)*W(s,t)*p**(1+(q-t)*(r-s)) for s in range(1,m+1) for t in range(1,l+1))
            a,c=T2(m),T3(l);al=a+c-none+both
            tot+=comb(q,s1)*comb(r,t1)*surj(b1,s1,t1)*(al**p-a**p-c**p+none**p)
    return b1*bq*br*tot
@lru_cache(None)
def A(st):
    st=tuple(x for x in st if x[1]>0)
    if not st:return 1
    k=len(st);tot=0
    for mm in range(1,1<<k):
        S=[i for i in range(k) if mm>>i&1]
        nx=tuple((p,e-1,p) if i in S else (p,e,b) for i,(p,e,b) in enumerate(st))
        tot+=(-1)**(len(S)+1)*prod(st[i][2] for i in S)*A(nx)**prod(st[i][0] for i in S)
    if all(x[2]>1 for x in st) and k>=3:
        es=sorted(x[1] for x in st)
        if es==[1,1,1]:tot+=rods([x[0] for x in st],[x[2] for x in st])
        elif es==[1,1,2]:
            y=sorted(st,key=lambda x:-x[1]);tot+=rods2(y[0][0],y[0][2],y[1][0],y[1][2],y[2][0],y[2][2])
        else:raise NotImplementedError
    return tot
def R(n):
    f=fac(n);phi=prod((p-1)*p**(e-1) for p,e,_ in f);a=A(f);assert a%phi==0;return a//phi
if __name__=="__main__":
    for t in (((2,2,2),(2,1,2),(2,1,2)),((2,2,3),(2,1,2),(2,1,2)),((2,2,2),(2,1,3),(2,1,2)),((2,2,2),(3,1,2),(2,1,2)),((2,2,2),(3,1,2),(3,1,2))):
        y=t;print(t,"formula",A(t),"nonlayered",rods2(y[0][0],y[0][2],y[1][0],y[1][2],y[2][0],y[2][2]))
    for n in(120,168,180):print(n,R(n))
    bad=[]
    for n in range(2,700):
        try:R(n)
        except NotImplementedError:bad.append(n)
    print("open:",bad)
