from math import comb,prod,gcd
from itertools import product
from functools import lru_cache
def surj(b,s,t): # weighted (b-1)^|R| relations in s x t with full projections
    return sum((-1)**(s-j+t-k)*comb(s,j)*comb(t,k)*b**(j*k) for j in range(s+1) for k in range(t+1))
def rods(p,b):
    # R1 in Z2xZ3, R2 in Z1xZ3, R3 in Z1xZ2 ; nonempty; disjoint projections on each axis
    (p1,p2,p3)=p;t=0
    M=lambda n,x,y:comb(n,x)*comb(n-x,y)
    g=[{(s,u):surj(b[i],s,u) for s in range(1,q+1) for u in range(1,r+1)} for i,(q,r) in enumerate(((p2,p3),(p1,p3),(p1,p2)))]
    for (y1,z1),w1 in g[0].items():
        for (x2,z2),w2 in g[1].items():
            if z1+z2>p3 or not w1*w2:continue
            for (x3,y3),w3 in g[2].items():
                if x2+x3>p1 or y1+y3>p2:continue
                t+=w1*w2*w3*M(p1,x2,x3)*M(p2,y1,y3)*M(p3,z1,z2)
    return prod(b)*t
@lru_cache(None)
def A(st,extra=True): # st: tuple of (p,e,b)
    st=tuple(x for x in st if x[1]>0)
    if not st:return 1
    k=len(st);tot=0
    for m in range(1,1<<k):
        S=[i for i in range(k) if m>>i&1]
        nx=tuple((p,e-1,p) if i in S else (p,e,b) for i,(p,e,b) in enumerate(st))
        tot+=(-1)**(len(S)+1)*prod(st[i][2] for i in S)*A(nx,extra)**prod(st[i][0] for i in S)
    act=[x for x in st if x[2]>1]
    if extra and len(act)==k==3:
        if any(x[1]>1 for x in st):raise NotImplementedError
        tot+=rods([x[0] for x in st],[x[2] for x in st])
    if len(act)==k and k>3:raise NotImplementedError
    return tot
def fac(n):
    r=[];p=2
    while n>1:
        e=0
        while n%p==0:n//=p;e+=1
        if e:r.append((p,e,p-1))
        p+=1
    return tuple(r)
def R(n):
    f=fac(n);phi=prod((p-1)*p**(e-1) for p,e,_ in f);a=A(f);assert a%phi==0;return a//phi
if __name__=="__main__":
    print("R:",[(n,R(n)) for n in range(2,31)])
    bad=[]
    for n in range(2,400):
        try:R(n)
        except NotImplementedError:bad.append(n)
    print("not covered:",bad[:15])
    print("R36",R(36),"R45 digits",len(str(R(45))),"R60 digits",len(str(R(60))),"R105 digits",len(str(R(105))))
    for p,b in (((2,2,2),(2,2,2)),((2,2,2),(3,2,2)),((2,2,2),(3,3,3)),((3,2,2),(2,2,2)),((3,2,2),(2,3,2)),((3,3,2),(2,2,2)),((2,2,4),(2,2,2)),((3,3,3),(2,2,2)),((2,3,5),(2,2,4)),((3,5,7),(2,4,6))):
        s=tuple((x,1,y) for x,y in zip(p,b));print("3D",*p,*b,"layered-only",A(s,False),"full",A(s,True))
