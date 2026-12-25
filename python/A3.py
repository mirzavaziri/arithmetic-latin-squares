import sys;sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from math import prod
from functools import lru_cache
from f0 import rods,fac
from gf import nonlayered
@lru_cache(None)
def A(st):
    st=tuple(x for x in st if x[1]>0)
    if not st:return 1
    k=len(st);tot=0
    for mm in range(1,1<<k):
        S=[i for i in range(k) if mm>>i&1]
        nx=tuple((p,e-1,p) if i in S else (p,e,b) for i,(p,e,b) in enumerate(st))
        tot+=(-1)**(len(S)+1)*prod(st[i][2] for i in S)*A(nx)**prod(st[i][0] for i in S)
    if k==3 and all(x[2]>1 for x in st):
        deep=[x for x in st if x[1]>1]
        if not deep: tot+=rods([x[0] for x in st],[x[2] for x in st])
        elif len(deep)==1:
            d=deep[0];o=[x for x in st if x[1]==1]
            tot+=nonlayered(d[0],d[1],d[2],o[0][0],o[0][2],o[1][0],o[1][2])
        else: raise NotImplementedError
    elif k>3 and all(x[2]>1 for x in st): raise NotImplementedError
    return tot
def R(n):
    f=fac(n);phi=prod((p-1)*p**(e-1) for p,e,_ in f);a=A(f);assert a%phi==0;return a//phi
if __name__=="__main__":
    for t in sys.argv[1:]:
        st=tuple(tuple(map(int,x.split(','))) for x in t.split('/'))
        print(st,A(st))
