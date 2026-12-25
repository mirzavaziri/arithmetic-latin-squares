# closed recursion: scalars g_d,h_d and array M_d(s,t); C_d(j,k) = weight with active columns inside (j,k)
from fractions import Fraction as Fr
from math import comb
import sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
def class_tables(p,D,q,r,bq,br):
    lam,mu=Fr(1,p**(q-1)),Fr(1,p**(r-1))
    g,h,I=Fr(bq),Fr(br),0
    M={}                                   # M_0 = 0
    def C(j,k):
        v=Fr(p)**(q*r*I)*(g**j+h**k-1)
        for a in range(1,j+1):
            for b in range(1,k+1): v+=comb(j,a)*comb(k,b)*M.get((a,b),0)
        return v
    for d in range(D):
        Cd={(j,k):C(j,k) for j in range(r) for k in range(q)}
        M={(s,t):Fr(p)**(1+(q-t)*(r-s))*sum((-1)**(s-j+t-k)*comb(s,j)*comb(t,k)*Cd[(j,k)]**p for j in range(s+1) for k in range(t+1))
           for s in range(1,r) for t in range(1,q)}
        g,h,I=bq+lam*(g**p-bq),br+mu*(h**p-br),p*I+1
    return C
def nonlayered(p,e,b1,q,bq,r,br):
    from f0 import surj
    C=class_tables(p,e-1,q,r,bq,br);tot=0
    for s1 in range(1,q+1):
        for t1 in range(1,r+1):
            l,m=q-s1,r-t1
            al,noR2,noR3,none=C(m,l),C(0,l),C(m,0),C(0,0)
            tot+=comb(q,s1)*comb(r,t1)*surj(b1,s1,t1)*(al**p-noR2**p-noR3**p+none**p)
    v=b1*bq*br*tot;assert v.denominator==1;return int(v)
if __name__=="__main__":
    print(nonlayered(*map(int,sys.argv[1:])))
