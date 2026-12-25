import random
from kap import kappa
def formula(rows,cols,A,B,q,r):
    L=len(rows[0])
    nr=[len(set(ro))>1 for ro in rows];nc=[len(set(co))>1 for co in cols]
    a=lambda w,v:any(rows[0][x]!=rows[0][y] and cols[w][x]!=cols[v][y] for x in A for y in A)   # rows agree on A
    b=lambda i,j:any(rows[i][x]!=rows[j][y] and cols[0][x]!=cols[0][y] for x in B for y in B)   # cols agree on B
    c=lambda i,w:any(rows[0][x]!=rows[i][y] and cols[w][x]!=cols[0][y] for x in A for y in B)
    sp=[[c(i,w) for w in range(r)] for i in range(q)]
    fr=[nr[i] or any(b(i,j) for j in range(q) if j!=i) for i in range(q)]
    fc=[nc[w] or any(a(w,v) for v in range(r) if v!=w) for w in range(r)]
    ar=[fr[i] or any(sp[i]) for i in range(q)];ac=[fc[w] or any(sp[i][w] for i in range(q)) for w in range(r)]
    if not any(ar) and not any(ac): return q*r
    if not any(ac):
        # components of b-graph on active rows
        act=[i for i in range(q) if ar[i]];par={i:i for i in act}
        def f(x):
            while par[x]!=x:x=par[x]
            return x
        for i in act:
            for j in act:
                if i<j and b(i,j): par[f(i)]=f(j)
        return len({f(i) for i in act})+(q-len(act))*r
    if not any(ar):
        act=[w for w in range(r) if ac[w]];par={w:w for w in act}
        def f(x):
            while par[x]!=x:x=par[x]
            return x
        for w in act:
            for v in act:
                if w<v and a(w,v): par[f(w)]=f(v)
        return len({f(w) for w in act})+(r-len(act))*q
    free=sum(1 for i in range(q) for w in range(r) if not ar[i] and not ac[w])
    unc=0
    for i in range(q):
        for w in range(r):
            if sp[i][w] and not (fr[i] or fc[w] or sum(sp[i])>=2 or sum(sp[k][w] for k in range(q))>=2): unc+=1
    return 1+free+unc
random.seed(9);bad=0;N=0
for _ in range(30000):
    L=random.choice([1,2,3,4]);q=3;r=random.choice([3,5]);rv=random.choice([2,3,4]);cv=random.choice([2,3,6])
    rows=[[0]*L for _ in range(q)];cols=[[0]*L for _ in range(r)];A=[];B=[]
    for x in range(L):
        if random.random()<0.5:
            A.append(x);s=random.randrange(rv)
            for i in range(q): rows[i][x]=s
            for w in range(r): cols[w][x]=random.randrange(cv) if random.random()<0.6 else 0
        else:
            B.append(x);f=random.randrange(cv)
            for w in range(r): cols[w][x]=f
            for i in range(q): rows[i][x]=random.randrange(rv) if random.random()<0.6 else 0
    k=kappa([tuple(x) for x in rows],[tuple(x) for x in cols],L)[0];N+=1
    if formula(rows,cols,A,B,q,r)!=k:
        bad+=1
        if bad<3: print('mismatch',rows,cols,A,B,k,formula(rows,cols,A,B,q,r))
print('tested',N,'mismatches',bad)
