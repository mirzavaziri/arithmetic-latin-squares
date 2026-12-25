# step 1: node weight with pins.  formula labels (line-based) + pins  vs  union-find + pins
import random
def uf_weight(rows,cols,pr,pc,p):
    q,r,L=len(rows),len(cols),len(rows[0]);par=list(range(q*r))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]];x=par[x]
        return x
    def u(a,b): par[f(a)]=f(b)
    for i in range(q):
        if len(set(rows[i]))>1:
            for w in range(r): u(i*r+w,i*r)
    for w in range(r):
        if len(set(cols[w]))>1:
            for i in range(q): u(i*r+w,w)
    for i in range(q):
        for j in range(q):
            if i==j: continue
            for w in range(r):
                for v in range(r):
                    if w!=v and any(rows[i][a]!=rows[j][b] and cols[w][a]!=cols[v][b] for a in range(L) for b in range(L)): u(i*r+w,j*r+v)
    return weight_from_labels([f(x) for x in range(q*r)],q,r,pr,pc,p)
def weight_from_labels(lab,q,r,pr,pc,p):
    val={}
    for i in range(q):
        for w in range(r):
            for pv in (pr[i],pc[w]):
                if pv is None: continue
                c=lab[i*r+w]
                if c in val and val[c]!=pv: return 0
                val[c]=pv
    return p**(len(set(lab))-len(val))
def formula_labels(rows,cols,A,B):
    q,r=len(rows),len(cols)
    nr=[len(set(ro))>1 for ro in rows];nc=[len(set(co))>1 for co in cols]
    a=lambda w,v:any(rows[0][x]!=rows[0][y] and cols[w][x]!=cols[v][y] for x in A for y in A)
    b=lambda i,j:any(rows[i][x]!=rows[j][y] and cols[0][x]!=cols[0][y] for x in B for y in B)
    c=lambda i,w:any(rows[0][x]!=rows[i][y] and cols[w][x]!=cols[0][y] for x in A for y in B)
    sp=[[c(i,w) for w in range(r)] for i in range(q)]
    fr=[nr[i] or any(b(i,j) for j in range(q) if j!=i) for i in range(q)]
    fc=[nc[w] or any(a(w,v) for v in range(r) if v!=w) for w in range(r)]
    ar=[fr[i] or any(sp[i]) for i in range(q)];ac=[fc[w] or any(sp[i][w] for i in range(q)) for w in range(r)]
    lab=[('s',x) for x in range(q*r)]
    if any(ar) and any(ac):
        for i in range(q):
            for w in range(r):
                if ar[i] or ac[w]:
                    unc=sp[i][w] and not (fr[i] or fc[w] or sum(sp[i])>=2 or sum(sp[k][w] for k in range(q))>=2)
                    if not unc: lab[i*r+w]='BIG'
                    # a corner that is special but whose row/col is active only through itself stays single
                    if not unc and not (ar[i] and (fr[i] or sum(sp[i])>=1)) and not (ac[w] and (fc[w] or sum(sp[k][w] for k in range(q))>=1)): pass
    elif any(ar):
        act=[i for i in range(q) if ar[i]];par={i:i for i in act}
        def f(x):
            while par[x]!=x:x=par[x]
            return x
        for i in act:
            for j in act:
                if i<j and b(i,j): par[f(i)]=f(j)
        for i in act:
            for w in range(r): lab[i*r+w]=('row',f(i))
    elif any(ac):
        act=[w for w in range(r) if ac[w]];par={w:w for w in act}
        def f(x):
            while par[x]!=x:x=par[x]
            return x
        for w in act:
            for v in act:
                if w<v and a(w,v): par[f(w)]=f(v)
        for w in act:
            for i in range(q): lab[i*r+w]=('col',f(w))
    return lab
def rand_case(L,q,r,rv,cv):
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
    return rows,cols,A,B
if __name__=="__main__":
    random.seed(11);bad=0;N=0;p=2
    for _ in range(30000):
        L=random.choice([1,2,3,4]);q=3;r=random.choice([3,5])
        rows,cols,A,B=rand_case(L,q,r,random.choice([2,3,4]),random.choice([2,3,6]))
        pr=[random.randrange(2) if random.random()<0.25 else None for _ in range(q)]
        pc=[random.randrange(2) if random.random()<0.25 else None for _ in range(r)]
        t=[tuple(x) for x in rows];c=[tuple(x) for x in cols]
        w1=uf_weight(t,c,pr,pc,p);w2=weight_from_labels(formula_labels(t,c,A,B),q,r,pr,pc,p);N+=1
        if w1!=w2: bad+=1
    print('weight with pins: tested',N,'mismatches',bad)
