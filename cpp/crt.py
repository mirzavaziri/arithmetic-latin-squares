import sys
M=[2305843009213693951,2305843009213693921,2305843009213693907,2305843009213693669]
r=list(map(int,sys.stdin.readline().split()))
x,m=0,1
for ri,mi in zip(r,M):
    t=((ri-x)*pow(m,-1,mi))%mi;x+=m*t;m*=mi
if x>m//2:x-=m
print(x)
