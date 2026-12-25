// non-layered count via group factorisation: groups (u1,u2) independent given slice data + pins; slices coupled only through B3 variables
#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u64;typedef unsigned __int128 u128;
int p1,p2,p3,b3,NS,P1P2;
struct SD{int t1,yp,t2,xp;};
static inline int bit(int m,int i){return m>>i&1;}
// ---------- group count G(pattern, slice data) ----------
u64 G(const vector<int>&R,const vector<SD>&d){
 vector<array<int,3>> pos;for(int a=0;a<p1;a++)for(int b=0;b<p2;b++)if(R[a*p2+b])pos.push_back({a,b,R[a*p2+b]});
 vector<int> cols,rows;for(auto&q:pos){if(find(cols.begin(),cols.end(),q[1])==cols.end())cols.push_back(q[1]);if(find(rows.begin(),rows.end(),q[0])==rows.end())rows.push_back(q[0]);}
 int D=1;vector<int> cm(p2,-1),rm(p1,-1);for(int b:cols){cm[b]=D;D*=p1;}for(int a:rows){rm[a]=D;D*=p2;}
 int ypB=-1,xpB=-1;int fullT1=(1<<p2)-1,fullT2=(1<<p1)-1;
 if(!rows.empty())for(auto&s:d)if(s.t1){if(s.yp<0)return 0;if(ypB>=0&&ypB!=s.yp)return 0;ypB=s.yp;}
 if(!cols.empty())for(auto&s:d)if(s.t2){if(s.xp<0)return 0;if(xpB>=0&&xpB!=s.xp)return 0;xpB=s.xp;}
 u128 ALL=D==128?~(u128)0:(((u128)1<<D)-1);
 // masks[k][x][y]
 vector<vector<vector<u128>>> mk(pos.size(),vector<vector<u128>>(p1,vector<u128>(p2,0)));
 for(int j=0;j<D;j++)for(size_t k=0;k<pos.size();k++){int a=pos[k][0],b=pos[k][1];int x=j/cm[b]%p1,y=j/rm[a]%p2;mk[k][x][y]|=(u128)1<<j;}
 map<pair<u128,u128>,u64> cur;cur[{0,ALL}]=1;
 int X[8],Y[8];
 for(int w=0;w<p3;w++){const SD&s=d[w];bool m1=s.t1&&s.t1!=fullT1,m2=s.t2&&s.t2!=fullT2;
  vector<int> Js;vector<u128> Cs;
  for(int st=0;st<NS;st++){int z=st;for(int v=0;v<p2;v++){X[v]=z%p1;z/=p1;}for(int v=0;v<p1;v++){Y[v]=z%p2;z/=p2;}
   bool ok=true;
   if(m1)for(int v=0;v<p1&&ok;v++)ok=Y[v]==s.yp;
   if(m2)for(int v=0;v<p2&&ok;v++)ok=X[v]==s.xp;
   if(ypB>=0)for(int a:rows)ok=ok&&Y[a]==ypB;
   if(xpB>=0)for(int b:cols)ok=ok&&X[b]==xpB;
   for(int a=0;a<p1&&ok;a++)for(int a2=a+1;a2<p1&&ok;a2++)for(int b=0;b<p2&&ok;b++)for(int b2=0;b2<p2&&ok;b2++){if(b==b2)continue;
     bool W1=bit(s.t1,b)==bit(s.t1,b2)&&X[b]==X[b2];bool W2=bit(s.t2,a)==bit(s.t2,a2)&&Y[a]==Y[a2];ok=W1||W2;}
   if(!ok)continue;
   int J=0;for(int b:cols)J+=X[b]*cm[b];for(int a:rows)J+=Y[a]*rm[a];
   u128 C=ALL;
   for(size_t k=0;k<pos.size();k++){int a=pos[k][0],b=pos[k][1],g=pos[k][2];
    for(int v1=0;v1<p1;v1++)for(int v2=0;v2<p2;v2++){if(R[v1*p2+v2]==g)continue;u128 al=0;
     for(int x=0;x<p1;x++)for(int y=0;y<p2;y++){bool W1=!bit(s.t1,v2)&&v1!=a&&X[v2]==x;bool W2=!bit(s.t2,v1)&&v2!=b&&Y[v1]==y;if(W1||W2)al|=mk[k][x][y];}
     C&=al;}}
   Js.push_back(J);Cs.push_back(C);}
  map<pair<u128,u128>,u64> nx;
  for(auto&kv:cur){u128 U=kv.first.first,M=kv.first.second;for(size_t i=0;i<Js.size();i++){if(!((M>>Js[i])&1))continue;if(U&~Cs[i])continue;nx[{U|((u128)1<<Js[i]),M&Cs[i]}]+=kv.second;}}
  cur.swap(nx);if(cur.empty())return 0;}
 u64 t=0;for(auto&kv:cur)t+=kv.second;return t;}
// ---------- H = sum over allowed patterns ----------
int enc(const SD&s){return ((s.t1*(p2+1)+(s.yp+1))*(1<<p1)+s.t2)*(p1+1)+(s.xp+1);}
vector<vector<int>> perms(int n){vector<int> v(n);iota(v.begin(),v.end(),0);vector<vector<int>> r;do r.push_back(v);while(next_permutation(v.begin(),v.end()));return r;}
vector<vector<int>> P1s,P2s;map<vector<int>,u64> memo;long long nG=0;
int pm(int m,const vector<int>&p){int r=0;for(size_t i=0;i<p.size();i++)if(m>>i&1)r|=1<<p[i];return r;}
u64 H(const vector<SD>&d,int e3){
 vector<int> best;
 for(auto&a:P1s)for(auto&b:P2s)for(auto&x:P1s)for(auto&y:P2s){vector<int> k;for(auto&s:d){SD t{pm(s.t1,b),s.yp<0?-1:y[s.yp],pm(s.t2,a),s.xp<0?-1:x[s.xp]};k.push_back(enc(t));}sort(k.begin(),k.end());if(best.empty()||k<best)best=k;}
 best.push_back(e3);auto it=memo.find(best);if(it!=memo.end())return it->second;
 int X2=0,Y1=0;for(auto&s:d){X2|=s.t2;Y1|=s.t1;}
 vector<int> al;for(int a=0;a<p1;a++)for(int b=0;b<p2;b++)if(!bit(X2,a)&&!bit(Y1,b))al.push_back(a*p2+b);
 vector<int> R(P1P2,0);u64 t=0;
 if(e3){t=G(R,d);nG++;}
 else{long long tot=1;for(size_t i=0;i<al.size();i++)tot*=b3;for(long long c=0;c<tot;c++){long long z=c;for(int q:al){R[q]=z%b3;z/=b3;}t+=G(R,d);nG++;}}
 memo[best]=t;return t;}
// ---------- outer ----------
const u64 MODS[4]={2305843009213693951ULL,2305843009213693921ULL,2305843009213693907ULL,2305843009213693669ULL};
u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
int eng_main(int ac,char**av){p1=atoi(av[1]);p2=atoi(av[2]);p3=atoi(av[3]);b3=atoi(av[4]);if(p1!=2){puts("p1 must be 2");return 1;}
 NS=1;for(int i=0;i<p2;i++)NS*=p1;for(int i=0;i<p1;i++)NS*=p2;P1P2=p1*p2;P1s=perms(p1);P2s=perms(p2);
 vector<SD> Aall,Ball;int f1=(1<<p2)-1,f2=(1<<p1)-1;
 for(int t=0;t<=f2;t++){if(t&&t!=f2)for(int x=0;x<p1;x++)Aall.push_back({0,-1,t,x});else Aall.push_back({0,-1,t,-1});}
 for(int t=0;t<=f1;t++){if(t&&t!=f1)for(int y=0;y<p2;y++)Ball.push_back({t,y,0,-1});else Ball.push_back({t,-1,0,-1});}
 long long fact[8]={1,1,2,6,24,120,720,5040};
 u64 res[4]={0,0,0,0};
 for(int e1=0;e1<2;e1++)for(int e2=0;e2<2;e2++)for(int e3=0;e3<2;e3++)
 for(int k1=0;k1<=p3;k1++)for(int k2=0;k1+k2<=p3;k2++){int k0=p3-k1-k2;
  long long mult=fact[p3]/(fact[k1]*fact[k2]*fact[k0]);int sg=((e1+e2+e3+k0)&1)?-1:1;
  vector<SD> As=e2?vector<SD>{Aall[0]}:Aall,Bs=e1?vector<SD>{Ball[0]}:Ball;
  long long nA=1,nB=1;for(int i=0;i<k2;i++)nA*=As.size();for(int i=0;i<k1;i++)nB*=Bs.size();
  vector<vector<u64>> T(nA,vector<u64>(nB));
  for(long long ia=0;ia<nA;ia++)for(long long ib=0;ib<nB;ib++){vector<SD> d(p3,SD{0,-1,0,-1});long long z=ib;for(int w=0;w<k1;w++){d[w]=Bs[z%Bs.size()];z/=Bs.size();}z=ia;for(int w=k1;w<k1+k2;w++){d[w]=As[z%As.size()];z/=As.size();}T[ia][ib]=H(d,e3);}
  for(int m=0;m<4;m++){u64 M=MODS[m];u64 acc=0;
   for(long long a0=0;a0<nA;a0++)for(long long a1=0;a1<nA;a1++){u64 S=0;for(long long ib=0;ib<nB;ib++)S=(S+mulm(T[a0][ib]%M,T[a1][ib]%M,M))%M;u64 Pw=1;for(int i=0;i<p2;i++)Pw=mulm(Pw,S,M);acc=(acc+Pw)%M;}
   acc=mulm(acc,mult%M,M);if(sg<0)acc=(M-acc)%M;res[m]=(res[m]+acc)%M;}}
 for(int m=0;m<4;m++){u64 M=MODS[m];res[m]=mulm(res[m],(u64)(4*b3),M);printf("%llu ",res[m]);}printf("\nG calls %lld memo %zu\n",nG,memo.size());}
