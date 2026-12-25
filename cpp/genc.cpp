// any depth for coords 1,2 ; coord 3 single digit. Check: direct count == sum over pins of product of group counts
#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u64;typedef unsigned __int128 U;
int P[3],E[3],B[3],NV[3],NR;vector<array<int,3>> row;
int pw(int a,int k){int x=1;while(k--)x*=a;return x;}
int dig(int i,int x,int k){return x/pw(P[i],k)%P[i];}
int lcp(int i,int x,int y){int h=0;while(h<E[i]&&dig(i,x,h)==dig(i,y,h))h++;return h;}
map<array<int,5>,int> vid;vector<int> dom;
int var(int i,int j,int pre,int o1,int o2){array<int,5> k={i,j,pre,o1,o2};auto it=vid.find(k);if(it!=vid.end())return it->second;dom.push_back(P[i]);return vid[k]=dom.size()-1;}
int V(int i,int j,const array<int,3>&c){int pre=c[i]%pw(P[i],j-1);return i==0?var(0,j,pre,c[1],c[2]):var(1,j,pre,c[0],c[2]);}
int a1[100000],a2[100000],a3[100000];
typedef vector<pair<int,int>> Alt;typedef vector<Alt> Clause;
// generic counter with fixed values
vector<int> par,fx;int F(int x){return par[x]==x?x:par[x]=F(par[x]);}
bool unite(int a,int b){a=F(a);b=F(b);if(a==b)return true;if(fx[a]>=0&&fx[b]>=0&&fx[a]!=fx[b])return false;if(fx[a]<0)fx[a]=fx[b];par[b]=a;return true;}
vector<char> REL;
U countCSP(vector<Clause> cl,vector<pair<int,int>> pins){int n=dom.size();par.assign(n,0);iota(par.begin(),par.end(),0);fx.assign(n,-1);
 for(auto&pr:pins){int r=F(pr.first);if(fx[r]>=0&&fx[r]!=pr.second)return 0;fx[r]=pr.second;}
 bool ch=true;
 while(ch){ch=false;vector<Clause> nc;
  for(auto&c:cl){Clause c2;bool sat=false;
   for(auto&a:c){Alt b;bool dead=false;for(auto&e:a){int x=F(e.first),y=F(e.second);if(x==y)continue;if(fx[x]>=0&&fx[y]>=0&&fx[x]!=fx[y]){dead=true;break;}b.push_back({x,y});}
    if(dead)continue;if(b.empty()){sat=true;break;}c2.push_back(b);}
   if(sat)continue;if(c2.empty())return 0;
   if(c2.size()==1){for(auto&e:c2[0])if(!unite(e.first,e.second))return 0;ch=true;continue;}
   nc.push_back(c2);}
  cl.swap(nc);}
 // free roots
 vector<int> roots;for(int v=0;v<n;v++)if(F(v)==v)roots.push_back(v);
 vector<int> inC(n,0);for(auto&c:cl)for(auto&a:c)for(auto&e:a){inC[F(e.first)]=1;inC[F(e.second)]=1;}
 U res=1;{vector<char> rr(n,0);for(int v=0;v<n;v++)if(REL.empty()||REL[v])rr[F(v)]=1;for(int r:roots)if(!inC[r]&&fx[r]<0&&rr[r])res*=dom[r];}
 // components among clause vars
 map<int,int> id;vector<int> vs;for(int r:roots)if(inC[r]){id[r]=vs.size();vs.push_back(r);}
 int K=vs.size();vector<int> cp(K);iota(cp.begin(),cp.end(),0);function<int(int)> G=[&](int x){return cp[x]==x?x:cp[x]=G(cp[x]);};
 for(auto&c:cl){int f=-1;for(auto&a:c)for(auto&e:a){int x=id[F(e.first)],y=id[F(e.second)];if(f<0)f=x;cp[G(x)]=G(f);cp[G(y)]=G(f);}}
 map<int,vector<int>> comps;for(int i=0;i<K;i++)comps[G(i)].push_back(i);
 for(auto&kv:comps){auto&cv=kv.second;map<int,int> loc;for(size_t i=0;i<cv.size();i++)loc[vs[cv[i]]]=i;
  vector<vector<vector<pair<int,int>>>> my;vector<int> last;
  for(auto&c:cl){int x=loc.count(F(c[0][0].first))?1:0;if(!x)continue;vector<vector<pair<int,int>>> mc;int mx=0;for(auto&a:c){vector<pair<int,int>> ma;for(auto&e:a){int p=loc[F(e.first)],q=loc[F(e.second)];ma.push_back({p,q});mx=max(mx,max(p,q));}mc.push_back(ma);}my.push_back(mc);last.push_back(mx);}
  int m=cv.size();vector<vector<int>> by(m);for(size_t k=0;k<my.size();k++)by[last[k]].push_back(k);
  vector<int> val(m),dm(m),fv(m);for(int i=0;i<m;i++){dm[i]=dom[vs[cv[i]]];fv[i]=fx[vs[cv[i]]];}
  function<U(int)> rec=[&](int i)->U{if(i==m)return 1;U t=0;for(int x=0;x<dm[i];x++){if(fv[i]>=0&&x!=fv[i])continue;val[i]=x;bool ok=true;for(int k:by[i]){bool s=false;for(auto&a:my[k]){bool all=true;for(auto&e:a)if(val[e.first]!=val[e.second]){all=false;break;}if(all){s=true;break;}}if(!s){ok=false;break;}}if(ok)t+=rec(i+1);}return t;};
  res*=rec(0);if(!res)return 0;}
 return res;}
// pair clause; returns 0 sat,1 clause,2 invalid
int pairClause(int r,int s,Clause&c){auto&x=row[r];auto&y=row[s];int al[3]={a1[r]==a1[s],a2[r]==a2[s],a3[r]==a3[s]};c.clear();
 for(int i=0;i<2;i++){if(!al[i])continue;int h=lcp(i,x[i],y[i]);if(h==E[i])continue;if(h==0)return 0;Alt a;for(int j=2;j<=h+1;j++){int va=V(i,j,x),vb=V(i,j,y);if(va!=vb)a.push_back({va,vb});}if(a.empty())return 0;c.push_back(a);}
 if(x[2]!=y[2]&&al[2])return 0;
 return c.empty()?2:1;}

U charCount(int g,const vector<pair<int,int>>&fixv){
 int g1=g/P[1],g2=g%P[1];int P1=pw(P[0],E[0]-1),Q=P[1],S=NV[2];
 // leaves a: c1 = g1 + P0*a ; c2 = g2 + P1c*k (k<Q)
 auto C1=[&](int a){return g1+P[0]*a;};auto C2=[&](int k){return g2+P[1]*k;};
 auto rid=[&](int a,int k,int w){return (C1(a)*NV[1]+C2(k))*NV[2]+w;};
 map<int,int> fixed;for(auto&f:fixv){if(fixed.count(f.first)&&fixed[f.first]!=f.second)return 0;fixed[f.first]=f.second;}
 vector<int> yv(P1*S);for(int a=0;a<P1;a++)for(int w=0;w<S;w++)yv[a*S+w]=V(1,2,row[rid(a,0,w)]);
 int ny=P1*S;double tot=1;for(int i=0;i<ny;i++)tot*=P[1];
 auto sig=[&](int a,int k){return a3[rid(a,k,0)];};auto al2=[&](int a,int w){return a2[rid(a,0,w)];};auto al1=[&](int k,int w){return a1[rid(0,k,w)];};
 // internal nodes of c1-class tree: depth d (0..E0-2), prefix value over digits 1..d
 vector<pair<int,int>> nodes;for(int d=0;d<=E[0]-2;d++)for(int pre=0;pre<pw(P[0],d);pre++)nodes.push_back({d,pre});
 auto under=[&](int a,int d,int pre){return a%pw(P[0],d)==pre;};
 U res=0;vector<int> Y(ny);
 for(long long z=0;z<(long long)tot;z++){long long t=z;bool ok=true;for(int i=0;i<ny;i++){Y[i]=t%P[1];t/=P[1];auto it=fixed.find(yv[i]);if(it!=fixed.end()&&it->second!=Y[i])ok=false;}
  if(!ok)continue;
  auto phi=[&](int a,int w){return al2(a,w)*16+Y[a*S+w];};
  for(int w=0;w<S&&ok;w++){int in=0,out=0;for(int k=0;k<Q;k++){if(al1(k,w))in++;else out++;}if(in&&out)for(int a=1;a<P1&&ok;a++)ok=phi(a,w)==phi(0,w);}
  for(int a=0;a<P1&&ok;a++){bool nc=false;for(int k=1;k<Q;k++)nc|=sig(a,k)!=sig(a,0);if(nc)for(int w=1;w<S&&ok;w++)ok=phi(a,w)==phi(a,0);}
  if(!ok)continue;
  U prod=1;
  for(auto&nd:nodes){int d=nd.first,pre=nd.second;int n=Q*S;vector<int> pr(n),fv(n,-1);iota(pr.begin(),pr.end(),0);
   function<int(int)> F2=[&](int x){return pr[x]==x?x:pr[x]=F2(pr[x]);};bool bad=false;
   auto un=[&](int x,int y){x=F2(x);y=F2(y);if(x==y)return;if(fv[x]>=0&&fv[y]>=0&&fv[x]!=fv[y])bad=true;if(fv[x]<0)fv[x]=fv[y];pr[y]=x;};
   // X var at this node for cell (k,w): level d+2, prefix = class digits -> c1 prefix length d+1
   for(int k=0;k<Q;k++)for(int w=0;w<S;w++){int a0=-1;for(int a=0;a<P1;a++)if(under(a,d,pre)){a0=a;break;}int vx=V(0,d+2,row[rid(a0,k,w)]);auto it=fixed.find(vx);if(it!=fixed.end()){int c=F2(k*S+w);if(fv[c]>=0&&fv[c]!=it->second)bad=true;fv[c]=it->second;}}
   vector<int> L;for(int a=0;a<P1;a++)if(under(a,d,pre))L.push_back(a);
   for(int w=0;w<S;w++){bool nc=false;for(int a:L)nc|=phi(a,w)!=phi(L[0],w);if(nc)for(int k=1;k<Q;k++)un(k*S+w,0*S+w);}
   for(int k=0;k<Q;k++){bool nc=false;for(int a:L)nc|=sig(a,k)!=sig(L[0],k);if(nc)for(int w=1;w<S;w++)un(k*S+w,k*S);}
   for(int k=0;k<Q;k++)for(int k2=0;k2<Q;k2++)if(k!=k2)for(int w=0;w<S;w++)for(int w2=0;w2<S;w2++)if(w!=w2){bool ex=false;for(int a:L)for(int b:L)if(sig(a,k)!=sig(b,k2)&&phi(a,w)!=phi(b,w2))ex=true;if(ex)un(k*S+w,k2*S+w2);}
   if(bad){prod=0;break;}
   for(int x=0;x<n;x++)if(F2(x)==x&&fv[x]<0)prod*=P[0];}
  res+=prod;}
 return res;}
mt19937 rng(7);
int charbad=0,charcnt=0;
int main(int ac,char**av){for(int i=0;i<3;i++){P[i]=atoi(av[1+3*i]);E[i]=atoi(av[2+3*i]);B[i]=atoi(av[3+3*i]);NV[i]=pw(P[i],E[i]);}int trials=atoi(av[10]);
 NR=NV[0]*NV[1]*NV[2];for(int a=0;a<NV[0];a++)for(int b=0;b<NV[1];b++)for(int c=0;c<NV[2];c++)row.push_back({a,b,c});
 for(int r=0;r<NR;r++)for(int i=0;i<2;i++)for(int j=2;j<=E[i];j++)V(i,j,row[r]);
 int bad=0;
 for(int tr=0;tr<trials;tr++){
  auto dis=[&](int n,u64&A,u64&Bm){do{A=0;Bm=0;for(int i=0;i<n;i++){int r=rng()%3;if(r==1)A|=1ull<<i;if(r==2)Bm|=1ull<<i;}}while(!A||!Bm);};
  u64 X2,X3,Y1,Y3,Z1,Z2;dis(NV[0],X2,X3);dis(NV[1],Y1,Y3);dis(NV[2],Z1,Z2);
  double dens=0.2+0.6*(rng()%100)/100.0;
  auto rel=[&](u64 S1,int n1,u64 S2,int n2,int b){vector<int> g(n1*n2,0);while(true){fill(g.begin(),g.end(),0);for(int i=0;i<n1;i++)if(S1>>i&1)for(int j=0;j<n2;j++)if(S2>>j&1)g[i*n2+j]=((rng()%1000)<dens*1000)?1+rng()%(b-1):0;
    bool ok=true;for(int i=0;i<n1;i++)if(S1>>i&1){bool h=false;for(int j=0;j<n2;j++)h|=g[i*n2+j]>0;ok&=h;}for(int j=0;j<n2;j++)if(S2>>j&1){bool h=false;for(int i=0;i<n1;i++)h|=g[i*n2+j]>0;ok&=h;}if(ok)return g;}};
  auto R1=rel(Y1,NV[1],Z1,NV[2],B[0]),R2=rel(X2,NV[0],Z2,NV[2],B[1]),R3=rel(X3,NV[0],Y3,NV[1],B[2]);
  for(int r=0;r<NR;r++){auto&x=row[r];a1[r]=R1[x[1]*NV[2]+x[2]];a2[r]=R2[x[0]*NV[2]+x[2]];a3[r]=R3[x[0]*NV[1]+x[1]];}
  vector<Clause> all;Clause c;bool inval=false;
  for(int r=0;r<NR;r++)for(int s=r+1;s<NR;s++){int k=pairClause(r,s,c);if(k==2)inval=true;if(k==1)all.push_back(c);}
  if(inval){printf("invalid config?!\n");continue;}
  REL.clear();U direct=countCSP(all,{});
  // pins: y at (node of coord2 tree, w) where R1(w) mixed in subtree; x similarly
  struct Pin{int i,L,node,w;};vector<Pin> pins;
  for(int w=0;w<NV[2];w++){for(int L=1;L<E[1];L++)for(int nd=0;nd<pw(P[1],L);nd++){int in=0,out=0;for(int c2=0;c2<NV[1];c2++)if(c2%pw(P[1],L)==nd){if(R1[c2*NV[2]+w])in++;else out++;}if(in&&out)pins.push_back({1,L,nd,w});}
   for(int L=1;L<E[0];L++)for(int nd=0;nd<pw(P[0],L);nd++){int in=0,out=0;for(int c1=0;c1<NV[0];c1++)if(c1%pw(P[0],L)==nd){if(R2[c1*NV[2]+w])in++;else out++;}if(in&&out)pins.push_back({0,L,nd,w});}}
  double npin=1;for(auto&p:pins)npin*=P[p.i];if(npin>2e5){tr--;continue;}
  // group clause lists
  vector<vector<Clause>> gcl(P[0]*P[1]);vector<vector<int>> grows(P[0]*P[1]);
  for(int r=0;r<NR;r++)grows[(row[r][0]%P[0])*P[1]+row[r][1]%P[1]].push_back(r);
  for(int g=0;g<P[0]*P[1];g++)for(size_t a=0;a<grows[g].size();a++)for(size_t b=a+1;b<grows[g].size();b++){int k=pairClause(grows[g][a],grows[g][b],c);if(k==1)gcl[g].push_back(c);}
  U sum=0;vector<int> pv(pins.size(),0);
  for(long long z=0;z<(long long)npin;z++){long long y=z;for(size_t k=0;k<pins.size();k++){pv[k]=y%P[pins[k].i];y/=P[pins[k].i];}
   U prod=1;
   for(int g=0;g<P[0]*P[1]&&prod;g++){int g1=g/P[1],g2=g%P[1];vector<pair<int,int>> fixv;
    for(size_t k=0;k<pins.size();k++){auto&p=pins[k];int M=pw(P[p.i],p.L);
     for(int r:grows[g]){auto&x=row[r];int own=p.i==1?x[1]:x[0];if(own%M!=p.node)continue;
      if(x[2]==p.w)fixv.push_back({V(p.i,p.L+1,x),pv[k]});      // (II)/(III): whole node at slice w
      if(a3[r])fixv.push_back({V(p.i,p.L+1,x),pv[k]});           // B3 rows under the node: all slices
     }}
    REL.assign(dom.size(),0);for(int r:grows[g])for(int i=0;i<2;i++)for(int j=2;j<=E[i];j++)REL[V(i,j,row[r])]=1;
    U cc=countCSP(gcl[g],fixv);if(E[1]==2&&z<4){charcnt++;if(charCount(g,fixv)!=cc){charbad++;}}
    prod*=cc;}
   sum+=prod;}
  if(sum!=direct){bad++;printf("MISMATCH %d: direct %llu group %llu\n",tr,(u64)direct,(u64)sum);}
 }
 printf("trials %d mismatches %d | characterisation checks %d mismatches %d\n",trials,bad,charcnt,charbad);}
