// non-layered count = sum over rod configs of #(second digits), second digit of coord i depends on (u_i, other coords)
#include <bits/stdc++.h>
using namespace std;typedef long long ll;typedef unsigned __int128 U;
int P[3],E[3],B[3],NV[3];int NR;vector<array<int,3>>row;
struct Cl{int a,b,c,d;}; // (a==b) or (c==d); c<0 => unit
vector<int> dom; int NVAR; int bvar[3][4096];
U total=0; long long ncfg=0;
int fd(int i,int x){return x%P[i];}
int lca(int i,int x,int y){if(x==y)return E[i];return fd(i,x)==fd(i,y)?1:0;}
// union find
vector<int> par;int F(int x){return par[x]==x?x:par[x]=F(par[x]);}
U countCSP(vector<Cl>&cl){
 par.resize(NVAR);iota(par.begin(),par.end(),0);
 for(auto&c:cl)if(c.c<0)par[F(c.a)]=F(c.b);
 vector<pair<int,int>> lits;vector<array<int,4>> dis;
 for(auto&c:cl)if(c.c>=0){int a=F(c.a),b=F(c.b),x=F(c.c),y=F(c.d);if(a==b||x==y)continue;dis.push_back({a,b,x,y});}
 // components
 vector<int> roots;for(int v=0;v<NVAR;v++)if(F(v)==v)roots.push_back(v);
 map<int,int> id;for(int r:roots)id[r]=id.size();int K=roots.size();
 vector<vector<int>> adj(K);for(auto&d:dis){int s[4]={id[d[0]],id[d[1]],id[d[2]],id[d[3]]};for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j)adj[s[i]].push_back(s[j]);}
 vector<int> comp(K,-1);U res=1;
 for(int s=0;s<K;s++)if(comp[s]<0){vector<int> q{s};comp[s]=s;for(size_t h=0;h<q.size();h++)for(int t:adj[q[h]])if(comp[t]<0){comp[t]=s;q.push_back(t);}
  if(q.size()==1){res*=dom[roots[s]];continue;}
  vector<array<int,4>> my;map<int,int> loc;for(size_t i=0;i<q.size();i++)loc[q[i]]=i;
  for(auto&d:dis)if(comp[id[d[0]]]==s)my.push_back({loc[id[d[0]]],loc[id[d[1]]],loc[id[d[2]]],loc[id[d[3]]]});
  int n=q.size();vector<int> dm(n),val(n,0);for(int i=0;i<n;i++)dm[i]=dom[roots[q[i]]];
  // backtracking count
  vector<vector<int>> byv(n);for(size_t k=0;k<my.size();k++){int mx=*max_element(my[k].begin(),my[k].end());byv[mx].push_back(k);}
  function<U(int)> rec=[&](int i)->U{if(i==n)return 1;U t=0;for(int x=0;x<dm[i];x++){val[i]=x;bool ok=true;for(int k:byv[i]){auto&m=my[k];if(!(val[m[0]]==val[m[1]]||val[m[2]]==val[m[3]])){ok=false;break;}}if(ok)t+=rec(i+1);}return t;};
  U c=rec(0);res*=c;if(!res)return 0;}
 return res;}
int a1[4096],a2[4096],a3[4096];
void evalcfg(){ncfg++;
 vector<Cl> cl;
 for(int r=0;r<NR;r++)for(int s=r+1;s<NR;s++){auto&x=row[r];auto&y=row[s];int al[3]={a1[r]==a1[s],a2[r]==a2[s],a3[r]==a3[s]};
  vector<pair<int,int>> op;bool sat=false;
  for(int i=0;i<3&&!sat;i++){int l=lca(i,x[i],y[i]);if(!al[i]||l==E[i])continue;if(l==0)sat=true;else{int va=bvar[i][r],vb=bvar[i][s];if(va==vb)sat=true;else op.push_back({va,vb});}}
  if(sat)continue;if(op.empty()){fprintf(stderr,"invalid cfg\n");exit(1);}
  if(op.size()==1)cl.push_back({op[0].first,op[0].second,-1,-1});else cl.push_back({op[0].first,op[0].second,op[1].first,op[1].second});}
 total+=countCSP(cl);}
int rod_main(int ac,char**av){for(int i=0;i<3;i++){P[i]=atoi(av[1+3*i]);E[i]=atoi(av[2+3*i]);B[i]=atoi(av[3+3*i]);NV[i]=E[i]==2?P[i]*P[i]:P[i];}
 NR=NV[0]*NV[1]*NV[2];for(int a=0;a<NV[0];a++)for(int b=0;b<NV[1];b++)for(int c=0;c<NV[2];c++)row.push_back({a,b,c});
 // second digit variables: row with v_i zeroed
 NVAR=0;map<array<int,4>,int> vid;for(int r=0;r<NR;r++)for(int i=0;i<3;i++){if(E[i]<2){bvar[i][r]=-1;continue;}array<int,4> k={i,row[r][0],row[r][1],row[r][2]};k[1+i]=fd(i,row[r][i]);auto it=vid.find(k);if(it==vid.end()){vid[k]=NVAR;dom.push_back(P[i]);bvar[i][r]=NVAR++;}else bvar[i][r]=it->second;}
 auto pairs=[&](int n){vector<pair<int,int>> v;for(int x=1;x<(1<<n);x++)for(int y=1;y<(1<<n);y++)if(!(x&y))v.push_back({x,y});return v;};
 // relation enumeration: function from S1 x S2 -> {0..b-1} with full projections
 auto rels=[&](int s1,int s2,int n2,int b){vector<vector<int>> out;vector<int> A,Bv;for(int i=0;i<30;i++){if(s1>>i&1)A.push_back(i);}for(int i=0;i<30;i++)if(s2>>i&1)Bv.push_back(i);
  int m=A.size()*Bv.size();vector<int> f(m,0);
  function<void(int)> go=[&](int k){if(k==m){for(size_t i=0;i<A.size();i++){bool h=false;for(size_t j=0;j<Bv.size();j++)h|=f[i*Bv.size()+j]>0;if(!h)return;}for(size_t j=0;j<Bv.size();j++){bool h=false;for(size_t i=0;i<A.size();i++)h|=f[i*Bv.size()+j]>0;if(!h)return;}
   vector<int> g(1024,0);for(size_t i=0;i<A.size();i++)for(size_t j=0;j<Bv.size();j++)g[A[i]*n2+Bv[j]]=f[i*Bv.size()+j];out.push_back(g);return;}
   for(int x=0;x<b;x++){f[k]=x;go(k+1);}};go(0);return out;};
 for(auto [X2,X3]:pairs(NV[0]))for(auto [Y1,Y3]:pairs(NV[1]))for(auto [Z1,Z2]:pairs(NV[2])){
  auto R1s=rels(Y1,Z1,NV[2],B[0]);auto R2s=rels(X2,Z2,NV[2],B[1]);auto R3s=rels(X3,Y3,NV[1],B[2]);
  for(auto&R1:R1s)for(auto&R2:R2s)for(auto&R3:R3s){for(int r=0;r<NR;r++){auto&x=row[r];a1[r]=R1[x[1]*NV[2]+x[2]];a2[r]=R2[x[0]*NV[2]+x[2]];a3[r]=R3[x[0]*NV[1]+x[1]];}evalcfg();}}
 U t=total*B[0]*B[1]*B[2];string s;do{s+=char('0'+(int)(t%10));t/=10;}while(t);reverse(s.begin(),s.end());printf("configs %lld nonlayered %s\n",ncfg,s.c_str());}
