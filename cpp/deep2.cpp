// one multi-digit coordinate (prime p, e digits, b1) + two single-digit coords (q,bq),(r,br).
// per first-digit class of coord 1: all forced constraints are equalities -> count = p^(#classes)
#include <bits/stdc++.h>
using namespace std;typedef long long ll;typedef unsigned long long u64;
int p,e,q,r,bq,br,P; // P = p^(e-1) class size
vector<vector<int>> digs; // digits 2..e of class element
int lcp(int a,int b){int h=0;while(h<e-1&&digs[a][h]==digs[b][h])h++;return h;} // h in 0..e-2 common digits after first
// variable id for level j (j=1..e-1: value digit j+1) depends on first j-1 class digits prefix, c2,c3
int nvar;map<tuple<int,int,int,int>,int> vid;
int V(int j,int c1,int c2,int c3){int pre=0;for(int t=0;t<j-1;t++)pre=pre*p+digs[c1][t];auto k=make_tuple(j,pre,c2,c3);auto it=vid.find(k);if(it!=vid.end())return it->second;return vid[k]=nvar++;}
string S(unsigned __int128 x){string s;do{s+=char(48+(int)(x%10));x/=10;}while(x);reverse(s.begin(),s.end());return s;}
vector<int> par;int F(int x){return par[x]==x?x:par[x]=F(par[x]);}
void un(int a,int b){par[F(a)]=F(b);}
// force: pair (c1,c2,c3),(c1',c2',c3') needs W1 => levels 1..h+1 equal, h=lcp
void force(int c1,int c2,int c3,int d1,int d2,int d3){int h=lcp(c1,d1);for(int j=1;j<=h+1;j++)un(V(j,c1,c2,c3),V(j,d1,d2,d3));}
typedef unsigned __int128 U;U powp(int k){U x=1;while(k--)x*=p;return x;}
int main(int ac,char**av){p=atoi(av[1]);e=atoi(av[2]);q=atoi(av[3]);bq=atoi(av[4]);r=atoi(av[5]);br=atoi(av[6]);
 P=1;for(int i=0;i<e-1;i++)P*=p;digs.resize(P);for(int x=0;x<P;x++){int z=x;digs[x].resize(e-1);for(int t=e-2;t>=0;t--){digs[x][t]=z%p;z/=p;}}
 nvar=0;for(int j=1;j<e;j++)for(int c1=0;c1<P;c1++)for(int c2=0;c2<q;c2++)for(int c3=0;c3<r;c3++)V(j,c1,c2,c3);
 // F(l,m,variant): variant bit0 => R2 allowed, bit1 => R3 allowed
 for(int l=0;l<q;l++)for(int m=0;m<r;m++){
  // L = c2 in [q-l,q), M = c3 in [r-m,r)
  int nrho=1;for(int i=0;i<P;i++)nrho*=bq;int nsig=1;for(int i=0;i<P;i++)nsig*=br;
  // multisets of column functions
  auto msets=[&](int nf,int k){vector<vector<int>> out;vector<int> cur;function<void(int)> go=[&](int s){if((int)cur.size()==k){out.push_back(cur);return;}for(int f=s;f<nf;f++){cur.push_back(f);go(f);cur.pop_back();}};go(0);return out;};
  auto mult=[&](const vector<int>&v){ll x=1;for(size_t i=1;i<=v.size();i++)x*=i;map<int,int> c;for(int a:v)c[a]++;for(auto&kv:c)for(int i=1;i<=kv.second;i++)x/=i;return x;};
  auto RS=msets(nrho,m),SS=msets(nsig,l);
  U res[4]={0,0,0,0};
  vector<int> rho(P),sig(P);
  for(auto&rs:RS)for(auto&ss:SS){
   int used2=0,used3=0;bool any2=false,any3=false;
   for(int f:rs){int z=f;for(int c=0;c<P;c++){if(z%bq){used2|=1<<c;any2=true;}z/=bq;}}
   for(int f:ss){int z=f;for(int c=0;c<P;c++){if(z%br){used3|=1<<c;any3=true;}z/=br;}}
   if(used2&used3)continue;
   par.resize(nvar);iota(par.begin(),par.end(),0);
   vector<vector<int>> RH,SG;
   for(size_t k=0;k<rs.size();k++){int c3=r-m+k;int z=rs[k];for(int c=0;c<P;c++){rho[c]=z%bq;z/=bq;}RH.push_back(rho);
    for(int a=0;a<P;a++)for(int b=a+1;b<P;b++)if(rho[a]!=rho[b])for(int x=0;x<q;x++)for(int y=0;y<q;y++)if(x!=y)force(a,x,c3,b,y,c3);}
   for(size_t k=0;k<ss.size();k++){int c2=q-l+k;int z=ss[k];for(int c=0;c<P;c++){sig[c]=z%br;z/=br;}SG.push_back(sig);
    for(int a=0;a<P;a++)for(int b=a+1;b<P;b++)if(sig[a]!=sig[b])for(int x=0;x<r;x++)for(int y=0;y<r;y++)if(x!=y)force(a,c2,x,b,c2,y);}
   for(size_t k=0;k<rs.size();k++)for(int a=0;a<P;a++)if(RH[k][a]){int c3=r-m+k;
    for(size_t kk=0;kk<ss.size();kk++)for(int b=0;b<P;b++)if(SG[kk][b]){int c2b=q-l+kk;
     for(int c2=0;c2<q;c2++)if(c2!=c2b)for(int c3b=0;c3b<r;c3b++)if(c3b!=c3)force(a,c2,c3,b,c2b,c3b);}}
   int cls=0;for(int v=0;v<nvar;v++)if(F(v)==v)cls++;
   U w=(U)mult(rs)*mult(ss)*powp(cls);
   // values: nonzero entries carry bq-1 / br-1 choices -> already enumerated as distinct functions
   int var=(any2?0:1)|(any3?0:2); // which restricted families include it
   res[0]+=w; if(!any2)res[1]+=w; if(!any3)res[2]+=w; if(!any2&&!any3)res[3]+=w;}
  printf("F %d %d %s %s %s %s\n",l,m,S(res[0]).c_str(),S(res[1]).c_str(),S(res[2]).c_str(),S(res[3]).c_str());}
}
