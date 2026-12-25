// direct count. args: k then p e b per coordinate. value digits: first b, then p. a(0) fixed to 0, multiplied back
#include <bits/stdc++.h>
using namespace std;typedef unsigned long long u;typedef unsigned __int128 U;int k,p[3],e[3],b[3],N=1,V=1;vector<vector<vector<int>>>C,W;vector<vector<vector<u>>>ok;double T0;
int lca(const vector<int>&x,const vector<int>&y){int d=0;while(d<(int)x.size()&&x[d]==y[d])d++;return d;}
unordered_map<string,U> memo;
U rec(vector<u>&d,u left){if(!left)return 1;
 // split into connected components of still-interacting rows
 vector<int>v;for(u x=left;x;x&=x-1)v.push_back(__builtin_ctzll(x));
 u seen=1ull<<v[0];vector<int>q{v[0]};for(size_t h=0;h<q.size();h++)for(int o:v)if(!(seen>>o&1)){bool in=false;for(u z=d[q[h]];z&&!in;z&=z-1)if(d[o]&~ok[q[h]][o][__builtin_ctzll(z)])in=true;if(in){seen|=1ull<<o;q.push_back(o);}}
 if(seen!=left){U a=rec(d,seen);return a?a*rec(d,left&~seen):0;}
 string key((char*)&left,8);for(int o:v)key.append((char*)&d[o],8);auto it=memo.find(key);if(it!=memo.end())return it->second;
 int B=-1,bc=99;for(int o:v){int c=__builtin_popcountll(d[o]);if(!c)return 0;if(c<bc)bc=c,B=o;}
 U t=0;u l=left&~(1ull<<B);for(u z=d[B];z;z&=z-1){int i=__builtin_ctzll(z);vector<u>q2=d;bool f=true;for(int o:v)if(o!=B){q2[o]&=ok[B][o][i];f&=q2[o]!=0;}if(f)t+=rec(q2,l);}
 if(memo.size()<20000000)memo[key]=t;return t;}
int main(int c,char**v){k=atoi(v[1]);for(int i=0;i<k;i++){p[i]=atoi(v[2+3*i]);e[i]=atoi(v[3+3*i]);b[i]=atoi(v[4+3*i]);for(int j=0;j<e[i];j++){N*=p[i];V*=j?p[i]:b[i];}}
 auto mk=[&](int n,bool val){vector<vector<vector<int>>>r;for(int t=0;t<n;t++){int x=t;vector<vector<int>>y;for(int i=0;i<k;i++){vector<int>z;for(int j=0;j<e[i];j++){int m=val&&!j?b[i]:p[i];z.push_back(x%m);x/=m;}y.push_back(z);}r.push_back(y);}return r;};
 C=mk(N,false);W=mk(V,true);ok.assign(N,vector<vector<u>>(N,vector<u>(V,0)));
 for(int s=0;s<N;s++)for(int t=0;t<N;t++)if(s!=t)for(int i=0;i<V;i++)for(int j=0;j<V;j++){bool h=false;for(int x=0;x<k;x++)h|=lca(W[i][x],W[j][x])>lca(C[s][x],C[t][x]);if(h)ok[s][t][i]|=1ull<<j;}
 vector<u>d(N);for(int t=1;t<N;t++)d[t]=ok[0][t][0];u all=N==64?~0ull:(1ull<<N)-1;U r=rec(d,all&~1ull)*V;string s;do{s+=char('0'+(int)(r%10));r/=10;}while(r);reverse(s.begin(),s.end());printf("direct");for(int i=2;i<c;i++)printf(" %s",v[i]);printf(": %s\n",s.c_str());fflush(stdout);}
