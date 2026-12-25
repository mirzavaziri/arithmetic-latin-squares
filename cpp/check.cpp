#include "rod_lib.h"
#include "eng_lib.h"
// random rod configs for coords (Z4,b2),(Z9 or Z4,b2),(Zp3,b3): compare direct CSP count with group product over pins
mt19937 rng(12345);
int main(int ac,char**av){int q2=atoi(av[1]),q3=atoi(av[2]),bb3=atoi(av[3]),trials=atoi(av[4]);
 // rod side
 P[0]=2;E[0]=2;B[0]=2;P[1]=q2;E[1]=2;B[1]=2;P[2]=q3;E[2]=1;B[2]=bb3;for(int i=0;i<3;i++)NV[i]=E[i]==2?P[i]*P[i]:P[i];
 NR=NV[0]*NV[1]*NV[2];for(int a=0;a<NV[0];a++)for(int b=0;b<NV[1];b++)for(int c=0;c<NV[2];c++)row.push_back({a,b,c});
 NVAR=0;map<array<int,4>,int> vid;for(int r=0;r<NR;r++)for(int i=0;i<3;i++){if(E[i]<2){bvar[i][r]=-1;continue;}array<int,4> k={i,row[r][0],row[r][1],row[r][2]};k[1+i]=fd(i,row[r][i]);auto it=vid.find(k);if(it==vid.end()){vid[k]=NVAR;dom.push_back(P[i]);bvar[i][r]=NVAR++;}else bvar[i][r]=it->second;}
 // engine side
 p1=2;p2=q2;p3=q3;b3=bb3;NS=1;for(int i=0;i<p2;i++)NS*=p1;for(int i=0;i<p1;i++)NS*=p2;P1P2=p1*p2;
 int bad=0;
 for(int tr=0;tr<trials;tr++){
  // random disjoint nonempty subsets
  auto dis=[&](int n,int&A,int&Bm){do{A=0;Bm=0;for(int i=0;i<n;i++){int r=rng()%3;if(r==1)A|=1<<i;if(r==2)Bm|=1<<i;}}while(!A||!Bm);};
  int X2,X3,Y1,Y3,Z1,Z2;dis(NV[0],X2,X3);dis(NV[1],Y1,Y3);dis(NV[2],Z1,Z2);
  auto rel=[&](int S1,int n1,int S2,int n2,int b){vector<int> g(n1*n2,0);while(true){fill(g.begin(),g.end(),0);for(int i=0;i<n1;i++)if(S1>>i&1)for(int j=0;j<n2;j++)if(S2>>j&1)g[i*n2+j]=(rng()%2)?1+rng()%(b-1):0;
    bool ok=true;for(int i=0;i<n1;i++)if(S1>>i&1){bool h=false;for(int j=0;j<n2;j++)h|=g[i*n2+j]>0;ok&=h;}for(int j=0;j<n2;j++)if(S2>>j&1){bool h=false;for(int i=0;i<n1;i++)h|=g[i*n2+j]>0;ok&=h;}if(ok)return g;}};
  auto R1=rel(Y1,NV[1],Z1,NV[2],2),R2=rel(X2,NV[0],Z2,NV[2],2),R3=rel(X3,NV[0],Y3,NV[1],bb3);
  for(int r=0;r<NR;r++){auto&x=row[r];a1[r]=R1[x[1]*NV[2]+x[2]];a2[r]=R2[x[0]*NV[2]+x[2]];a3[r]=R3[x[0]*NV[1]+x[1]];}
  total=0;evalcfg();U direct=total;
  // group product: T1(w,u2) mask over v2, T2(w,u1) mask over v1 ; c1=u1+2*v1 , c2=u2+q2*v2
  int T1[8][8]={},T2[8][8]={};
  for(int c2=0;c2<NV[1];c2++)for(int w=0;w<NV[2];w++)if(R1[c2*NV[2]+w])T1[w][c2%q2]|=1<<(c2/q2);
  for(int c1=0;c1<NV[0];c1++)for(int w=0;w<NV[2];w++)if(R2[c1*NV[2]+w])T2[w][c1%2]|=1<<(c1/2);
  vector<pair<int,int>> xs,ys;int f1=(1<<q2)-1;
  for(int w=0;w<q3;w++){for(int u=0;u<2;u++)if(T2[w][u]==1||T2[w][u]==2)xs.push_back({w,u});for(int u=0;u<q2;u++)if(T1[w][u]&&T1[w][u]!=f1)ys.push_back({w,u});}
  long long np=1;for(auto&_:xs)np*=2;for(auto&_:ys)np*=q2;
  U sum=0;
  for(long long z=0;z<np;z++){long long y=z;int XP[8][8],YP[8][8];for(auto&e:xs){XP[e.first][e.second]=y%2;y/=2;}for(auto&e:ys){YP[e.first][e.second]=y%q2;y/=q2;}
   U prod=1;for(int u1=0;u1<2&&prod;u1++)for(int u2=0;u2<q2&&prod;u2++){vector<int> R(P1P2,0);for(int v1=0;v1<2;v1++)for(int v2=0;v2<q2;v2++)R[v1*q2+v2]=R3[(u1+2*v1)*NV[1]+(u2+q2*v2)];
     vector<SD> d(q3);for(int w=0;w<q3;w++){int t1=T1[w][u2],t2=T2[w][u1];d[w]={t1,(t1&&t1!=f1)?YP[w][u2]:-1,t2,(t2==1||t2==2)?XP[w][u1]:-1};}
     prod*=G(R,d);}
   sum+=prod;}
  if(sum!=direct){bad++;printf("MISMATCH trial %d direct %llu group %llu\n",tr,(u64)direct,(u64)sum);}
 }
 printf("trials %d mismatches %d\n",trials,bad);}
