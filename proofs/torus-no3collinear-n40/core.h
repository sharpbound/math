// Adapted from round-3/torus-lifts/lifts.cpp. Geometry and 0/1/2 boards.
#include <unistd.h>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <array>
#include <set>
#include <map>
#include <algorithm>
#include <cassert>
using namespace std;
using U=unsigned;
using B=uint64_t;
int pc(U x){return __builtin_popcount(x);}
int low(U x){return __builtin_ctz(x);}
constexpr U ALL=(1<<25)-1;
#define EACH(i,m) for(U i##bits=(m),i; i##bits && ((i=low(i##bits)),true); i##bits &= i##bits-1)
U L[30];
struct Perm{U p[25];U operator()(U x)const{U y=0;EACH(i,x)y|=p[i];return y;}};
vector<Perm> group;
void plane(){
 for(int i=0;i<25;i++)for(int d=0;d<6;d++)L[d*5+(d==5?i/5:(d*(i/5)+i%5)%5)] |=1u<<i;
 for(int i=0;i<625;i++){
  int a=i%5,b=i/5%5,c=i/25%5,d=i/125;
  if((a*d-b*c)%5==0)continue;
  for(int j=0;j<25;j++){
   Perm p; for(int q=0;q<25;q++){int x=q/5,y=q%5;p.p[q]=1u<<(5*((a*x+b*y+j/5)%5)+(c*x+d*y+j%5)%5);}
   group.push_back(p);
  }
 }assert(group.size()==12000);
}
int N; U D,Z,S,F;int w[30];
// For one parity class the vector of odd multiplicities vanishes on Z
// and sums to zero over each full line. Solve this binary system.
vector<U> kernel(){
 U pivot[25]={};EACH(j,F){U x=L[j];while(x && pivot[low(x)])x^=pivot[low(x)];if(x)pivot[low(x)]=x;}
 EACH(j,Z){U x=1u<<j;while(x && pivot[low(x)])x^=pivot[low(x)];if(x)pivot[low(x)]=x;}
 vector<U> basis;
 for(int i=0;i<25;i++)if(!pivot[i]){U x=1u<<i;for(int j=i-1;j>=0;j--)if(pc(pivot[j]&x)%2)x|=1u<<j;basis.push_back(x);}
 return basis;
}
int num;vector<Perm> stabilizer;long long totals[6];

// Necessary profiles from exhaustive Z8 arc enumeration. A tuple gives counts
// in the four parity classes; the companion tuple counts repeated mod-4 pairs.
struct Profile { int sz[4],eq[4]; };

struct Range { int lo=7,hi=-1,cap=0; };
struct Constraint {Range e[4];};
Constraint target[9][7][7][7]; bool pairOK[9][7][7],oneOK[9][7];
#include <unordered_set>
bool global_inj,audit;
// One nibble per mod-4 residue. Translate the distinct rooted multisets
// after enumeration, since translation does not alter collinearity.
unordered_set<B> rooted[9], mod4[9], prefixes[4][9];
// Keep actual cells of the first h parities and collapse remaining cells
// to one per parity. Thus a lookup can reject a partial labelling.
B prefixKey(B code,int h){
 B v=0;
 for(int i=0;i<16;i++){
  int b=i&5,p=(b&1)+((b>>1)&2);
  v+=((code>>(4*i))&15)<<(4*(p<h?i:b));
 }
 return v;
}
int arcs[10];B blk[64][64];
void visit(B mask,B free,int k){
 ++arcs[k];assert(k<=8);
 if(k>=3){
  int h[16]={},c[4]={},e[4]={};
  for(B t=mask;t;t&=t-1){int i=__builtin_ctzll(t),p=(i&1)+((i>>2)&2); c[p]++;e[p]+=h[(i&3)+((i>>1)&12)]++;}
  B code=0;for(int i=0;i<16;i++)code|=B(h[i])<<(4*i);rooted[k].insert(code);
  array<int,4> a;for(int i=0;i<4;i++){assert(c[i]<=6 && e[i]<=6);a[i]=c[i]*10+e[i];}
  sort(a.begin(),a.end());static set<array<int,4>> seen;
  if(seen.insert(a).second) do{
   Profile p;for(int i=0;i<4;i++){p.sz[i]=a[i]/10;p.eq[i]=a[i]%10;}

   pairOK[k][p.sz[0]][p.sz[1]]=1;
   oneOK[k][p.sz[0]]=true;
   if(k==8)for(int i:p.sz)assert(i%2==0);
   auto &t=target[k][p.sz[0]][p.sz[1]][p.sz[2]];
   for(int i=0;i<4;i++){
    t.e[i].lo=min(t.e[i].lo,p.eq[i]); t.e[i].hi=max(t.e[i].hi,p.eq[i]);
    
    // universal bound from the number of equal pairs; need not depend on h
    t.e[i].cap=(t.e[i].hi>=6?4:t.e[i].hi>=3?3:t.e[i].hi?2:1);
   }
  }while(next_permutation(a.begin(),a.end()));
 }
 while(free){int i=__builtin_ctzll(free);free&=free-1; B avail=free;
  for(B t=mask;t;t&=t-1)avail&=~blk[i][__builtin_ctzll(t)];
  visit(mask|(B(1)<<i),avail,k+1);
 }
}
void small(){
 for(int a=0;a<8;a++)for(int b=0;b<8;b++)if((a|b)&1)for(int r=0;r<8;r++){
  B m=0;for(int i=0;i<64;i++)if((a*(i%8)+b*(i/8))%8==r)m|=B(1)<<i;
  for(B s=m;s;s&=s-1)for(B t=m;t;t&=t-1)blk[__builtin_ctzll(s)][__builtin_ctzll(t)]|=m;
 }
 visit(1,~B(1),1);assert(arcs[8]==26304&&!arcs[9]);
 for(int k=3;k<=8;k++)for(B m:rooted[k])for(int x=0;x<4;x++)for(int y=0;y<4;y++){
  B t=0;
  for(int i=0;i<16;i++)t|=((m>>(4*i))&15)<<(4*(((i+x)&3)+4*((i/4+y)&3)));
  mod4[k].insert(t);
 }
 for(int k=3;k<=8;k++)for(B code:mod4[k])for(int h=1;h<4;h++)prefixes[h][k].insert(prefixKey(code,h));
 for(int k=0;k<=2;k++)for(int a=0;a<=k;a++)for(int b=0;b<=k-a;b++)for(int c=0;c<=k-a-b;c++){
  int v[]={a,b,c,k-a-b-c};oneOK[k][a]=pairOK[k][a][b]=true;
  for(int i=0;i<4;i++)target[k][a][b][c].e[i]={0,int(v[i]==2),1+int(v[i]==2)};
 }
}
struct Color{U odd,two;int sz;int count(int j)const{return pc(odd&L[j])+2*pc(two&L[j]);}};
vector<Color> colors;
long long pairs,parts,filtered;

// Fix one parity and assign actual mod-4 classes to all points in it.
// Permuting these four labels is harmless for equality and multiplicities.
struct BlockSearch {
 int n,pos[34],sz[4],cap[30],nb[34],by[34][6],ct[30],done[30],eq[30],mx[30],mn[30];
 int val[34],freq[30][4],entry[34][34];
 vector<vector<int>> *out=nullptr;
 bool dfs(int i,int used){
  if(i==n){if(!out)return true;out->emplace_back(val,val+n);return false;}
  for(int k=0;k<min(used+1,4);k++){
   if(global_inj && sz[k]>=4)continue;
   bool ok=true;for(int j=0;j<i;j++)if(val[j]==k&&!entry[i][j]){ok=false;break;}if(!ok)continue;
   int r=0;for(;r<nb[i];r++){
    int l=by[i][r];int v=freq[l][k];int e=eq[l]+v;
    if(v>=cap[l]||e>mx[l]||e+(cap[l]-1)*(ct[l]-done[l]-1)<mn[l])break;
    ++freq[l][k];++done[l];eq[l]=e;
   }
   if(r==nb[i]){val[i]=k;++sz[k];if(dfs(i+1,max(k+1,used)))return true;--sz[k];}
   while(r){int l=by[i][--r];eq[l]-=--freq[l][k];--done[l];}
  }
  return false;
 }
 bool test(Color a,U nonempty,const Constraint *constraints[30],int which){
  n=0;for(int j=0;j<30;j++){ct[j]=a.count(j);auto r=constraints[j]->e[which];mx[j]=r.hi;mn[j]=r.lo;cap[j]=r.cap;}
  EACH(p,a.two){pos[n++]=p;pos[n++]=p;} EACH(p,a.odd)pos[n++]=p;
  for(int i=0;i<n;i++){
   U bit=1U<<pos[i];
   for(int j=0;j<30;j++)if((L[j]&bit)&&ct[j]>=2)by[i][nb[i]++]=j;
   for(int h=0;h<i;h++){
    entry[i][h]=1;if(pos[i]==pos[h]&&nonempty==4)entry[i][h]=0;
    for(int r=0;r<nb[i];r++)if((L[by[i][r]]>>pos[h]&1)&&!mx[by[i][r]])entry[i][h]=0;
   }
  }
  return dfs(0,0);
 }
};
// Mod-4 partitions, then labelled residues, then mod-8 CSP.
using Vec=vector<int>;
struct Exact {
 vector<Vec> domain[4];
 int site[34],color[34],q[34],start[5];
 bool meet[34][34],join[34][34][34];
 long long tries=0;
 void init(Color col[],const Constraint *constraints[30]){
  int n=0;
  for(int i=0;i<4;i++){
   start[i]=n;BlockSearch s{};s.out=domain+i;s.test(col[i],col[0].sz?4:3,constraints,i);
   assert(!domain[i].empty());
   for(int j=0;j<s.n;j++){site[n]=s.pos[j];color[n++]=i;}
  }
  start[4]=n;assert(n==N);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
   U e=(1u<<site[i])|(1u<<site[j]);
   meet[i][j]=site[i]==site[j];
   for(int k=0;k<N;k++){
    U f=e|(1u<<site[k]);join[i][j][k]=false;
    for(int l=0;l<30;l++)if(w[l]>=3&&(L[l]&f)==f){join[i][j][k]=meet[i][j]=true;break;}
   }
  }
 }
 // high bits: choose a variable with fewest available values, forward-check
 // all pairs and all triples whose second known member was just fixed.
 B options[34];int picked[34];long long nodes=0;
 bool lift(int depth){
  ++nodes;if(depth==N)return true;
  int i=-1,h=5;
  for(int j=0;j<N;j++)if(options[j]){
   int z=__builtin_popcountll(options[j]);if(z<h)i=j,h=z;
  }
  assert(i>=0);picked[depth]=i;
  B saved[34];copy(options,options+N,saved);
  for(B t=options[i];t;t&=t-1){
   options[i]=0;q[i]=__builtin_ctzll(t);bool ok=true;
   for(int j=0;j<N;j++)if(options[j]&&meet[i][j]){
    options[j]&=~(B(1)<<q[i]);
    for(int s=0;s<depth;s++){
     int k=picked[s];if(join[i][j][k])options[j]&=~blk[q[i]][q[k]];
    }
    if(!options[j]){ok=false;break;}
   }
   if(ok&&lift(depth+1))return true;
   copy(saved,saved+N,options);
  }
  return false;
 }
 // AGL(2,2)=S4; map the first point of each of the first three
 // classes to 0, e1, e2 mod 8, respectively, by affine normalization.
 long long passed=0;
 int seq[30],on[30][8];long long suffix[5];
 bool labels(int i){
  if(i==0){
   for(int l=0;l<30;l++){
    seq[l]=l;int n=0;for(int j=0;j<N;j++)if(L[l]>>site[j]&1)on[l][n++]=j;
    assert(n==w[l]);
   }
   sort(seq,seq+30,[](int a,int b){return w[a]>w[b];});
   suffix[4]=1;
   for(int h=3;h>=0;h--){size_t n=domain[h].size()*(start[h]==start[h+1]?1:h==3?24:6);
    assert(n&&suffix[h+1]<=INT64_MAX/n);suffix[h]=suffix[h+1]*n;}
  }
  if(i>=2&&!audit)for(int l:seq){
   if(w[l]<3)break;
   B m=0;
   for(int a=0;a<w[l];a++){
    int j=on[l][a];int t=color[j]<i?__builtin_ctzll(options[j]):(color[j]&1)+8*(color[j]>>1);
    m+=B(1)<<(4*((t&3)+((t>>1)&12)));
   }
   auto &table=i==4?mod4[w[l]]:prefixes[i][w[l]];
   if(!table.count(m)){tries+=suffix[i];return false;}
  }
  if(i==4){++tries;++passed;return lift(0);}
  if(start[i]==start[i+1])return labels(i+1);int perm[]={0,1,2,3};
  do{
   if(i<3&&perm[0])continue;
   for(auto &v:domain[i]){
    assert(v[0]==0);
    for(int j=start[i];j<start[i+1];j++){
     int b=perm[v[j-start[i]]];int z=(i&1)+8*(i>>1)+2*(b&1)+16*(b>>1);
     B m=1;if(i==3||j!=start[i])m|=B(1)<<4|B(1)<<32|B(1)<<36;
     options[j]=m<<z;
    }
    if(labels(i+1))return true;
   }
  }while(next_permutation(perm,perm+4));
  return false;
 }
 void show(){
  printf("\n[");for(int i=0;i<N;i++)printf("%s[%d,%d]",i?",":"",(16*(site[i]/5)+25*(q[i]%8))%40,(16*(site[i]%5)+25*(q[i]/8))%40);puts("]");
 }
};
void solve();
// Use a visited array indexed by all 25 bits, processing increasing D.
void weights(){
 vector<bool> seen(1u<<25);
 for(D=0;D<=ALL;D++){
  int z=pc(D)-(N-25);if(z<0||pc(D)+z>25||seen[D])continue;
  vector<int> stab;
  for(int j=0;j<int(group.size());j++){U t=group[j](D);seen[t]=true;if(t==D)stab.push_back(j);}
  vector<U> need;int demand=0;
  for(U l:L){int a=pc(l&D)-3;if(a<=0)continue; demand+=a;need.push_back(l&~D);if(a==2)demand=100;}
  if(demand>6*z)continue;
  U free=ALL^D;
  for(Z=free;;Z=(Z-1)&free){
   if(pc(Z)==z){bool ok=true;for(U l:need)if(!(Z&l)){ok=false;break;}
    if(ok)for(int j:stab)if(group[j](Z)<Z){ok=false;break;}
    if(ok)solve();
   }
   if(!Z)break;
  }
 }
 printf("N%d orbits %d\n",N,num);
}

