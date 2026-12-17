// No imported problem code. Row-major labels x + 5*y, 2 bits per site.
#ifdef NDEBUG
#error assertions required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <fstream>
#include <vector>
#include <map>
#include <set>
#include <numeric>
#include <string>
using namespace std;
using K=uint64_t;
using G=array<unsigned char,25>;
using V=array<int,5>;
int get(K k,int p){return (k>>(2*p))&3;}
string show(K k){string s;for(int i=0;i<25;i++)s+='0'+get(k,i);return s;}
K act(K k,const G& g){K b=0;for(int i=0;i<25;i++)b|=K(get(k,i))<<(2*g[i]);return b;}
G mul(G g,G h){for(auto &v:h)v=g[v];return h;}
vector<G> group;
struct Class{vector<int> ids; vector<pair<int,int>> tests;};
vector<Class> classes;
void initgroup(){
 map<G,int> id;
 for(int a=0;a<25;a++)for(int b=0;b<25;b++)for(int t=0;t<25;t++){
  G g;for(int i=0;i<25;i++)g[i]=((i%5*(a%5)+i/5*(b%5)+t%5)%5)+5*((i%5*(a/5)+i/5*(b/5)+t/5)%5);
  if(set<int>(g.begin(),g.end()).size()==25){assert(id.emplace(g,group.size()).second);group.push_back(g);}
 }
 assert(group.size()==12000);set<int> done;
 for(int i=0;i<12000;i++)if(!done.count(i)){
  set<int> c;for(auto h:group){G inv;for(int j=0;j<25;j++)inv[h[j]]=j;c.insert(id.at(mul(h,mul(group[i],inv))));}
  Class r; for(int j:c){assert(done.insert(j).second);r.ids.push_back(j);}assert(r.ids.front()==i);
  for(int j=0;j<25;j++)if(group[i][j]!=j)r.tests.emplace_back(j,group[i][j]);classes.push_back(r);
 }assert(done.size()==12000);
}
struct Row{V v;int k;};
vector<Row> rows[9];
struct Bits{K w[3]={};void add(int j){w[j/64]|=K(1)<<(j%64);}void meet(const Bits& b){for(int i=0;i<3;i++)w[i]&=b.w[i];}bool empty(){return !(w[0]|w[1]|w[2]);}};
Bits fit[9][5][4];
vector<K> labels[4];
// Each nonhorizontal constraint is indexed by endpoint x on last row z and dx/dy s.
void pattern(int n,V weight){
 V order={0,1,2,3,4};sort(order.begin(),order.end(),[&](int a,int b){return rows[weight[a]].size()<rows[weight[b]].size();});
 int z=order[4],w=weight[z];
 int pos[5][5][4];for(int x=0;x<5;x++)for(int s=0;s<5;s++)for(int i=0;i<4;i++)pos[x][s][i]=(x+25+s*(order[i]-z))%5;
 for(auto &a:rows[weight[order[0]]])for(auto &b:rows[weight[order[1]]])for(auto &c:rows[weight[order[2]]]){
  int rem[5][5];bool ok=true;
  for(int x=0;x<5;x++)for(int s=0;s<5;s++){
   auto p=pos[x][s];rem[x][s]=8-a.v[p[0]]-b.v[p[1]]-c.v[p[2]];if(rem[x][s]<0)ok=false;
  }if(!ok)continue;
  K abc=(K(a.k)<<(10*order[0]))|(K(b.k)<<(10*order[1]))|(K(c.k)<<(10*order[2]));
  for(auto &d:rows[weight[order[3]]]){
   Bits candidates=fit[w][0][3];int total=0;
   for(int x=0;x<5;x++){
    int limit=3;for(int s=0;s<5;s++)limit=min(limit,rem[x][s]-d.v[pos[x][s][3]]);
    if(limit<0)break;
    total+=limit;candidates.meet(fit[w][x][limit]);if(candidates.empty())break;
    if(x==4 && total>=w)for(int i=0;i<3;i++)for(K bits=candidates.w[i];bits;bits&=bits-1){
     K k=abc|(K(d.k)<<(10*order[3]))|(K(rows[w][64*i+__builtin_ctzll(bits)].k)<<(10*z));
     bool triple=(k&(k>>1)&0x5555555555555555ULL)!=0;assert(n==33||!triple);
     labels[n==33?int(triple):n-32].push_back(k);
    }
   }
  }
 }
}
void patterns(int n,V a,int i,int left){if(i==5){assert(!left);pattern(n,a);return;}
 for(int v=max(0,left-8*(4-i));v<=min(8,left);v++){a[i]=v;patterns(n,a,i+1,left-v);}}
void generate(int n){
 for(auto &r:rows)r.clear();for(auto &a:fit)for(auto &b:a)for(auto &c:b)c=Bits{};
 for(int k=0;k<1024;k++){
  V v;for(int x=0;x<5;x++)v[x]=get(k,x);int w=accumulate(v.begin(),v.end(),0);
  if(w>8||(*max_element(v.begin(),v.end())==3 && (w!=8||n!=33)))continue;
  int j=rows[w].size();assert(j<192);rows[w].push_back({v,k});for(int x=0;x<5;x++)for(int m=v[x];m<=3;m++)fit[w][x][m].add(j);
 }
 patterns(n,V{},0,n);cerr<<"generated "<<n<<endl;
}
// Every labeled board tested against one actual permutation per conjugacy class.
void certify(int which,string name){
 auto &l=labels[which];sort(l.begin(),l.end());assert(adjacent_find(l.begin(),l.end())==l.end());
 ofstream out(name+".fix");K sum=0;
 for(auto &r:classes){K f=0;for(K k:l){bool ok=true;for(auto [i,j]:r.tests)if(get(k,i)!=get(k,j)){ok=false;break;}f+=ok;}
  for(int j:r.ids){out<<j<<' '<<r.ids.front()<<' '<<f<<' ';for(int i:group[j])out<<char('A'+i);out<<'\n';sum+=f;}
 }assert(sum%12000==0&&out.good());cout<<name<<" B="<<l.size()<<" FixSum="<<sum<<" Burnside="<<sum/12000<<endl;
 // Exact associative array label -> minimum orbit key, checked disjoint, exhaustive.
 size_t h=1;while(h<l.size()*2)h*=2;vector<K> table(h),rep(h);
 auto slot=[&](K k){K t=(k^(k>>23))*11400714819323198485ULL;t^=t>>32;t&=h-1;while(table[t]&&table[t]!=k)t=(t+1)&(h-1);return t;};
 for(K k:l)table[slot(k)]=k;
 ofstream manifest(name+".reps");int count=0;map<pair<int,int>,int> hist;
 for(K k:l)if(!rep[slot(k)]){
  int stab=0,size=0;for(auto &g:group){K b=act(k,g);assert(b>=k);size_t t=slot(b);assert(table[t]==b);stab+=b==k;
   if(!rep[t]){rep[t]=k;size++;}else assert(rep[t]==k);
  }assert(stab*size==12000);count++;
  int m=8,n3=0,N=0;for(int p=0;p<25;p++){N+=get(k,p);n3+=get(k,p)==3;}
  for(int s=0;s<=5;s++)for(int b=0;b<5;b++){int w=0;for(int x=0;x<5;x++)w+=get(k,s==5?b+5*x:x+5*((b+s*x)%5));assert(w<=8);m=min(m,w);}
  assert(N==(which<2?33:which+32)&&(n3>0)==(which==1));hist[{n3,m}]++;
  manifest<<show(k)<<' '<<size<<' '<<stab<<' '<<n3<<' '<<m<<'\n';
 }
 for(K k:l)assert(rep[slot(k)]);assert(count==sum/12000&&manifest.good());cout<<"direct "<<count<<" (#triples,min)=orbits ";for(auto [p,v]:hist)cout<<'('<<p.first<<','<<p.second<<")="<<v<<' ';cout<<endl;
 l.clear();l.shrink_to_fit();
}
int main(){initgroup();cout<<"classes "<<classes.size()<<endl;generate(33);certify(0,"33b");certify(1,"33t");generate(34);certify(2,"34");generate(35);certify(3,"35");}
