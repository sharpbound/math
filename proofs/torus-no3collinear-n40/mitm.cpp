// Half-board MITM solver for N = 33 (max multiplicity <= 2) on Z_40^2. Site index 5*x+y.
#ifdef NDEBUG
#error assertions required
#endif
#include "core.h"
#include <chrono>
#include <tuple>
#include <cstring>
#include <string>
// 128-bit nibble arithmetic, no target-specific intrinsic required.
using Clock=chrono::steady_clock;
using LL=long long;
using V=__uint128_t;
void solve(){abort();} // input is the 6,523-orbit boards manifest
int shard=0,nshards=1;
bool countOnly=false, fixedOrder=false,flat=false,profile=false;
LL waveMust;
bool fast=true;
struct Stats{
 LL X,valid,left,right,firstR,both,pairs,checks,blocks,pass[4],exact,tries,passed,nodes,hits;
 double t0,t1,t2,t3,t4;
} st;
inline double elapsed(Clock::time_point a){return chrono::duration<double>(Clock::now()-a).count();}
struct Board{int id;U d,z;int zeros,mn,dim;};
vector<Board> boards(1);
void load(){
 FILE *f=fopen("boards","r");assert(f);
 Board b;
 while(fscanf(f," board %d %x %x %d %d %d",&b.id,&b.d,&b.z,&b.zeros,&b.mn,&b.dim)==6){
  assert(b.id==boards.size()&&pc(b.z)==b.zeros&&pc(b.d)==8+b.zeros&&!(b.d&b.z)&&!((b.d|b.z)&~ALL));boards.push_back(b);
 }assert(feof(f)&&boards.size()==6524);fclose(f);
}
int setup(){
 S=ALL^(D|Z);F=0;
 for(int j=0;j<30;j++){
  w[j]=5+pc(D&L[j])-pc(Z&L[j]);assert(w[j]>=N-32&&w[j]<=8);
  if(w[j]==8)F|=1u<<j;
 }
 int mn=*min_element(w,w+30);global_inj=mn>=3;return mn;
}
U inc[25],allow[9][9],other[9][9][9],bad[9][9];
int least[35],most[17];
V lut[3][512];
inline V pack(U m){return lut[0][m&511]+lut[1][(m>>9)&511]+lut[2][m>>18];}
inline V counts(Color c){return pack(c.odd)+2*pack(c.two);}
inline int get(V v,int j){return (v>>(4*j))&15;}
inline U incident(U m){U u=0;EACH(i,m)u|=inc[i];return u;}
// A bit in mask corresponds to the number of points of the first child.
struct Plan{U mask,flag;bool even,test;};
Plan plan[9][9];
#include "fastpart.h"
void init(){
 plane();small();
 for(int j=0;j<30;j++)EACH(i,L[j])inc[i]|=1u<<j;
 for(int i=0;i<25;i++){
  V p=0;EACH(j,inc[i])p|=V(1)<<(4*j);
  for(int m=0;m<512;m++)if(m>>(i%9)&1)lut[i/9][m]+=p;
 }
 for(int t=0;t<=34;t++)for(int i=0;i<4;i++){
  int x=(t+i)/4,y=min(4,max(0,t-4*i));least[t]+=x*(x-1)/2;if(t<=16)most[t]+=y*(y-1)/2;
 }
 for(int k=0;k<=8;k++)for(int a=0;a<=6;a++)for(int b=0;b<=6;b++)for(int c=0;c<=6;c++)if(target[k][a][b][c].e[0].hi>=0){
  assert(a+b+c<=k);allow[k][a+b]|=1u<<a;other[k][a+b][a]|=1u<<c;
 }
 int rect=0;
 for(int k=0;k<=8;k++)for(int t=0;t<=k;t++){
  U l=allow[k][t],r=allow[k][k-t],missing=0;
  assert(bool(l)==bool(r));
  EACH(a,l){assert((other[k][t][a]&~r)==0);U m=r^other[k][t][a];if(m){assert(!missing||missing==m);missing=m;bad[k][t]|=1u<<a;}}
  rect+=!!missing;
  U full=(2u<<t)-1;bool even=!(l&0xaaa);if(even)full&=0x555;
  plan[k][t]={l,bad[k][t],even,l!=full};
  // The only impossible sums are odd sums on full lines.
  assert(bool(l)==!(k==8&&(t&1)));
 }
 for(int k=0;k<=8;k++)for(int t=0;t<=k;t++)EACH(a,allow[k][t])EACH(c,allow[k][k-t]){
  assert(bool(other[k][t][a]>>c&1)==!((bad[k][t]>>a&1)&&(bad[k][k-t]>>c&1)));
 }
 assert(rect==2);fprintf(stderr,"startup all k=0..8 OK, %d rectangles, mod4:",rect);for(int k=3;k<=8;k++)fprintf(stderr," %zu",mod4[k].size());fputc('\n',stderr);
}
auto key(Color a){return make_tuple(a.sz,a.odd,a.two);}
const char *output=nullptr;
Color goal[4];
void finish(Color col[],const Constraint *rules[]){
 auto t=Clock::now();Exact ex;ex.init(col,rules);bool hit=ex.labels(0);
 assert(hit||ex.tries==ex.suffix[0]);assert(st.tries<=INT64_MAX-ex.tries);
 st.exact++;st.tries+=ex.tries;st.passed+=ex.passed;st.nodes+=ex.nodes;st.t4+=elapsed(t);
 if(hit){
  ++st.hits;FILE *f=fopen(output?output:"points33.json",output?"w":"wx");assert(f);fprintf(f,"[");
  for(int i=0;i<N;i++)fprintf(f,"%s[%d,%d]",i?",":"",(16*(ex.site[i]/5)+25*(ex.q[i]%8))%40,(16*(ex.site[i]%5)+25*(ex.q[i]/8))%40);
  fprintf(f,"]\n");assert(fclose(f)==0);
  if(!output){fprintf(stderr,"LIFT: verify points33.json\n");exit(33);}
  if(N<32){bool collision=false;for(int i=0;i<N;i++)for(int j=0;j<i;j++)if(ex.q[i]==ex.q[j]){assert(!ex.meet[i][j]&&ex.site[i]!=ex.site[j]);collision=true;}assert(collision);}
 }assert(hit==bool(output));
}
struct Split{Color a,b;U flags,da,db;V val;};
// A forced same-site repeat is impossible with all classes nonempty.
// When a class is empty, it must still be consistent on all incident lines.
void check4(const Split &l,const Split &r,V x){
 Color col[]={l.a,l.b,r.a,r.b};
 if(output)for(int i=0;i<4;i++)if(key(goal[i])!=key(col[i]))return;
 if(audit&&key(l.b)>key(r.a))return; // ONLY for #5601, whose stabilizer is trivial
 ++st.checks;
 const Constraint *rules[30];int hi[4]={},lo[4]={};U force[4]={},ban[4]={};
 U db[]={l.da,l.db,r.da,r.db};bool all=l.a.sz!=0;
 V y=x-l.val;
 if(all&&!audit&&fast){
  B sums=0;
  for(int j=0;j<30;j++){
   int a=get(l.val,j),b=get(y,j),c=get(r.val,j);assert(a<=6&&b<=6&&c<=6);
   auto &s=summary[w[j]][a][b][c];assert(s.rule);rules[j]=s.rule;sums+=s.sums;
   if(s.force&((l.da>>j&1)|((l.db>>j&1)<<1)|((r.da>>j&1)<<2)|((r.db>>j&1)<<3)))return;
  }
  for(int i=3;i>=0;i--){int t=col[i].sz;if(((sums>>(8*i))&255)<least[t]||(global_inj&&((sums>>(32+8*i))&255)>most[t]))return;}
  for(int i=3;i>=0;i--){++st.blocks;BlockSearch s{};if(!s.test(col[i],4,rules,i))return;st.pass[3-i]++;}
  finish(col,rules);return;
 }
 for(int j=0;j<30;j++){
  int a=get(l.val,j),b=get(y,j),c=get(r.val,j);assert(a<=6&&b<=6&&c<=6);
  auto &rule=target[w[j]][a][b][c];assert(rule.e[0].hi>=0);rules[j]=&rule;
  int v[]={a,b,c,w[j]-a-b-c};
  for(int i=0;i<4;i++){
   auto e=rule.e[i];hi[i]+=e.hi;lo[i]+=e.lo;
   if(!e.hi)ban[i]|=1u<<j;
   if(v[i]==2&&e.lo==1){if(all&&(db[i]>>j&1))return;force[i]|=1u<<j;}
  }
 }
 if(audit){
  ++waveMust;
  for(int i=3;i>=0;i--){if(hi[i]<least[col[i].sz])return;++st.blocks;BlockSearch s{};if(!s.test(col[i],all?4:3,rules,i))return;st.pass[3-i]++;}
  finish(col,rules);return;
 }
 for(int i=3;i>=0;i--){
  int t=col[i].sz;
  if(hi[i]<least[t]||(global_inj&&lo[i]>most[t]+(all?0:5*pc(col[i].two))))return;
  if(!all)EACH(p,col[i].two)if((inc[p]&force[i])&&(inc[p]&ban[i]))return;
 }
 for(int i=3;i>=0;i--){++st.blocks;BlockSearch s{};if(!s.test(col[i],all?4:3,rules,i))return;st.pass[3-i]++;}
 finish(col,rules);
}
// For all nonempty projected masks the tests reduce to child counts
// <= 4 in both children on some lines, plus two residual masks. Check
// the reduction against every line table at startup.
constexpr V ONES=~V(0)/15;
void validatePacked(){
 for(int k=0;k<=8;k++)for(int m=0;m<=k;m++)if(allow[k][m])for(int a=0;a<=m;a++){
  bool even=plan[k][m].even;
  bool ok=!(even&&(a&1))&&(!(m>=5&&k>=6&&!(k==6&&m==6))||max(a,m-a)<=4)&&!(k==6&&m==6&&(a==1||a==5));
  assert(ok==bool(allow[k][m]>>a&1));
  bool flag=k==7&&((m==2&&a==1)||(m==5&&(a==2||a==3)));
  if(ok)assert(flag==bool(bad[k][m]>>a&1));
 }
}
struct Search{
 double bySize[17]={};LL sizes[17]={},rc[17]={},jc[17]={};
 vector<Perm> stab;
 vector<Split> left,right;
 U can[2][30],flags[2][30],eq[2],test[2],cross,force[2];
 bool all;
 void children(int side,Color h,int minsize,int maxsize,vector<Split> &out){
  out.clear();if(minsize>maxsize)return;
  U fixed=0;if(all)EACH(i,h.two)if(inc[i]&force[side])fixed|=1u<<i;
  // Choose the orientation in which one singleton is absent; exactly one
  // child contains it. Then restore key order before joining.
  U omit=fast?(h.odd&-h.odd):0;
  AffineSpace s;if(!s.build((h.odd|h.two)^omit,eq[side],fixed))return;U odd=s.seed;
  int upper=omit?h.sz-minsize:maxsize;
  V total=counts(h),mask=0;U rem=test[side];
  if(all){EACH(j,test[side])if(!(w[j]==6&&get(total,j)==6)){
   mask|=V(8)<<(4*j);rem^=1u<<j;
  }}
  for(U i=0;i<(1u<<s.n);i++){
   if(i)odd^=s.base[low(i)];
   int k=pc(odd);U avail=h.two&~odd;
   if(k>upper||k+2*pc(avail)<minsize)continue;
   for(U two=avail;;two=(two-1)&avail){
    int t=k+2*pc(two);
    if(t>=minsize&&t<=upper){
     Color a{odd,two,t},b{odd^h.odd,avail^two,h.sz-t};
     V val=counts(a); // +3 sets the high bit iff the nibble is >=5; no carries
     if(!(((val+3*ONES)|((total-val)+3*ONES))&mask)){
      bool ok=true;
      EACH(j,rem)if(!(can[side][j]>>get(val,j)&1)){ok=false;break;}
      if(ok){
       if(omit&&key(b)<key(a)){swap(a,b);val=total-val;}
       if(key(a)<=key(b)&&a.sz<=maxsize){
        U f=0;EACH(j,cross)f|=((flags[side][j]>>get(val,j))&1)<<j;
        out.push_back({a,b,f,incident(a.two),incident(b.two),val});
       }
      }
     }
    }
    if(!two)break;
   }
  }
 }
 void join(V v){
  if(flat||left.size()*right.size()<4096){for(auto &l:left)for(auto &r:right){++st.pairs;if(!(l.flags&r.flags)&&l.b.sz<=r.a.sz)check4(l,r,v);}return;}
  // Process right by increasing C; compatible B form a growing prefix.
  sort(left.begin(),left.end(),[](auto &l,auto &r){return l.b.sz<r.b.sz;});
  sort(right.begin(),right.end(),[](auto &l,auto &r){return l.a.sz<r.a.sz;});
  size_t n=0;
  for(auto &r:right){while(n<left.size()&&left[n].b.sz<=r.a.sz)n++;st.pairs+=n;
   for(size_t i=0;i<n;i++)if(!(left[i].flags&r.flags))check4(left[i],r,v);
  }
 }
 void half(Color x,V v){
  ++st.valid;Color y{S^x.odd,D&~(x.odd|x.two),N-x.sz};
  auto t=profile?Clock::now():Clock::time_point{};
  // For |X| <= floor(|Y|/2), A may be empty, but only if every
  // possible X-line split allows zero. Otherwise force A nonempty.
  bool canEmpty=x.sz<=y.sz/2;
  all=fast&&!audit;
  eq[0]=eq[1]=test[0]=test[1]=cross=force[0]=force[1]=0;
  for(int j=0;j<30;j++){
   int a=get(v,j),k=w[j];U bit=1u<<j;
   for(int side=0;side<2;side++){
    auto p=plan[k][side?k-a:a];can[side][j]=p.mask;flags[side][j]=p.flag;
    eq[side]|=U(p.even)<<j;test[side]|=U(p.test)<<j;
    force[side]|=mustSplit[k][side?k-a:a]<<j;
    if(p.flag)cross|=bit;
   }
  }
  if(canEmpty){EACH(j,test[0])if(!(can[0][j]&1)){canEmpty=false;break;}}
  // Handle the unique A=0 split separately. Restrict C directly by
  // other[k][t][0] and use any newly forced parity equations. No
  // same-site global ban on this path; C can also be empty.
  if(all&&canEmpty){
   if(profile){st.t0+=elapsed(t);t=Clock::now();}
   U savedEq=eq[1],savedTest=test[1],savedCross=cross;
   U save[30];all=false;
   EACH(j,cross){
    U m=save[j]=can[1][j];int a=get(v,j);
    U r=can[1][j]=other[w[j]][a][0];assert(r&&(r&m)==r);
    if(!(r&0xaaa))eq[1]|=1u<<j;
    test[1]|=1u<<j;
   }
   cross=0;
   children(1,y,max(x.sz,global_inj?y.sz-16:0),y.sz/2,right);st.right+=right.size();++st.left;
   if(profile){st.t2+=elapsed(t);t=Clock::now();}
   Split empty{Color{},x,0,0,incident(x.two),0};
   st.pairs+=right.size();for(auto &r:right)check4(empty,r,v);
   if(profile){st.t3+=elapsed(t);t=Clock::now();}
   cross=savedCross;eq[1]=savedEq;test[1]=savedTest;EACH(j,cross)can[1][j]=save[j];all=true;
   if(x.sz<2)return;
  }
  int floorC=max((x.sz+1)/2,global_inj?y.sz-16:0),ceilC=y.sz/2;
  int scoreX=x.sz-pc(eq[0]),scoreY=y.sz-pc(eq[1]);
  bool rev=!fixedOrder&&scoreY<scoreX;
  if(profile){st.t0+=elapsed(t);t=Clock::now();}
  if(!rev){
   children(0,x,max(int(all),x.sz-ceilC),x.sz/2,left);st.left+=left.size();
   if(profile){st.t1+=elapsed(t);t=Clock::now();}
   if(left.empty())return;
   int m=left.front().b.sz;for(auto &h:left)m=min(m,h.b.sz);
   children(1,y,max(m,floorC),ceilC,right);st.right+=right.size();
   if(profile){st.t2+=elapsed(t);t=Clock::now();}
   if(right.empty())return;
  }else{
   ++st.firstR;children(1,y,floorC,ceilC,right);st.right+=right.size();
   if(profile){st.t2+=elapsed(t);t=Clock::now();}
   if(right.empty())return;
   int m=0;for(auto &h:right)m=max(m,h.a.sz);
   children(0,x,max(int(all),x.sz-m),x.sz/2,left);st.left+=left.size();
   if(profile){st.t1+=elapsed(t);t=Clock::now();}
   if(left.empty())return;
  }
  ++st.both;join(v);if(profile)st.t3+=elapsed(t);
 }
 void run(Board b){
  N=33;D=b.d;Z=b.z;assert(setup()==b.mn);st={};
  for(auto &g:group)if(g(D)==D&&g(Z)==Z)stab.push_back(g);
  if(audit){assert(stab.size()==1&&b.id==5601&&nshards==1&&!countOnly);waveMust=0;}
  auto basis=kernel();assert(int(basis.size())==b.dim);U odd=0;
  for(U i=0;i<(1u<<b.dim);i++){
   if(i)odd^=basis[low(i)];if(nshards>1&&i%nshards!=shard)continue;
   int k=pc(odd);if(k>16)continue;
   bool rep=true;const Perm *tie[12000];int nTie=0;
   for(auto &g:stab){U h=g(odd);if(h<odd){rep=false;break;}if(h==odd)tie[nTie++]=&g;}
   if(!rep)continue;assert(nTie>=1);
   V o=pack(odd);U free=D&~odd;
   for(U t=free;;t=(t-1)&free){
    int n=k+2*pc(t);if(n<=16&&n>=int(global_inj)){
     bool keep=true;if(nTie>1)for(int j=0;j<nTie;j++)if((*tie[j])(t)<t){keep=false;break;}
     if(keep){++st.X;if(!countOnly){V v=o+2*pack(t);bool ok=true;
      // init proves every sum except odd-on-full allowed, both halves.
      EACH(j,F)if(!allow[8][get(v,j)]||!allow[8][8-get(v,j)]){ok=false;break;}
      if(ok){if(profile){auto u=Clock::now();auto r=st.right,c=st.checks;half({odd,t,n},v);bySize[n]+=elapsed(u);sizes[n]++;rc[n]+=st.right-r;jc[n]+=st.checks-c;}
       else half({odd,t,n},v);}
     }}
    }
    if(!t)break;
   }
  }
 }
};
void control(const char *name,const char *out,int n){
 output=out;N=n;D=0;U used=0;fill_n(goal,4,Color{});
 FILE *f=fopen(name,"r");assert(f);
 for(int i=0;i<N;i++){
  int x,y;assert(fscanf(f,i?",[%d,%d]":"[[%d,%d]",&x,&y)==2);
  U p=1u<<(5*(x%5)+y%5);assert(!(p&D));D|=used&p;used|=p;
  Color &a=goal[(x&1)+2*(y&1)];a.two|=p&a.odd;a.odd^=p;a.sz++;
 }
 fclose(f);Z=ALL^used;setup();st={};
 sort(goal,goal+4,[](Color a,Color b){return key(a)<key(b);});
 auto a=goal[0],b=goal[1];Color x{a.odd^b.odd,a.two|b.two|(a.odd&b.odd),a.sz+b.sz};
 Search s;s.half(x,counts(x));assert(st.exact==1&&st.hits==1);
 printf("pass %s N%d tries %lld mod4 %lld nodes %lld\n",out,n,st.tries,st.passed,st.nodes);output=nullptr;
}
void controls(){
 control("../../witnesses/torus_no3collinear_n40_free_32.json","free.json",32);
 control("../../witnesses/torus_no3collinear_n40_structured_32.json","structured.json",32);
 control("collision-input.json","collision.json",5);control("empty-input.json","empty.json",2);
}
int main(int argc,char **argv){
 alarm(600);assert(argc>1);init();prepare();validatePacked();load();int i=1;
 while(i<argc&&argv[i][0]=='-'){
  string op=argv[i++];
  if(op=="--shard"){assert(i<argc);char c;assert(sscanf(argv[i++],"%d/%d%c",&shard,&nshards,&c)==2&&shard>=0&&shard<nshards);}
  else if(op=="--count")countOnly=true;else if(op=="--flat")flat=true;else if(op=="--left")fixedOrder=true;
  else if(op=="--profile")profile=true;else if(op=="--audit")audit=true;
  else if(op=="--control"){controls();return 0;}else abort();
 }
 assert(i<argc);
 printf("id\tD\tZ\tz\tmin_w\tdim\tstab\tshard\tX\tvalid\tleft\tright\tfirstR\tboth\tpairs\tcheck4\tBlockSearch\tpassD\tpassC\tpassB\tpassA\tExact\ttries\tmod4\tnodes\tlifts\tseconds\tplan_s\tleft_s\tright_s\tjoin_s\texact_s\tmode\n");
 for(;i<argc;i++){
  int id=stoi(argv[i]);assert(id>0&&id<boards.size());Board b=boards[id];
  auto t=Clock::now();Search s;s.run(b);double tm=elapsed(t);assert(st.pass[3]==st.exact&&!st.hits);
  if(profile)for(int n=0;n<=16;n++)fprintf(stderr,"size %d %d %lld %lld %lld %.6f\n",id,n,s.sizes[n],s.rc[n],s.jc[n],s.bySize[n]);
  if(audit){fprintf(stderr,"Audit profile+must %lld D %lld C %lld exact %lld tries %lld nodes %lld\n",waveMust,st.pass[0],st.pass[1],st.exact,st.tries,st.nodes);assert(waveMust==162081&&st.pass[0]==9&&st.pass[1]==2&&st.exact==2&&st.tries==331776&&st.nodes==1392384);}
  printf("%d\t%x\t%x\t%d\t%d\t%d\t%zu\t%d/%d",id,D,Z,b.zeros,b.mn,b.dim,s.stab.size(),shard,nshards);
  for(LL v:{st.X,st.valid,st.left,st.right,st.firstR,st.both,st.pairs,st.checks,st.blocks,st.pass[0],st.pass[1],st.pass[2],st.pass[3],st.exact,st.tries,st.passed,st.nodes,st.hits})printf("\t%lld",v);
  printf("\t%.9f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%s\n",tm,st.t0,st.t1,st.t2,st.t3,st.t4,countOnly?"count":nshards==1?"full":"shard");fflush(stdout);
 }
}
