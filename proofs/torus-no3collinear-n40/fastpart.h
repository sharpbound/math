// If a half has both copies of a site on a line whose only way to
// put both into one child would force equal mod-4, the copies split.
// The check is derived from the entire target table. Never use it if
// even one class might be empty.
U mustSplit[9][9];
// Compact summary for check4, four hi and four lo bytes. Each <= 6*30.
struct Bound{B sums;U force;const Constraint *rule;};
Bound summary[9][7][7][7];
void prepare(){
 for(int k=0;k<=8;k++)for(int t=0;t<=k;t++){
  U possible=0;
  EACH(a,allow[k][t])EACH(c,other[k][t][a]){
   int b=t-a;auto &r=target[k][a][b][c];auto &s=summary[k][a][b][c];s.rule=&r;
   int v[]={int(a),b,int(c),int(k-t-c)};
   for(int i=0;i<4;i++){
    auto e=r.e[i];s.sums|=B(e.hi)<<(i*8)|B(e.lo)<<(32+i*8);
    if(v[i]==2&&e.lo==1)s.force|=1u<<i;
   }
   if(a>=2&&!(s.force&1))possible=1;
  }
  mustSplit[k][t]=(t>=2&&!possible);
 }
}
// A row contributes incidence bits plus bit 25 for the right-hand side.
// Forced singleton variables are eliminated before echelon reduction.
struct AffineSpace{
 U base[25],seed;int n;
 bool build(U sites,U equations,U forced){
  U rows[25]={};n=0;seed=forced;sites&=~forced;
  EACH(j,equations){
   U r=sites&L[j];U z=pc(forced&L[j])&1;
   while(r&&rows[low(r)]){U q=rows[low(r)];r^=q&ALL;z^=q>>25;}
   if(r)rows[low(r)]=r|(z<<25);else if(z)return false;
  }
  while(sites){int i=31-__builtin_clz(sites);U b=1u<<i;sites^=b;
   if(rows[i]){
    if((pc(rows[i]&seed)^(rows[i]>>25))&1)seed|=b;
    for(int h=0;h<n;h++)if(pc(rows[i]&base[h])&1)base[h]|=b;
   }else base[n++]=b;
  }
  return true;
 }
};
