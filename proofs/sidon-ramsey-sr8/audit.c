// Standalone exhaustive check of [1,83] into 8 Sidon sets. No input files.
// clang -std=c17 -O3 -march=native audit.c -o audit && ./audit 240
// ./audit 240 control  : [1,82] with two fixed 11s, recover six 10s.
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
#include <time.h>
#include <unistd.h>

typedef __uint128_t Mask;
typedef uint64_t Word;
#define ONE(x) (((Mask)1)<<(x))
#define N11 16000
#define N10 25000000
#define WIDTH ((N11+63)/64)
#define PREFIX 8192
#define PWORDS (PREFIX/64)
static const int coefficients[42]={
 -4719,-4453,-4206,-3982,-3709,-3291,-2950,-2670,-2400,-2124,
 -1789,-1614,-1381,-1176,-987,-723,-463,-195,133,364,
 594,800,963,1085,1259,1430,1592,1632,1728,1835,
 2012,2101,2355,2414,2561,2656,2703,2686,2794,2809,2871,2910};
static int weight[83], top[13], n=83;
static Mask big[N11],ten[N10],chosen[8];
static int value[N10],bigvalue[N11],nb,nt;
static Word edge[N11][WIDTH], avoid[83][PWORDS];
static unsigned long long sets[13],cliques[7],nodes[6][6],tests[6],splits;
static int best=100000;
static double secs(void){return (double)clock()/CLOCKS_PER_SEC;}
static int first(Mask m){return (Word)m ? __builtin_ctzll((Word)m) : 64+__builtin_ctzll((Word)(m>>64));}
static int mass(Mask m){int s=0;for(;m;m&=m-1)s+=weight[first(m)];return s;}
static Mask reflect(Mask m){Mask z=0;for(;m;m&=m-1)z|=ONE(n-1-first(m));return z;}

// Enumerate normalized rulers of minimum 0. When x is appended, the new
// positive differences are x-p over old points p, already distinct. They
// must avoid the previous difference set. No other pruning is needed.
static void rulers(int k,int last,Mask m,Mask mirror,Mask differences){
    if(k>=8){
        sets[k]+=n-last;
        if(k==12){fprintf(stderr,"12-set!\n");exit(2);}
        for(int off=0;off<n-last;off++){
            Mask b=m<<off;int w=mass(b);
            if(w>top[k])top[k]=w;
            if(k==10){assert(nt<N10);ten[nt++]=b;}
            if(k==11){assert(nb<N11);big[nb++]=b;}
        }
    }
    for(int x=last+1;x<n;x++){
        Mask added=mirror>>(82-x);
        if(!(added&differences))rulers(k+1,x,m|ONE(x),mirror|ONE(82-x),differences|added);
    }
}
static int bigger(const void *p,const void *q){Mask a=*(const Mask*)p,b=*(const Mask*)q;int d=mass(b)-mass(a);return d?d:(a>b)-(a<b);}
// Counting sort the tens by decreasing weight; the enumeration order
// resolves ties. Use 32-bit permutation cycles, not a second copy of ten.
static void order(void){
    static int begin[120001];int sum=0;
    for(int i=0;i<nt;i++)begin[60000-mass(ten[i])]++;
    for(int i=0;i<=120000;i++){int c=begin[i];begin[i]=sum;sum+=c;}
    for(int i=0;i<nt;i++)value[i]=begin[60000-mass(ten[i])]++;
    for(int i=0;i<nt;i++)while(value[i]!=i){
        int j=value[i];Mask tmp=ten[j];ten[j]=ten[i];ten[i]=tmp;
        value[i]=value[j];value[j]=j;
    }
    for(int i=0;i<nt;i++){value[i]=mass(ten[i]);assert(!i||value[i-1]>=value[i]);}
    qsort(big,nb,sizeof(Mask),bigger);
    for(int i=0;i<nb;i++)bigvalue[i]=mass(big[i]);
    for(int i=0;i<nb;i++)for(int j=i+1;j<nb;j++)if(!(big[i]&big[j]))edge[i][j/64]|=1ULL<<(j%64);
    for(int i=0;i<PREFIX;i++)for(int x=0;x<n;x++)if(!(ten[i]&ONE(x)))avoid[x][i/64]|=1ULL<<(i%64);
}
// Independent repeated-sums test. Includes doubles.
static int errors(Mask m){int seen[166]={0},e=0;for(;m;m&=m-1)for(Mask t=m;t;t&=t-1)e+=seen[first(m)+first(t)]++;return e;}
static void checkpoint(void){
    Mask u=0;int e=0;for(int j=0;j<8;j++){assert(!(u&chosen[j]));u|=chosen[j];e+=errors(chosen[j]);}
    assert(u==ONE(n)-1);if(e>=best)return;best=e;
    char filename[80];sprintf(filename,"audit_%d_%d.json",n,e);FILE *f=fopen(filename,"w");assert(f);
    fprintf(f,"{\"parts\":[");for(int j=0;j<8;j++){
        fprintf(f,"%s[",j?",":"");for(Mask t=chosen[j];t;t&=t-1)fprintf(f,"%s%d",t==chosen[j]?"":",",first(t)+1);fprintf(f,"]");
    }fprintf(f,"]}\n");assert(fclose(f)==0);printf("checkpoint %s\n",filename);
    if(!e){printf("COVER FOUND\n");exit(n==82?0:3);}
}
// For the profile with two nines, enumerate all ways of giving the
// lowest remaining point and 8 more to one nine. No symmetry assumption.
static void split(Mask a,Mask b,Mask undecided,int need){
    if(!need){splits++;chosen[6]=a;chosen[7]=b;if(!errors(a))checkpoint();return;}
    for(;undecided;undecided&=undecided-1){Mask t=undecided&-undecided;split(a|t,b^t,undecided^t,need-1);}
}
// After h elevens: r tens still to place, plus one final class of size
// last (or two nines, last=18). The final class is not looked up.
// The r tens are ordered by increasing index, hence decreasing weight.
// If v is the first one's weight, residual mass <= r*v + allowance.
static void complete(int h,int r,int last,Mask used,int residual,int start){
    nodes[h][r]++;
    if(!r){
        tests[h]++;Mask left=(ONE(n)-1)^used;
        if(last==18){Mask t=left&-left;split(t,left^t,left^t,8);}
        else {chosen[7]=left;checkpoint();}
        return;
    }
    // For last=10 the final ten is also <= v; its index can be left unchecked.
    int factor=r+(last==10), allowance=last==10?0:(last==18?2*top[9]:top[last]);
    int required=residual-allowance;
    if(start>=nt||factor*value[start]<required)return;
    int slot=(last==18?6:7)-r;
    // Intersect precomputed disjointness words for the heaviest rows.
    int i=start;
    for(;i<PREFIX;){
        if(factor*value[i]<required)return;
        int w=i/64;Word ok=~0ULL<<(i%64);
        for(Mask u=used;u&&ok;u&=u-1)ok&=avoid[first(u)][w];
        for(;ok;ok&=ok-1){int j=64*w+__builtin_ctzll(ok);
            if(factor*value[j]<required)return;
            chosen[slot]=ten[j];complete(h,r-1,last,used|ten[j],residual-value[j],j+1);
        }i=(w+1)*64;
    }
    for(;i<nt&&factor*value[i]>=required;i++)if(!(used&ten[i])){
        chosen[slot]=ten[i];complete(h,r-1,last,used|ten[i],residual-value[i],i+1);
    }
}
static void enumerate(int h,Mask used,int residual,const Word *candidates,int start){
    cliques[h]++;
    if(h==6){fprintf(stderr,"six disjoint 11-sets: extra profiles needed\n");exit(2);}
    // Reflection only canonicalizes the UNION, not any individual color.
    if(h>=3 && residual<=(h==3?5*top[10]:h==4?3*top[10]+top[9]:2*top[9]+top[10]) && used>=reflect(used)){
        if(h==3)complete(h,4,10,used,residual,0);
        if(h==4)complete(h,3,9,used,residual,0);
        if(h==5){complete(h,2,8,used,residual,0);complete(h,1,18,used,residual,0);}
    }
    Word next[WIDTH];
    for(int j=start;j<(nb+63)/64;j++)for(Word c=candidates[j];c;c&=c-1){
        int i=j*64+__builtin_ctzll(c);chosen[h]=big[i];
        for(int l=j;l<(nb+63)/64;l++)next[l]=candidates[l]&edge[i][l];
        enumerate(h+1,used|big[i],residual-bigvalue[i],next,j);
    }
}
int main(int argc,char **argv){
    if(argc<2||atoi(argv[1])<=0)return 2;alarm(atoi(argv[1]));setbuf(stdout,NULL);
    if(argc==3)n=82;
    for(int i=0;i<83;i++)weight[i]=coefficients[i<=41?i:82-i];
    for(int i=8;i<=12;i++)top[i]=-60000;
    assert(mass(ONE(83)-1)==0);
    rulers(1,0,1,ONE(82),0);
    for(int k=8;k<=12;k++)printf("size=%d count=%llu max=%d\n",k,sets[k],top[k]);
    assert(nt>PREFIX&&2*top[9]>=top[8]+top[10]);
    printf("generation cpu %.3f\n",secs());order();printf("ordering cpu %.3f\n",secs());
    if(n==82){
        int a[]={1,2,13,17,37,47,50,55,69,76,78};for(int i=0;i<11;i++)chosen[0]|=ONE(a[i]-1);
        chosen[1]=reflect(chosen[0]);Mask u=chosen[0]|chosen[1];complete(2,5,10,u,mass((ONE(n)-1)^u),0);
        fprintf(stderr,"positive control failed\n");return 2;
    }
    Word all[WIDTH]={0};for(int i=0;i<nb;i++)all[i/64]|=1ULL<<(i%64);
    enumerate(0,0,0,all,0);
    for(int i=1;i<=6;i++)printf("cliques[%d]=%llu\n",i,cliques[i]);
    for(int i=3;i<=5;i++){printf("h=%d nodes r=4..0:",i);for(int j=4;j>=0;j--)printf(" %llu",nodes[i][j]);printf(" final=%llu\n",tests[i]);}
    printf("splits=%llu; NO COVER; cpu %.3f\n",splits,secs());return 0;
}
