// Independent exhaustive checker for PG(5,4). No input files or libraries.
// clang -O3 -march=native audit.c -o audit; ./audit; ./audit control
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <assert.h>
#ifdef NDEBUG
#error Keep assertions enabled
#endif

// A vector is a pair of six-bit strings; alpha^2 = alpha + 1.
static int times(int t, int v) {
    int lo=v&63, hi=v>>6;
    int alpha=hi | ((lo^hi)<<6);
    return ((t&1)?v:0) ^ ((t&2)?alpha:0);
}
static int affine(int i) { return (i&15) | ((i>>4)<<6); }
static int index4(int v) { return (v&15) | ((v>>6)<<4); }
static const int frame[]={1,2,4,8,15};
static int dir[5];
static int X[24], nx;
// Cache all vectors representable on <=2 selected positions. The zero
// vector is permanent. For a valid prefix, every representation is unique.
static unsigned char used[4096];
static int trail[4096], nt, checkpoint[24];
static void record(int v) {
    assert(!used[v]);
    used[v]=1;
    trail[nt++]=v;
}
static void add(int v) {
    checkpoint[nx]=nt;
    for(int s=1;s<4;++s) {
        int w=times(s,v);
        record(w);
        for(int j=0;j<nx;++j)
            for(int t=1;t<4;++t) record(w^times(t,X[j]));
    }
    X[nx++]=v;
}
static void remove_last(void) {
    int stop=checkpoint[--nx];
    while(nt>stop) used[trail[--nt]]=0;
}
// x and y are jointly admissible if both individually admissible and
// no dependency uses both and at most two members of the old prefix.
static inline int together(int x,int y) {
    return !(used[x^y] | used[x^times(2,y)] | used[x^times(3,y)]);
}
static int allowed(int v) {
    if(used[v]) return 0;
    for(int j=0;j<nx;++j) if(!together(v,X[j])) return 0;
    return 1;
}

// Catalog all subsets through the origin. Do not prune noncanonical
// prefixes. Also test size seven, independently of any published bound.
typedef struct { int v[7]; } Cell;
static Cell first[8][128], second[8][16000];
static int na[8], nb[8], rooted[8], translations[8];
static int images[360][256], nimages;
static void permutations(int *p,int d,int mask) {
    if(d<4) {
        for(int i=0;i<5;i++) if(!(mask&(1<<i))) {
            p[d]=frame[i]; permutations(p,d+1,mask|(1<<i));
        }
        return;
    }
    for(int s=1;s<=3;s++) {
        for(int i=0;i<256;i++) {
            int v=0;
            for(int j=0;j<4;j++) v ^= times(((i>>j)&1)+2*((i>>(4+j))&1),p[j]);
            images[nimages][i]=index4(times(s,v));
        }
        nimages++;
    }
}
// Compare an image with the current set by the least member of the
// symmetric difference. Every possible origin and linear part is tested.
static int least(Cell x,int k,int start,int end) {
    for(int g=start;g<end;g++) for(int j=0;j<k;j++) {
        int diff=256, sign=0;
        for(int i=0;i<k;i++) {
            int y=images[g][x.v[i]^x.v[j]], z=x.v[i];
            int old=0, fresh=0;
            for(int h=0;h<k;h++) {
                old |= (x.v[h]==y);
                fresh |= (images[g][x.v[h]^x.v[j]]==z);
            }
            if(!old && y<diff) { diff=y; sign=-1; }
            if(!fresh && z<diff) { diff=z; sign=1; }
        }
        if(sign<0) return 0;
    }
    return 1;
}
static void catalog(int k,int low) {
    ++rooted[k];
    if(k==7) { puts("unexpected cell size >= 7"); exit(2); }
    if(k>=3) {
        Cell x={{0}};
        for(int j=0;j<k;j++) x.v[j]=index4(X[5+j]^dir[0]);
        if(least(x,k,0,1)) {
            ++translations[k];
            if(least(x,k,1,3)) {
                assert(nb[k]<16000); second[k][nb[k]++]=x;
                if(least(x,k,3,360)) { assert(na[k]<128); first[k][na[k]++]=x; }
            }
        }
    }
    for(int i=low;i<256;i++) {
        int v=dir[0] | affine(i);
        if(allowed(v)) { add(v); catalog(k+1,i+1); remove_last(); }
    }
}

static long long calls[23], pairs, free_total;
static int goal, bound;
static void found(void) {
    printf("Reached %d:\n",nx);
    FILE *out=fopen(nx==21?"audit_control.json":"audit_hit.json","w");
    assert(out);
    fprintf(out,"{\"points\":[");
    for(int i=0;i<nx;i++) {
        fprintf(out,"%s[",i?",":"");
        for(int j=0;j<6;j++) fprintf(out,"%s%d",j?",":"",((X[i]>>j)&1)+2*((X[i]>>(j+6))&1));
        fprintf(out,"]");
    }
    fprintf(out,"]}\n"); fclose(out);
    exit(nx==21?0:1);
}
// Select a largest residual cell (each of the three is considered).
// Its size h is fixed; the other two are searched as ONE unordered pool,
// with no caps or requirements on their individual sizes.
static void extend(const int *list,int size,int head,int need) {
    ++calls[nx];
    if(nx==goal) found();
    int total=goal-nx;
    if(need==0) { list+=head; size-=head; head=0; }
    if(size<total || head<need || size-head<total-need) return;
    int tail[768];
    int last=need ? head-need : size-total;
    for(int i=0;i<=last;i++) {
        int x=list[i], len=0, split=0;
        if(need>1) for(int j=i+1;j<head;j++)
            if(together(x,list[j])) tail[len++]=list[j];
        split=len;
        if(need>1 && split<need-1) continue;
        for(int j=need?head:i+1;j<size;j++)
            if(together(x,list[j])) tail[len++]=list[j];
        if(len<total-1) continue;
        add(x);
        extend(tail,len,split,need?need-1:0);
        remove_last();
    }
}
static void finish_pair(void) {
    pairs++;
    int options[3][256], count[3]={0};
    for(int i=0;i<3;i++) for(int j=0;j<256;j++) {
        int v=dir[i+2] | affine(j);
        if(allowed(v)) options[i][count[i]++]=v;
    }
    free_total+=count[0]+count[1]+count[2];
    for(int i=0;i<3;i++) {
        int list[768], size=0;
        for(int j=0;j<3;j++) {
            int which=(i+j)%3;
            for(int k=0;k<count[which];k++) list[size++]=options[which][k];
        }
        for(int h=(goal-nx+2)/3;h<=bound;h++) extend(list,size,count[i],h);
    }
}
static int place(Cell c,int k,int axis) {
    for(int j=0;j<k;j++) {
        int v=dir[axis] | affine(c.v[j]);
        if(!allowed(v)) return 0;
        add(v);
    }
    return 1;
}
static void run(int a,int b) {
    memset(calls,0,sizeof(calls)); pairs=free_total=0; bound=b;
    for(int i=0;i<na[a];i++) {
        int placed=place(first[a][i],a,0); assert(placed);
        for(int j=0;j<nb[b];j++) {
            if(place(second[b][j],b,1)) finish_pair();
            while(nx>5+a) remove_last();
        }
        while(nx>5) remove_last();
    }
    printf("%d %d pairs=%lld free_sum=%lld visits",a,b,pairs,free_total);
    for(int i=5+a+b;i<=goal;i++) printf(" %d:%lld",i,calls[i]);
    puts(""); fflush(stdout);
}
int main(int argc,char **argv) {
    int p[4]; permutations(p,0,0); assert(nimages==360);
    dir[0]=16; dir[1]=32;
    for(int i=1;i<=3;i++) dir[i+1]=16^times(i,32);
    used[0]=1;
    for(int i=0;i<5;i++) add(frame[i]);
    for(int j=1;j<256;j++) assert(!allowed(affine(j)));
    add(dir[0]); catalog(1,1); remove_last();
    for(int k=3;k<=7;k++) printf("size=%d rooted=%d translated=%d scaled=%d frame=%d\n",k,rooted[k],translations[k],nb[k],na[k]);
    fflush(stdout);
    if(argc>1 && !strcmp(argv[1],"control")) { goal=21; run(4,4); return 3; }
    goal=22;
    for(int a=6;a>=4;a--) for(int b=a;b>=3;b--)
        if(a+4*b>=goal-5) run(a,b);
    puts("Exhausted all cases, zero completions.");
    return 0;
}
