// Full enumeration without any edge-orbit reduction, using exact.c adjacency setup.
#define main oldmain
#include "exact.c"
#undef main
int main(void){int x[7];gen(0,x,0);assert(a==E&&b==N&&num==5040);
for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(__builtin_popcount(mask[i]^mask[j])>=11){A[i][j/64]|=B(j);if(i<j&&j<E)T[i][j/64]|=B(j);}
U c[L]={},h[W]={};for(int i=0;i<E;i++)c[i/64]|=B(i);for(int j=0;j<N;j++)h[j/64]|=B(j);grow(1,c,h);for(int d=1;d<=8;d++)printf("depth %d %llu\n",d,count[d]);assert(count[8]==0);puts("finished");}
