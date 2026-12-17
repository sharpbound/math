#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <assert.h>
#include <time.h>
typedef uint64_t U;
#define B(x) (1ULL<<((x)&63))
#define N 2520
#define E 1114
#define W 40
#define L 18
int p[N+1][7],mask[N+1],a,b=E,all[5040][7],num;
U A[N][W],T[E][L];int sol[9];unsigned long long count[10];
int index7(int *x){int n=0;for(int i=0;i<7;i++){n*=7-i;for(int j=i+1;j<7;j++)n+=x[j]<x[i];}return n;}
void gen(int k,int *x,int m){if(k<7){for(int i=0;i<7;i++)if(!(m>>i&1)){x[k]=i;gen(k+1,x,m|1<<i);}return;}
 assert(index7(x)==num);memcpy(all[num++],x,28);int u=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(x[i]>x[j])u|=1<<(x[i]*(x[i]-1)/2+x[j]);int d=__builtin_popcount(u);if(d<11)return;int t=d%2?b++:a++;mask[t]=u;memcpy(p[t],x,28);}
int key[5040],edge[E][E];
int rel(int *x,int *y){int inv[7],z[7];for(int i=0;i<7;i++)inv[x[i]]=i;for(int i=0;i<7;i++)z[i]=inv[y[i]];return index7(z);}
void win(){FILE*f=fopen("best_witness.json","w");fprintf(f,"{\"n\":7,\"d\":11,\"permutations\":[[0,1,2,3,4,5,6]");for(int i=1;i<9;i++){fprintf(f,",[");for(int j=0;j<7;j++)fprintf(f,"%s%d",j?",":"",p[sol[i]][j]);fprintf(f,"]");}fprintf(f,"]}\n");fclose(f);puts("found");exit(0);}
void finish(int d,int *v,int n){count[d]++;for(int i=0;i<=n-(9-d);i++){int x=sol[d]=v[i];if(d==8)win();int r[N],k=0;for(int j=i+1;j<n;j++){int y=v[j];if(A[x][y/64]&B(y))r[k++]=y;}if(k>=8-d)finish(d+1,r,k);}}
void grow(int d,U *c,U *h){count[d]++;for(int i=0;i<L;i++)while(c[i]){int x=sol[d]=64*i+__builtin_ctzll(c[i]);c[i]&=c[i]-1;U f[L],g[W];if(d<4){U any=0;for(int j=0;j<L;j++)any|=(f[j]=c[j]&T[x][j]);if(!any)continue;for(int j=0;j<W;j++)g[j]=h[j]&A[x][j];grow(d+1,f,g);}else{int v[N],n=0;for(int j=0;j<W;j++){U t=h[j]&A[x][j];while(t){v[n++]=64*j+__builtin_ctzll(t);t&=t-1;}}if(n>=4)finish(5,v,n);else count[5]++;}}}
int main(int argc,char**argv){int x[7];gen(0,x,0);assert(a==E&&b==N&&num==5040);for(int i=0;i<num;i++){int r[7];for(int j=0;j<7;j++)r[j]=6-all[i][6-j];int t[]={i,index7(r),rel(r,all[0]),rel(all[i],all[0])};key[i]=i;for(int j=1;j<4;j++)if(t[j]<key[i])key[i]=t[j];}
for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(__builtin_popcount(mask[i]^mask[j])>=11){A[i][j/64]|=B(j);if(i<E&&j<E)edge[i][j]=key[rel(p[i],p[j])];}
int roots=0,part=atoi(argv[1]),parts=atoi(argv[2]);for(int i=0;i<E;i++){int t=index7(p[i]);if(key[t]!=t)continue;if(roots++%parts!=part)continue;U c[L]={};for(int j=0;j<E;j++)if(edge[i][j]>=t&&key[index7(p[j])]>=t)c[j/64]|=B(j);
for(int j=0;j<E;j++)if(c[j/64]&B(j)){memset(T[j],0,sizeof T[j]);for(int k=j+1;k<E;k++)if(edge[j][k]>=t)T[j][k/64]|=B(k);}sol[1]=i;grow(2,c,A[i]);if(count[2]%10==1){printf("%d %.3fs %llu %llu %llu %llu\n",i,clock()*1./CLOCKS_PER_SEC,count[2],count[3],count[4],count[5]);fflush(stdout);}}
printf("EXHAUSTED part %d/%d roots overall %d counts",part,parts,roots);for(int i=2;i<=8;i++)printf(" %llu",count[i]);puts("");return 0;}
