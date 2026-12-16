// Bounded search of a 3-by-8 affine lift. Input: partition rows then stabilizers.
#include <algorithm>
#include <atomic>
#include <array>
#include <bit>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <cstdint>
#include <omp.h>
using namespace std;
using U=unsigned long long;
constexpr int N=2304,R=864,K=32;
int n,m,W,period;
struct Trio{int a[3];};
Trio checks[N],stabs[N];
int nb[R][8],stab[R][8];
struct Word{U d[36]{};};
Word span[N];
int reduce(Word& v,bool ins=false){
 for(int b=0;b<36;b++)while(v.d[b]){
    int q=64*b+countr_zero(v.d[b]);
    if(!span[q].d[b]){
       if(ins)span[q]=v;
       return 1;
    }
    for(int i=b;i<36;i++)v.d[i]^=span[q].d[i];
 }
 return 0;
}
void table(int (*h)[8],Trio* col){
 int count[N]{};
 for(int r=0;r<m;r++){
  bool seen[8]{};
  for(int j=0;j<8;j++){
    int v;
    if(scanf("%d",&v)!=1||v<0||v>=n||count[v]!=r/(m/3)||seen[v%8])abort();
    col[v].a[count[v]++]=r;seen[v%8]=true;
    h[r][v%8]=v;
  }
 }
 for(int i=0;i<n;i++)if(count[i]!=3)abort();
}
void init(){
 int p;
 if(scanf("%d%d",&p,&period)!=2||p>288||p<4)abort();
 n=p*8;m=p*3;
 table(nb,checks);table(stab,stabs);
 int rk=0;
 for(int i=0;i<m;i++){
    Word v;
    for(int q:stab[i])v.d[q/64]|=1ULL<<(q%64);
    rk+=reduce(v,true);
 }
 printf("p %d shift %d stab rank %d\n",p,period,rk);
}

using I=unsigned;
struct Seed{
   int size=0,v[9]{};
};
vector<Seed> seeds[9];
int lo,hi;
bool near(int x,int y){
 const auto& a=checks[x].a;const auto& b=checks[y].a;
 return a[0]==b[0]||a[1]==b[1]||a[2]==b[2];
}
bool standard(Seed a){
 for(int i=0;i<a.size;i++)if(a.v[i]%(8*period)==a.v[0]){
    for(int j:{1,-1}){
       for(int k=1;k<a.size;k++){
          int v=(a.v[(i+j*k+a.size)%a.size]-a.v[i]+a.v[0]+n)%n;
          if(v<a.v[k])return false;
          if(v>a.v[k])break;
       }
    }
 }
 return true;
}
int dist0[N];
void paths(Seed &p,int prev){
 int l=p.size;
 if(l>=3&&near(p.v[0],p.v[l-1])){
    if(l>=lo&&l<=hi&&standard(p))seeds[l].push_back(p);
    return;
 }
 if(l>=hi||dist0[p.v[l-1]]>hi+1-l)return;
 for(int r:checks[p.v[l-1]].a)if(r!=prev)for(int w:nb[r]){
    if(w%(8*period)<p.v[0]||w==p.v[l-1]||w==p.v[0])continue;
    if(l>=2&&near(w,p.v[0])){
       if(l==2){
          // Distinct previous row + no Tanner 4/6-cycles makes this impossible here.
          continue;
       }
       bool chord=false;
       for(int j=1;j<l-1;j++)chord|=near(w,p.v[j]);
       if(chord)continue;
    }else{
       if(dist0[w]>hi-l)continue;
       bool chord=false;
       for(int j=1;j<l-1;j++)chord|=near(w,p.v[j]);
       if(chord)continue;
    }
    p.v[p.size++]=w;
    paths(p,r);
    --p.size;
 }
}
void generate(){
 for(int s=0;s<8*period;s++){
    fill_n(dist0,n,100);dist0[s]=0;
    vector<int> q={s};
    for(size_t i=0;i<q.size();i++){
        int x=q[i];
        for(int r:checks[x].a)for(int v:nb[r])if(dist0[v]==100){
            dist0[v]=dist0[x]+1;q.push_back(v);
        }
    }
    Seed a{};a.size=1;a.v[0]=s;paths(a,-1);
 }
 for(int g=lo;g<=hi;g++)printf("polygons %d %zu\n",g,seeds[g].size());
}

atomic<bool> found{false};
int mode;
struct Counts{
 U entered=0,cut=0,closed=0;
};
struct Work{
 int girth;
 bool pairs;
 I members[R]{},adj[32]{};
 unsigned char blocked[N]{},occup[R]{},alloc[R]{};
 int odd[R],pos[R],len=0;
 int path[32],depth=0;
 Counts cnt;
 void toggle(int r){
    if(popcount(members[r])&1){
       odd[pos[r]]=odd[--len];pos[odd[len]]=pos[r];
    }else{
       pos[r]=len;odd[len++]=r;
    }
 }
 void set(int v,bool include){
    int i=include?depth++:--depth;
    I bit=1u<<i;
    if(include){
       path[i]=v;
       adj[i]=0;
       for(int r:checks[v].a)adj[i]|=members[r];
    }
    for(I z=adj[i];z;z&=z-1)adj[countr_zero(z)]^=bit;
    for(int r:checks[v].a){toggle(r);members[r]^=bit;}
    for(int r:stabs[v].a)occup[r]+=(include?1:-1)*(v%8?1:2);
    blocked[v]^=1;
 }
 bool dominated(int v)const{
    int cap=(v%8?4:3);
    auto& s=stabs[v].a;
    return occup[s[0]]>=cap||occup[s[1]]>=cap||occup[s[2]]>=cap;
 }
 I spread(I z)const{
    I ans=z;
    while(z){ans|=adj[countr_zero(z)];z&=z-1;}
    return ans;
 }
 bool inadmissible(int v)const{
   if(blocked[v]||dominated(v))return true;
   if(girth<=4)return false;
   I parts[3];int k=0;
   for(int r:checks[v].a)if(I mask=members[r]){
      if(pairs&&(mask&(mask-1)))return true;
      parts[k++]=mask;
   }
   for(int a=0;a+1<k;a++){
      I x=parts[a];
      for(int b=a+1;b<k;b++){
         I u=spread(x),t=spread(parts[b]);
         if(girth>=6)u=spread(u);
         if(girth>=7)t=spread(t);
         if(u&t)return true;
      }
   }
   return false;
 }

 unsigned char filtered[R]{};
 unsigned int ver[R]{},clock=0;
 unsigned live(int r){
   if(ver[r]!=clock){
       unsigned f=0;
       for(int v:nb[r])if(!inadmissible(v))f|=1u<<(v%8);
       filtered[r]=f;ver[r]=clock;
   }
   return filtered[r];
 }
 void reserve(int r){
    for(I mask=live(r)&~alloc[r];mask;mask&=mask-1){
       int j=countr_zero(mask),v=nb[r][j];
       for(int t:checks[v].a)alloc[t]|=1u<<j;
    }
 }
 bool even(int r){return !(popcount(members[r])&1);}
 int patch[100],size;
 bool build(int r,int use,int left){
    if(size>=98)return false;
    patch[size++]=r;
    for(I z=alloc[r]&~use;z;z&=z-1){
       int col=countr_zero(z),q=nb[r][col];
       I bit=1u<<col;
       int child=-1;
       for(int a:checks[q].a)if(a!=r&&even(a)&&(alloc[a]&~bit)==0){
          child=a;break;
       }
       if(child>=0){
          if(size>=98)return false;
          patch[size++]=child;continue;
       }
       if(left<2)return false;
       int p=size;
       bool ok=false;
       for(int a:checks[q].a)if(a!=r&&even(a)){
           size=p;
           if(build(a,bit,left-1)){ok=true;break;}
       }
       if(!ok)return false;
    }
    return true;
 }
 int expand(int pivot,int used,int left,int *out){
   int num=0;
   for(I x=live(pivot);x;x&=x-1){
      int j=countr_zero(x),v=nb[pivot][j];
      I mask=1u<<j;
      int extra=0;bool in=false;
      for(int t:checks[v].a){
         if(alloc[t]&mask)in=true;
         if(even(t)&&!(alloc[t]&~mask))extra++;
      }
      if(used+extra-int(in)<left)out[num++]=v;
   }
   return num;
 }
 int branch(int *out){
    int b=W-depth;
    if(len>3*b||!b)return 0;
    if(!++clock)abort();
    fill_n(alloc,m,0);
    int lb=0,score=1000,choose=-1;
    for(int i=0;i<len;i++){
       int r=odd[i];
       I mask=live(r);if(!mask)return 0;
       int value=popcount(mask)*8;
       if(value<score){
          for(I z=mask;z;z&=z-1){
             int q=nb[r][countr_zero(z)];
             for(int t:checks[q].a)if(r!=t&&!even(t))value++;
          }
          if(value<score){score=value;choose=r;}
       }
       if(!alloc[r]){
         if(++lb>b)return 0;
         reserve(r);
       }
    }
    for(int d=1;d<=mode;d++)for(int i=0;i<len;i++){
       size=0;
       if(build(odd[i],0,d)){
           if(++lb>b)return 0;
           for(int j=0;j<size;j++)reserve(patch[j]);
       }
    }
    return expand(choose,lb,b,out);
 }

 void dfs(){
    cnt.entered++;
    if(!len){
       cnt.closed++;
       Word w;
       for(int i=0;i<depth;i++)w.d[path[i]/64]|=1ULL<<(path[i]%64);
       if(reduce(w)&&!found.exchange(true)){
          printf("logical %d:",depth);
          for(int i=0;i<depth;i++)printf(" %d",path[i]);
          puts("");fflush(stdout);
       }
       return;
    }
    int out[8];
    int k=branch(out);
    if(!k){cnt.cut++;return;}
    for(int i=0;i<k;i++){
       int v=out[i];set(v,true);
       if(!found.load(memory_order_relaxed))dfs();
       set(v,false);blocked[v]=1;
    }
    for(int i=0;i<k;i++)blocked[out[i]]=0;
 }
 void search(Seed p){
    girth=p.size;pairs=(girth==6&&W<28)||(girth==7&&W<39);
    for(int i=0;i<girth;i++){
       if(dominated(p.v[i]))return;
       set(p.v[i],true);
    }
    dfs();
 }
};
int main(int argc,char**argv){
 if(argc!=3)return 1;
 W=atoi(argv[1]);mode=atoi(argv[2]);lo=4;hi=7;
 if(W<8||W>28||W%2||mode<0||mode>5)return 1;
 init();
 if(n!=2304||period!=2)abort();
 generate();fflush(stdout);
 U calls=0;
 for(int g=lo;g<=hi;g++){
    double st=omp_get_wtime();
    int end=int(seeds[g].size());
    vector<Counts> records(end);
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<end;i++)if(!found.load()){
        Work w{};
        w.search(seeds[g][i]);
        records[i]=w.cnt;
    }
    if(found)return 2;
    U nodes=0,cuts=0,closed=0;
    for(int i=0;i<end;i++){
       Counts a=records[i];
       nodes+=a.entered;cuts+=a.cut;closed+=a.closed;
       printf("job %d %d %llu %llu %llu",g,i,a.entered,a.cut,a.closed);
       for(int j=0;j<g;j++)printf(" %d",seeds[g][i].v[j]);
       puts("");
    }
    printf("done %d %llu %llu %llu\n",g,nodes,cuts,closed);fflush(stdout);
    fprintf(stderr,"g %d elapsed %.3f\n",g,omp_get_wtime()-st);
    calls+=nodes;
 }
 printf("excluded through %d cuts %d calls %llu\n",W,mode,calls);
}
