// Independent enumeration via the two halves of a cycle, X or Z check list on stdin.
// Enumerate induced half paths in the clique expansion; join by endpoint.
#include <array>
#include <algorithm>
#include <cstdio>
#include <vector>
#include <set>
#include <cstdlib>
using namespace std;
constexpr int M=2304;
using Polygon=array<int,7>;
using Path=array<int,5>;
vector<int> neighbor[M];
bool edge[M][M];
vector<Path> paths[5][M];
void make(Path &p,int l){
    if(l>=2)paths[l][p[l]].push_back(p);
    if(l==4)return;
    for(int q:neighbor[p[l]]){
        if(find(p.begin(),p.begin()+l+1,q)!=p.begin()+l+1)continue;
        // A chord already here cannot be part of a shortest polygon.
        bool hit=false;
        for(int i=0;i<l;i++)if(edge[p[i]][q])hit=true;
        if(!hit){
           p[l+1]=q;
           make(p,l+1);
        }
    }
}
set<Polygon> ledger[8];
void order(Polygon& p,int g){
   if(g<4||g>7)abort();
   for(int i=1;i<g;i++)for(int j=i;j>0&&p[j]<p[j-1];j--)swap(p[j],p[j-1]);
}
void consider(const Path& a,const Path& b,int h,int k){
    int g=h+k;
    if(h==k&&a[1]>=b[1])return;
    for(int i=1;i<h;i++)for(int j=1;j<k;j++)
        if(a[i]==b[j]||edge[a[i]][b[j]])return;
    Polygon p{};
    for(int i=0;i<=h;i++)p[i]=a[i];
    for(int j=1;j<k;j++)p[g-j]=b[j];
    Polygon sorted=p;
    order(sorted,g);
    // Normalize an unordered physical support and choose its smallest translate.
    // At a minimizing shift one of its elements must be below 16.
    for(int i=0;i<g;i++){
       Polygon t{};
       int delta=16*(p[i]/16);
       for(int j=0;j<g;j++)t[j]=(p[j]+M-delta)%M;
       order(t,g);
       if(t<sorted)sorted=t;
    }
    ledger[g].insert(sorted);
}
int main(){
 int size,step;
 if(scanf("%d%d",&size,&step)!=2||size!=288||step!=2)abort();
 for(int r=0;r<864;r++){
   int h[8];
   for(int &v:h)if(scanf("%d",&v)!=1||v<0||v>=M)abort();
   for(int v:h)for(int w:h)if(v!=w){
       if(edge[v][w])abort();
       edge[v][w]=true;neighbor[v].push_back(w);
   }
 }
 for(auto &v:neighbor)if(v.size()!=21)abort();
 for(int i=0;i<16;i++){
   for(auto& a:paths)for(auto& b:a)b.clear();
   Path a{};a[0]=i;make(a,0);
   for(int g=4;g<=7;g++){
      int h=g/2,k=g-h;
      for(int j=0;j<M;j++)for(auto& x:paths[h][j])for(auto& y:paths[k][j])
          consider(x,y,h,k);
   }
 }
 for(int g=4;g<=7;g++){
    fprintf(stderr,"g %d %zu\n",g,ledger[g].size());
    for(auto &a:ledger[g]){
        printf("%d",g);for(int i=0;i<g;i++)printf(" %d",a[i]);puts("");
    }
 }
}
