// Trusted replay target: every branch must be justified by legal local arguments.
// Use the files' physical order. Incidence positions need no relation to q mod 8.
#include <fstream>
#include <sstream>
#include <string>
using namespace std;
namespace Replay{
constexpr int V=2304,C=864;
using Rows = array<int,8>;
using On = array<int,3>;
Rows check[C],boundary[C];
On touch[V],at[V];
void load(istream&in,Rows *h,On *hits){
    int deg[V]{};
    for(int i=0;i<C;i++)for(int &v:h[i]){
        if(!(in>>v)||v<0||v>=V||deg[v]==3)abort();
        hits[v][deg[v]++]=i;
    }
    for(int q=0;q<V;q++)if(deg[q]!=3)abort();
}
struct Verify {
    Work guide{};
    int girth,dist=0,oddCount=0;
    unsigned char used[V]{},excluded[V]{},degree[C]{},score[C]{};
    unsigned marked[V]{};
    U visits=0,obligations=0,omissions=0;
    // Can a path of at most height chosen sites connect rows a and b?
    bool reaches(int a,int b,int height,int prev)const{
        if(a==b)return true;
        if(!degree[a]||height==0)return false;
        for(int v:check[a])if(used[v]&&v!=prev){
            for(int r:touch[v])if(r!=a&&reaches(r,b,height-1,v))return true;
        }
        return false;
    }
    bool heavy(int v)const{
        for(int r:at[v])if(score[r]+1+(v%8==0)>4)return true;
        return false;
    }
    bool impossible(int v)const{
        if(excluded[v]||used[v]||heavy(v))return true;
        auto &h=touch[v];
        if(girth>=6)for(int r:h)if(degree[r]>=2)return true;
        if(girth>=5)for(int i=0;i<3;i++)if(degree[h[i]])
          for(int j=i+1;j<3;j++)if(degree[h[j]]&&reaches(h[i],h[j],girth-2,-1))return true;
        return false;
    }
    void move(int v,int step){
        if((step==1)==bool(used[v]))abort();
        used[v]=(step==1);
        dist+=step;
        for(int r:touch[v]){
            oddCount+=(degree[r]%2)?-1:1;
            degree[r]+=step;
        }
        for(int r:at[v])score[r]+=step*(1+(v%8==0));
        guide.set(v,step==1);
    }

    // Compute the binary XOR of all raw rows in each cut. A bit in
    // marked[v] means v belongs to that exact cut, not a bounding mask.
    void verifyCuts(){
        fill_n(marked,V,0u);
        int need[25600],num=0;
        int h=guide.number;
        if(h<0||h>27)abort();
        obligations+=h;
        for(int i=0;i<h;i++){
            unsigned bit=1u<<i;
            int parity=0;
            for(int j=guide.offset[i];j<guide.offset[i+1];j++){
                int r=guide.rowids[j];
                if(r<0||r>=C)abort();
                parity^=degree[r]&1;
                for(int v:check[r]){
                    if(marked[v]&&(marked[v]&bit)==0)need[num++]=v;
                    marked[v]^=bit;
                }
            }
            if(!parity)abort();
        }
        for(int j=0;j<num;j++){
            int v=need[j];
            if(popcount(marked[v])>1&&!impossible(v))abort();
        }
    }
    // After q, the odd cuts missing q remain odd. Add even rows hit
    // by q only when all their other possible columns avoid those cuts.
    bool tooMany(int q,int remain){
        unsigned keep=~marked[q];
        int lb=guide.number-popcount(marked[q]);
        for(int r:touch[q])if(degree[r]%2==0){
            bool ok=true;
            for(int u:check[r])if(u!=q&&(marked[u]&keep)&&!impossible(u)){
                ok=false;break;
            }
            lb+=ok;
        }
        return lb>remain-1;
    }

    void visit(){
        ++visits;
        const int left=26-dist;
        // A closure would require separate treatment. The logs have none.
        if(!oddCount||left<0)abort();
        if(oddCount>3*left)return;
        guide.number=guide.nextid=0;guide.basepoint=-1;
        int offered[8],h=guide.branch(offered);
        if(h<0||h>8)abort();
        verifyCuts();
        if(guide.number>left){
            if(h!=0)abort();
            return;
        }
        int r=guide.basepoint;
        if(r<0||r>=C||degree[r]%2==0)abort();
        for(int v:check[r]){
            if(find(offered,offered+h,v)!=offered+h)continue;
            ++omissions;
            if(!impossible(v)&&!tooMany(v,left))abort();
        }
        for(int i=0;i<h;i++){
            int q=offered[i];
            if(q<0||q>=V||excluded[q]||used[q])abort();
            if(find(check[r].begin(),check[r].end(),q)==check[r].end())abort();
            move(q,1);
            visit();
            move(q,-1);
            excluded[q]=1;guide.blocked[q]=1;
        }
        for(int i=0;i<h;i++){
            excluded[offered[i]]=0;guide.blocked[offered[i]]=0;
        }
    }
    void root(const Seed& s){
        guide.girth=girth=s.size;
        guide.pairs=girth>=6;
        for(int i=0;i<girth;i++){
            if(heavy(s.v[i]))return;
            move(s.v[i],1);
        }
        visit();
    }
};
struct Job { Seed s; U expected; };
int exec(int argc,char **argv){
    if(argc!=5)return 1;
    int power=atoi(argv[3]),stride=atoi(argv[4]);
    if(power<1||power>5||stride<1)abort();
    ifstream input(argv[1]);
    int p,k;
    if(!(input>>p>>k)||p!=288||k!=2)abort();
    load(input,check,touch);load(input,boundary,at);
    if(!freopen(argv[1],"r",stdin))abort();
    init();W=26;mode=power;
    vector<Job> jobs;
    ifstream log(argv[2]);
    string row;
    while(getline(log,row)){
        if(!row.starts_with("job "))continue;
        istringstream line(row.substr(4));
        Job j{};int id;U leaf,closed;
        if(!(line>>j.s.size>>id>>j.expected>>leaf>>closed)||
            j.s.size<4||j.s.size>7||closed!=0)abort();
        for(int i=0;i<j.s.size;i++)if(!(line>>j.s.v[i])||j.s.v[i]<0||j.s.v[i]>=V)abort();
        jobs.push_back(j);
    }
    if(jobs.size()!=57755)abort();
    U nodes=0,ineq=0,drops=0,total=0;
    double t=omp_get_wtime();
    #pragma omp parallel for schedule(dynamic,1) reduction(+:nodes,ineq,drops,total)
    for(int i=0;i<int(jobs.size());i+=stride){
        Verify a{};
        a.root(jobs[i].s);
        if(a.visits!=jobs[i].expected)abort();
        nodes+=a.visits;ineq+=a.obligations;drops+=a.omissions;total++;
    }
    printf("stride %d roots %llu nodes %llu cuts %llu omissions %llu\n",stride,total,nodes,ineq,drops);
    fprintf(stderr,"seconds %.3f\n",omp_get_wtime()-t);
    return 0;
}
}
int main(int argc,char**argv){return Replay::exec(argc,argv);}
