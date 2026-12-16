// Replace main in exhaust.cpp. Must recover the given 28-set, not just its syndrome.
int main(){
    init();W=28;
    int hint[28];
    for(int &v:hint)if(scanf("%d",&v)!=1||v<0||v>=2304)abort();
    for(int rot=0;rot<144;rot++)for(int k:{3,4,5}){
        mode=k;
        Work w{};w.girth=4;w.pairs=false;
        bool target[2304]{};
        for(int v:hint)target[(v+16*rot)%2304]=true;
        for(int i=0;i<4;i++)w.set((hint[i]+16*rot)%2304,true);
        while(w.depth<28){
            if(!w.len)abort();
            int a[8],n=w.branch(a);
            int i=0;
            for(;i<n&&!target[a[i]];i++)w.blocked[a[i]]=1;
            if(i==n)abort();
            w.set(a[i],true);
        }
        if(w.len)abort();
        Word v;
        for(int i=0;i<28;i++){
            int q=w.path[i];
            if(!target[q])abort();
            target[q]=false;v.d[q/64]^=1ULL<<(q%64);
        }
        if(!reduce(v))abort();
    }
    puts("144 shifts x 3 packing depths: weight-28 recovery OK");
}
