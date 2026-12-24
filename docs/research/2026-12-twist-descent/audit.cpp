// Independent histogram via principal pivot and deletion.
// No state from the insertion algorithm. Memoize small labeled graphs.
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
using U=uint32_t;
using Mat=std::array<U,30>;
using Poly=std::array<uint64_t,31>;
std::unordered_map<uint64_t,Poly> memo;
Poly count(Mat a,int n){
    if(n==0) return {1};
    uint64_t key=n;
    if(n<=7){
        for(int i=0;i<n;i++) key=(key<<7)|a[i];
        key|=uint64_t(n)<<60;
        if(memo.count(key)) return memo.at(key);
    }
    int v=n-1;
    U s=a[v];
    for(int i=0;i<v;i++) a[i]&=(U(1)<<v)-1;
    Poly p=count(a,v);
    if(!s){
        for(int i=n;i>0;--i) p[i]+=p[i-1];
    }else{
        int b=0;
        while(!(s>>b&1)) b++;
        s^=U(1)<<b;
        U t=a[b];
        for(int i=0;i<v;i++){
            if(s>>i&1) a[i]^=t;
            if(t>>i&1) a[i]^=s;
            a[i]=(a[i]&~(U(1)<<b))|(((s>>i)&1)<<b);
        }
        a[b]=s;
        auto q=count(a,v);
        for(int i=0;i<=v;i++) p[i]+=q[i];
    }
    if(n<=7) memo[key]=p;
    return p;
}
int main(){
    Mat a{};
    int n;
    if(!(std::cin>>n)||n<1||n>30) return 1;
    for(int i=0;i<n;i++){
        if(!(std::cin>>a[i]) || a[i]>>n || (a[i]>>i&1)) return 1;
        for(int j=0;j<i;j++) if((a[i]>>j&1)!=(a[j]>>i&1)) return 1;
    }
    auto h=count(a,n);
    for(int i=0;i<=n;i+=2) if(h[i]) std::cout<<i<<" "<<h[i]<<"\n";
}
