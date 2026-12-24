// Enumerate induced alternating matrices by carrying a Schur complement.
// Input: vertex count followed by decimal bit rows. Low bit = vertex 0.
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
using Word = uint32_t;
using Matrix = std::array<Word, 30>;
std::array<uint64_t,31> counts{};
std::array<Word,31> first{};
int n;

void visit(const Matrix &a, int i, Word active, Word mask) {
    if(i==n) {
        int c=std::popcount(active);
        if(c%2==0 && counts[c]++==0) first[c]=mask;
        return;
    }
    visit(a,i+1,active,mask);
    Word bit=Word(1)<<i;
    Word edges=active & a[i];
    if(!edges) {
        visit(a,i+1,active|bit,mask|bit);
        return;
    }
    int j=std::countr_zero(edges);
    Word pivot=Word(1)<<j;
    Matrix b=a;
    // Update all rows, including active vertices used by later pivots. XOR the rank-two correction.
    for(int k=0;k<n;++k) {
        if(a[k]&bit) b[k]^=a[j];
        if(a[k]&pivot) b[k]^=a[i];
    }
    visit(b,i+1,active^pivot,mask|bit);
}
int main() {
    if(!(std::cin>>n) || n<1 || n>30) return 1;
    Matrix a{};
    for(int i=0;i<n;++i) {
        if(!(std::cin>>a[i]) || a[i]>>n || (a[i]>>i&1)) return 1;
        for(int j=0;j<i;++j) if((a[i]>>j&1)!=(a[j]>>i&1)) return 1;
    }
    visit(a,0,0,0);
    for(int i=0;i<=n;++i) if(counts[i])
        std::cout << i << " " << counts[i] << " " << first[i] << "\n";
}
