// C++17 replay on public UTC date prefixes. The input shape is checked before timing.
// Times exclude file parsing and validation of the fixed-format envelope.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

using Date = std::array<char, 10>;
using Read = unsigned (*)(const Date&);
static void require(bool ok) {
    if (!ok) throw std::runtime_error("calendar verification failed");
}

template<unsigned Mod, bool Fold>
struct DigitTable {
    static constexpr unsigned rows = Fold ? Mod / std::gcd(Mod,10u) : Mod;
    using Entry = std::conditional_t<(Mod<=256), std::uint8_t, std::uint16_t>;
    std::array<Entry, 10*rows> t{};
    constexpr DigitTable() {
        for (unsigned k=0; k<10*rows; ++k) t[k]=Entry(k%Mod);
    }
    unsigned next(unsigned r, unsigned d) const { return t[10*(Fold ? r%rows : r)+d]; }
};
template<unsigned Mod, bool Fold> static constexpr DigitTable<Mod,Fold> table{};
template<unsigned A, unsigned B, bool Fold>
static unsigned digits(const Date& in) {
    unsigned a=0, b=0;
    for(unsigned i=0; i<4; ++i) {
        const unsigned d=in[i]-'0';
        if constexpr (A==0) a=10*a+d;
        else a=table<A,Fold>.next(a,d);
        if constexpr (B!=0) b=table<B,Fold>.next(b,d);
    }
    if constexpr (A==0) return a%400;
    if constexpr (B==25) return b+25*((9*(a-b))&15);
    if constexpr (B==100) return b+100*(((a-b)&15)/4);
    return a;
}
static unsigned pack(unsigned leap, unsigned ordinal, unsigned dow) {
    return (leap<<12) | (ordinal<<3) | dow;
}
template<unsigned A,unsigned B,bool Fold=false>
static unsigned parse(const Date& in) {
    const unsigned r=digits<A,B,Fold>(in);
    const unsigned m=10*(in[5]-'0')+in[6]-'0', d=10*(in[8]-'0')+in[9]-'0';
    // These two month arrays are common to all kernels.
    constexpr unsigned days[12]={31,28,31,30,31,30,31,31,30,31,30,31};
    constexpr unsigned prior[12]={0,31,59,90,120,151,181,212,243,273,304,334};
    const unsigned leap=(r%4==0 && (r%100!=0 || r==0));
    if(m<1 || m>12 || d==0 || d>days[m-1]+(m==2 && leap)) return 0;
    const unsigned ordinal=prior[m-1]+d+(m>2 && leap);
    const unsigned y=r==0 ? 399 : r-1;
    return pack(leap,ordinal,(y+y/4-y/100+ordinal-1)%7);
}
struct Kernel { const char* name; Read read; std::size_t bytes; };
template<unsigned A,unsigned B,bool Fold=false>
static constexpr Kernel make(const char* label) {
    std::size_t bytes=0;
    if constexpr(A!=0) bytes+=sizeof(table<A,Fold>);
    if constexpr(B!=0) bytes+=sizeof(table<B,Fold>);
    return {label, parse<A,B,Fold>, bytes};
}
// A volatile pointer keeps the optimizer from replacing repeated scans with one
// constant result. All implementations pay the same indirect dispatch per date.
static std::uint64_t run(Read r, const std::vector<Date>& input, unsigned passes) {
    Read volatile read=r;
    std::uint64_t sum=0;
    for(unsigned p=0;p<passes;p++) for(auto& d: input) sum+=read(d);
    return sum;
}
int main(int argc, char** argv) {
    if(argc!=2) throw std::runtime_error("Expected Python oracle path");
    std::ifstream source(argv[1]);
    std::vector<Date> input;
    std::vector<unsigned> expect;
    unsigned leap,yday,dow;
    std::string t;
    while(source>>t>>leap>>yday>>dow) {
        require(t.size()==24 && t[4]=='-' && t[7]=='-' && t[10]=='T' && t[23]=='Z');
        Date d;
        std::copy_n(t.begin(),10,d.begin());
        for(unsigned i: {0,1,2,3,5,6,8,9}) require(d[i]>='0' && d[i]<='9');
        require(t.substr(0,4)!="0000");
        input.push_back(d); expect.push_back(pack(leap,yday,dow));
    }
    require(input.size()==1591 && source.eof());
    constexpr Kernel k[]={
        make<0,0>("arithmetic"),make<400,0>("dense400"),
        make<16,100>("dense16+100"),make<16,25>("dense16+25"),
        make<400,0,true>("folded400"),make<16,100,true>("folded16+100"),
        make<16,25,true>("folded16+25")};
    const std::uint64_t total = std::accumulate(expect.begin(),expect.end(),std::uint64_t{0});
    for(auto& op : k) {
        for(unsigned i=0;i<input.size();i++) require(op.read(input[i])==expect[i]);
        require(run(op.read,input,16)==total*16);
    }
    constexpr unsigned variants=sizeof(k)/sizeof(k[0]), passes=1024, rounds=14;
    std::vector<double> times[variants];
    for(unsigned i=0;i<rounds;i++) for(unsigned j=0;j<variants;j++) {
        const unsigned m=(j+i)%variants;
        const auto a=std::chrono::steady_clock::now();
        const auto sum=run(k[m].read,input,passes);
        const auto b=std::chrono::steady_clock::now();
        require(sum==total*passes);
        const double ns=std::chrono::duration<double,std::nano>(b-a).count();
        times[m].push_back(ns/(input.size()*passes));
    }
    std::cout<<"PASS "<<input.size()<<" UTC dates x "<<variants<<" kernels, packed sum "<<total
        <<"\n"<<rounds<<" rounds of "<<passes<<" passes each. Times in ns/date\n"
        <<"kernel\ttransition_bytes\tmin\tmedian\tmax\n"<<std::fixed<<std::setprecision(2);
    for(unsigned i=0;i<variants;i++) {
        auto& a=times[i]; std::sort(a.begin(),a.end());
        std::cout<<k[i].name<<"\t"<<k[i].bytes<<"\t"<<a.front()<<"\t"
            <<(a[rounds/2]+a[rounds/2-1])/2<<"\t"<<a.back()<<"\n";
    }
}
