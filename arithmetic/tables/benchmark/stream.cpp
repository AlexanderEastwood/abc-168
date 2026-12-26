// C++17. Exact residue observer for A/B/C streams. The benchmark times
// the update plus the requested decoded output, excluding construction.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <set>
#include <string>
#include <utility>
#include <vector>

using u8 = std::uint8_t;
using u16 = std::uint16_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Pair = std::pair<u32,u32>;
using Word = std::vector<u8>;
constexpr u32 M=343, N=8232, L=1176, D=392;
constexpr u8 END=3;
void check(bool ok) { if(!ok) { std::fprintf(stderr,"CHECK FAILED\n"); std::abort(); } }
Pair move_xy(u32 x,u32 y,u8 m) {
    if(m==0) return {x,2*x+y};
    if(m==1) return {y,x+2*y};
    return {y,2*y+M-x}; // +M prevents underflow in the residue state
}
Pair step(Pair p,u8 m) {
    auto [a,b]=move_xy(p.first,p.second,m);
    return {a%M,b%M};
}

u32 invert(u32 w) {
    // w^5 is the inverse mod 7. Lift via z <- z(2-wz).
    u32 a=w%7, z=(a*a*a*a*a)%7;
    z=z*(51-(w*z)%49)%49;
    return z*(345-(w*z)%M)%M;
}
std::array<u16,M> inverses;
template<bool use_lut> u32 direction(u32 x,u32 y) {
    const bool left=x%7!=0;
    const auto w=left ? x:y;
    const auto inv=use_lut ? u32(inverses[w]) : invert(w);
    const auto t=(left ? y:x)*inv%M;
    return left ? t : M+t/7;
}
u32 small(u32 d) { return d<M ? d%49 : 49+(d-M)%7; }
u32 triple(u32 x,u32 y) {
    // Arguments in [0,342]. The reciprocal of 2 mod 49 is 25.
    return (x*y%49) | (((M*M+y*y-x*x)*25%49)<<6) | (((x*x+y*y)*25%49)<<12);
}
struct Labels { u32 joint,scale,bearing; };
Labels canonical(u32 x,u32 y) {
    u32 d=direction<true>(x,y);
    u32 w=x%7 ? x:y;
    u32 q=w*w%49, t=q%7;
    check(t==1 || t==2 || t==4);
    u32 s=3*(q/7)+t/2; // 1,2,4 map to 0,1,2
    return {21*d+s,21*small(d)+s,3*d+s%3};
}
using Row=std::array<u16,3>;
std::array<Row,N> joint;
std::array<Row,L> scale,bearing;
std::array<Row,D> bearingOnly;
std::array<u32,L> sides;
std::array<u32,N> full;
struct Joint {
    u16 id=63;  // seed (1,3)
    void next(u8 m){ id=joint[id][m]; }
    u32 read() const {
        u32 d=id/21;
        return (d<<18) | sides[21*small(d)+id%21];
    }
};
struct Full : Joint {
    u32 read() const {return full[id];}
};
struct Split {
    u16 i=63,j=9;
    void next(u8 m){ i=scale[i][m]; j=bearing[j][m]; }
    u32 read() const { return ((u32(j)/3)<<18) | sides[i]; }
};
struct Relaxed {
    u16 i=63,j=3;
    void next(u8 m){ i=scale[i][m]; j=bearingOnly[j][m]; }
    u32 read() const {return (u32(j)<<18) | sides[i];}
};
template<bool lut> struct Arithmetic {
    u16 x=1,y=3;
    void next(u8 m) {
        auto p=step({x,y},m);
        x=u16(p.first); y=u16(p.second);
    }
    u32 read() const {return (direction<lut>(x,y)<<18) | triple(x,y);}
};
static_assert(sizeof(Row)==6 && sizeof(Joint)==2 && sizeof(Split)==4);
static_assert(sizeof(Full)==2 && sizeof(Arithmetic<true>)==4 && sizeof(Relaxed)==4);
void init() {
    constexpr auto unset=std::numeric_limits<u16>::max();
    auto clear=[&](auto& table){for(auto& row:table)row.fill(unset);};
    clear(joint);clear(scale);clear(bearing);clear(bearingOnly);
    std::array<std::set<u32>,D> dirBase;
    std::array<u32,L> sideBase{},bearingBase{};
    sideBase.fill(~u32(0)); bearingBase.fill(~u32(0));
    for(u32 w=0;w<M;++w) {
        inverses[w]=u16(invert(w));
        if(w%7)check(w*inverses[w]%M==1);
    }
    sides.fill(~u32(0)); full.fill(~u32(0));
    auto put=[](auto& cell, auto v) {
        using T=decltype(v);
        check(T(cell)==std::numeric_limits<u16>::max() || T(cell)==v);
        cell=u16(v);
    };
    auto decode=[](u32& cell,u32 v){check(cell==~u32(0)||cell==v);cell=v;};
    u32 count=0;
    for(u32 x=0;x<M;++x) for(u32 y=0;y<M;++y) {
        if(!(x%7 || y%7))continue;
        ++count;
        const auto [a,b,c]=canonical(x,y);
        check(a<N && b<L && c<L);
        u32 v=triple(x,y);
        u32 mod7=(v&63)%7+7*(((v>>6)&63)%7)+49*((v>>12)%7);
        decode(sideBase[b],mod7);decode(bearingBase[c],mod7);
        dirBase[c/3].insert(mod7);
        decode(sides[b],v);
        decode(full[a],(direction<false>(x,y)<<18)|triple(x,y));
        for(u8 m=0;m<3;++m){
            auto [u,v]=step({x,y},m);
            auto [i,j,k]=canonical(u,v);
            put(joint[a][m],i);put(scale[b][m],j);put(bearing[c][m],k);
            put(bearingOnly[c/3][m],k/3);
        }
    }
    check(count==115248);
    for(u32 a=0;a<D;++a){
        check(dirBase[a].size()==3);
        for(u8 m=0;m<3;++m)check(bearingOnly[a][m]<D);
    }
    std::printf("PASS each of %u direction-only IDs hides 3 distinct mod-7 triples\n",D);
    for(u32 a=0;a<L;++a) {
        check(sideBase[a]<343 && bearingBase[a]<343);
        check(sides[a]!=~u32(0));
        for(u8 m=0;m<3;++m)check(scale[a][m]<L && bearing[a][m]<L);
    }
    for(u32 a=0;a<N;++a){
        check(full[a]!=~u32(0));
        for(u8 m=0;m<3;++m)check(joint[a][m]<N);
    }
    check(std::set<u32>(full.begin(),full.end()).size()==N);
    check(std::set<u32>(sides.begin(),sides.end()).size()==L);
    // Every joint ID corresponds to a unique pair of component states.
    for(u32 a=0;a<N;++a){
        u32 d=a/21,s=a%21;
        for(u8 m=0;m<3;++m){
            Joint h{u16(a)};
            Split p{u16(21*small(d)+s),u16(3*d+s%3)};
            Relaxed r{p.i,u16(d)};
            check(h.read()==full[a] && h.read()==p.read() && r.read()==h.read());
            h.next(m);p.next(m);r.next(m);
            check(h.read()==full[h.id] && h.read()==p.read() && r.read()==h.read());
            check(r.i==p.i && r.j==p.j/3);
            check(p.i==21*small(h.id/21)+h.id%21 && p.j==3*(h.id/21)+h.id%3);
        }
    }
    check(Joint{}.read()==Arithmetic<false>{}.read() && Split{}.read()==Joint{}.read());
    std::printf("PASS %u unit-coordinate pairs, %u joint transitions, %u unique payloads\n",
                count,3*N,N);
    std::printf("bytes: implementation transitions decoder live_state\n");
    std::printf("joint_shared %zu %zu %zu\n",sizeof(joint),sizeof(sides),sizeof(Joint));
    std::printf("joint_full %zu %zu %zu\n",sizeof(joint),sizeof(full),sizeof(Full));
    std::printf("split %zu %zu %zu\n",sizeof(scale)+sizeof(bearing),sizeof(sides),sizeof(Split));
    std::printf("relaxed %zu %zu %zu\n",sizeof(scale)+sizeof(bearingOnly),sizeof(sides),sizeof(Relaxed));
    std::printf("xy_inverses 0 %zu %zu\n",sizeof(inverses),sizeof(Arithmetic<true>));
    std::printf("xy_no_table 0 0 %zu\n",sizeof(Arithmetic<false>));
}

constexpr u32 limit=1000000;
struct Work { Word bytes; u64 moves=0,reads=0; };
Work audit() {
    // Build paths from ordinary integer generators. Verify every expected
    // triple and direction outside the timed loop.
    Work w;
    std::set<Pair> visited;
    Word path;
    auto visit=[&](auto&& self,u32 x,u32 y,Joint cursor)->void {
        u32 a=x*y,b=(y*y-x*x)/2,c=(y*y+x*x)/2;
        if(c>limit)return;
        check(x<y && x%2==1 && y%2==1 && std::gcd(x,y)==1);
        check(visited.emplace(x,y).second);
        u32 v=cursor.read(), d=v>>18;
        check((v&63)==a%49 && ((v>>6)&63)==b%49 && ((v>>12)&63)==c%49);
        check(d<M ? (x%7!=0 && x*d%M==y%M)
                  : (x%7==0 && (d-M)*7*y%M==x%M));
        w.bytes.insert(w.bytes.end(),path.begin(),path.end());
        w.bytes.push_back(END);
        w.moves+=path.size(); ++w.reads;
        for(u8 m=0;m<3;++m){
            path.push_back(m);
            auto child=cursor;
            child.next(m);
            if(m==0)self(self,x,2*x+y,child);
            if(m==1)self(self,y,x+2*y,child);
            if(m==2)self(self,y,2*y-x,child);
            path.pop_back();
        }
    };
    visit(visit,1,3,{});
    u64 all=0;
    for(u32 x=1;x*x<limit;x+=2)
        for(u32 y=x+2;x*x+y*y<=2*limit;y+=2)
            if(std::gcd(x,y)==1)++all;
    check(all==w.reads);
    std::printf("PASS %llu integer paths with hypotenuse <= %u, %llu moves\n",
        (unsigned long long)all,limit,(unsigned long long)w.moves);
    return w;
}

u32 draw(u32& x) {
    x^=x<<13;x^=x>>17;x^=x<<5;
    return x;
}
Work synthetic() {
    Work w;
    u32 seed=17837;
    w.bytes.resize(1<<22);
    for(auto& m:w.bytes)m=u8(draw(seed)%3);
    w.reads=w.moves=w.bytes.size();
    return w;
}
void differential(const Work& w) {
    Joint a; Full b; Split c; Relaxed r; Arithmetic<true> d; Arithmetic<false> e;
    std::array<bool,N> seen{};
    for(u8 m:w.bytes){
        if(m==END){a={};b={};c={};r={};d={};e={};continue;}
        a.next(m);b.next(m);c.next(m);r.next(m);d.next(m);e.next(m);
        u32 out=a.read();
        check(b.read()==out && c.read()==out && r.read()==out && d.read()==out && e.read()==out);
        seen[a.id]=true;
    }
    std::printf("PASS decoded outputs at every prefix, %ld distinct post-step IDs\n",
      long(std::count(seen.begin(),seen.end(),true)));
}
#if defined(_MSC_VER)
#define NOINLINE __declspec(noinline)
#elif defined(__GNUC__) || defined(__clang__)
#define NOINLINE __attribute__((noinline))
#else
#define NOINLINE
#endif
template<class State, bool pathMode, bool once>
NOINLINE u64 run(const Word& bytes) {
    State s;
    if constexpr (once) {
        for(u8 m:bytes)s.next(m);
        return s.read(); // only one decoded observation for the entire stream
    }
    u64 checksum=0;
    for(u8 m:bytes) {
        if constexpr (pathMode){
            if(m!=END) {s.next(m);continue;}
        } else s.next(m);
        checksum=((checksum<<7)|(checksum>>57))^s.read();
        if constexpr (pathMode) s={};
    }
    return checksum;
}
using Clock=std::chrono::steady_clock;
struct Timer {
    const char* name;
    u64 (*f)(const Word&);
    std::vector<double> ns;
};
volatile u64 sink=0;
template<bool pathMode,bool once=false> void measure(const Work& w,int rounds) {
    std::array<Timer,6> tests{{
        {"joint_shared",run<Joint,pathMode,once>,{}},
        {"joint_full",run<Full,pathMode,once>,{}},
        {"split",run<Split,pathMode,once>,{}},
        {"relaxed",run<Relaxed,pathMode,once>,{}},
        {"xy_inverses",run<Arithmetic<true>,pathMode,once>,{}},
        {"xy_no_table",run<Arithmetic<false>,pathMode,once>,{}}
    }};
    const u64 reference=tests[0].f(w.bytes);
    std::printf("workload %s, moves %llu, outputs %llu, checksum %016llx\n",
        once ? "update_only" : (pathMode ? "integer_paths":"synthetic"), (unsigned long long)w.moves,
        (unsigned long long)(once?1:w.reads),(unsigned long long)reference);
    for(auto& test:tests)check(test.f(w.bytes)==reference);
    if(rounds==0)return;
    std::array<unsigned,6> order{0,1,2,3,4,5};
    u32 seed=40632;
    for(int r=0;r<rounds;++r) {
        for(unsigned i=5;i>0;--i)std::swap(order[i],order[draw(seed)%(i+1)]);
        for(unsigned j:order){
            Timer& test=tests[j];
            auto start=Clock::now();
            u64 result=test.f(w.bytes);
            auto stop=Clock::now();
            sink=result;
            check(result==reference);
            test.ns.push_back(std::chrono::duration<double,std::nano>(stop-start).count()/w.moves);
        }
    }
    std::puts("ns per ABC move: algorithm median min max | individual runs");
    for(auto& test:tests) {
        auto sorted=test.ns;
        std::sort(sorted.begin(),sorted.end());
        std::printf("%-13s %.3f %.3f %.3f |",test.name,sorted[rounds/2],sorted.front(),sorted.back());
        for(auto v:test.ns)std::printf(" %.3f",v);
        std::puts("");
    }
}
int main(int argc,char** argv) {
    int rounds=11;
    if(argc==2 && std::string(argv[1])=="--check")rounds=0;
    else if(argc!=1){std::fprintf(stderr,"Usage: stream [--check]\n");return 1;}
    init();
    const auto paths=audit();
    const auto random=synthetic();
    differential(paths);
    differential(random);
    measure<true>(paths,rounds);
    measure<false>(random,rounds);
    measure<false,true>(random,rounds);
}
