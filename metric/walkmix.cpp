// Compute conditional first moments of the assigned root rotations.
// Build with a C++17 compiler. No third-party libraries are needed.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Asserts required
#endif
using namespace std;
using I=int64_t;
using Vec=array<I,26>;
constexpr I L=1000000000000000LL;
constexpr int m=115248;
constexpr int n=49;
int code(int a,int b,int c,int d){
    return (((a%n)*n+(b%n))*n+(c%n))*n+d%n;
}
int key(int a,int b,int c,int d){
    return min(code(a,b,c,d),code(3*n-a,3*n-b,3*n-c,3*n-d));
}
int main(){
    vector<int> index(n*n*n*n,-1);
    vector<array<int,3>> pred;
    int j=0;
    for(int a=0;a<n;a++)for(int b=0;b<n;b++)
    for(int c=0;c<n;c++)for(int d=0;d<n;d++){
        int k=(a*d-b*c+n*n)%n;
        if(k!=1 && k!=n-1)continue;
        if(key(a,b,c,d)!=code(a,b,c,d))continue;
        index[code(a,b,c,d)]=j++;
        // Inverses of the three pair matrices.
        pred.push_back({key(a,b,c+2*n-2*a,d+2*n-2*b),
                        key(c+2*n-2*a,d+2*n-2*b,a,b),
                        key(2*a+n-c,2*b+n-d,a,b)});
    }
    assert(j==m);
    for(int h=0;h<3;h++){
        vector<int> seen(m,0);
        for(auto r:pred){
            int p=index[r[h]];
            assert(p>=0 && p<m && ++seen[p]==1);
        }
    }
    for(auto &r:pred)for(auto &p:r)p=index[p];
    vector<Vec> x(m),y(m);
    int id=index[key(1,0,0,1)];
    assert(id>=0 && id<m);
    for(int i=0;i<=25;i++) x[id][i]=(i%6==0 || i==25)?L:0;
    for(int step=1;step<=47;step++){
        for(int i=0;i<m;i++){
            auto t=pred[i];
            auto &A=x[t[0]],&B=x[t[1]],&C=x[t[2]],&v=y[i];
            for(int j=0;j<26;j++)assert(abs(x[i][j])<=L+5*step);
            for(int col=0;col<25;col+=5){
                auto z=[&](int a){return A[col+a]+B[col+4-a]+(a%2?-1:1)*C[col+4-a];};
                I p=z(0),q=z(1),r=z(2),s=z(3);
                v[col]=(5*p-12*q)/39;
                v[col+1]=(12*p+5*q)/39;
                v[col+2]=(15*r-8*s)/51;
                v[col+3]=(8*r+15*s)/51;
                v[col+4]=z(4)/3;
            }
            v[25]=(A[25]+B[25]+C[25])/3;
        }
        x.swap(y);
        if(step>=22){
            I lo=L,hi=0,sqmax=0;
            for(int i=0;i<m;i++){
                lo=min(lo,x[i][25]);hi=max(hi,x[i][25]);
                I total=0;
                for(int j=0;j<25;j++){
                    I e=x[i][j];
                    assert(abs(e)<600000000LL);
                    total+=e*e;
                }
                sqmax=max(sqmax,total);
            }
            cout<<step<<" "<<lo<<" "<<hi<<" "<<sqmax<<'\n';
        }
    }
}
