// Compute conditional second moments of the assigned root rotations.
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
constexpr I L=100000000000000LL;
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

    int id=index[key(1,0,0,1)];
    assert(id>=0 && id<m);
    constexpr int stop=55;
    vector<vector<I>> sq(stop+1,vector<I>(m,0));
    vector<I> lo(stop+1,L),hi(stop+1,0);
    constexpr I den[5]={13,13,17,17,1};
    constexpr I co[5]={5,5,15,15,1};
    constexpr I si[5]={-12,12,-8,8,0};
    constexpr int mate[5]={1,0,3,2,4};
    I return_entry[25][25]={};
    for(int h=0;h<25;h++){
        vector<Vec> x(m),y(m);
        x[id][h]=L;
        if(h%6==0)for(int k=0;k<25;k+=6)x[id][k]-=L/5;
        x[id][25]=L;
        for(int step=1;step<=stop;step++){
            for(int i=0;i<m;i++){
                auto t=pred[i];
                auto &A=x[t[0]],&B=x[t[1]],&C=x[t[2]],&v=y[i];
                I z[25],u[25];
                for(int k=0;k<25;k++)
                    z[k]=A[k]+B[24-k]+(k%2?-1:1)*C[24-k];
                for(int a=0;a<5;a++)for(int b=0;b<5;b++)
                    u[5*a+b]=co[a]*z[5*a+b]+si[a]*z[5*mate[a]+b];
                for(int a=0;a<5;a++)for(int b=0;b<5;b++)
                    v[5*a+b]=(co[b]*u[5*a+b]+si[b]*u[5*a+mate[b]])/(3*den[a]*den[b]);
                v[25]=(A[25]+B[25]+C[25])/3;
            }
            x.swap(y);
            if(step==25)for(int k=0;k<25;k++)return_entry[k][h]=x[id][k];
            if(step>=22){
                for(int i=0;i<m;i++){
                    lo[step]=min(lo[step],x[i][25]); hi[step]=max(hi[step],x[i][25]);
                    for(int k=0;k<25;k++){
                        I e=x[i][k];
                        assert(abs(e)<120000000LL);
                        sq[step][i]+=e*e;
                    }
                }
            }
        }
    }
    cout<<"area "<<return_entry[1][19]<<" "<<return_entry[1][23]<<'\n';
    for(int s=22;s<=stop;s++)
        cout<<s<<" "<<lo[s]<<" "<<hi[s]<<" "<<*max_element(sq[s].begin(),sq[s].end())<<" "<<sq[s][id]<<'\n';
}
