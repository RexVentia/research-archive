// Residual certificate for a sparse polynomial on the half-line. GNU C++17.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;
using I=int64_t;
using U=uint64_t;
using H=unsigned __int128;
using Z=__int128;
const I Q=1LL<<46;
struct C {
    I r=0,i=0;
};
static inline U mag(I x) {
    assert(x>INT64_MIN);
    return x>=0?x:-x;
}
static inline H sq(I x) {
    return H(mag(x))*mag(x);
}
static inline void add(H &a,H b) {
    assert(~H(0)-a>=b);
    a+=b;
}
U sqrtup(H z) {
    assert(z<(H(1)<<124));
    if(!z)return 0;
    U x=static_cast<U>(sqrt((long double)z));
    while(H(x)*x<z) {
        assert(x<UINT64_MAX);
        ++x;
    }
    while(x&&H(x-1)*(x-1)>=z)--x;
    return x;
}
string dec(Z s) {
    if(s<0)return "-"+dec(-s);
    if(s<10)return string(1,char('0'+s));
    return dec(s/10)+char('0'+s%10);
}
U mix(U a) {
    a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;
    a=(a^(a>>27))*0x94d049bb133111ebULL;
    return a^(a>>31);
}
struct Nodes {
    vector<int> table=vector<int>(32768,-1),neighbours;
    vector<H> mask;
    vector<int> offset;
    vector<uint8_t> count,diagonal,degree;
    vector<C> coeff,product,endpoint;
    vector<unsigned> seen,seen_end;
    int tilt;
    explicit Nodes(int a): tilt(a) {}
    // A negative table slot indicates a previously unseen spin configuration.
    int lookup(H x) const {
        size_t j = mix(U(x)^mix(U(x>>64))) & (table.size()-1);
        for (;;) {
            int slot = table[j];
            if (slot < 0 || mask[slot] == x) return j;
            j = (j+1) & (table.size()-1);
        }
    }
    int id(H x) {
        auto j=lookup(x);
        if(table[j]>=0)return table[j];
        if(mask.size()*10>table.size()*7) {
            table.assign(table.size()*2,-1);
            for(size_t k=0;k<mask.size();k++)table[lookup(mask[k])]=k;
            j=lookup(x);
        }
        assert(mask.size()<INT32_MAX/2);
        const int n=mask.size();
        table[j]=n;
        mask.push_back(x);
        offset.push_back(-1);
        degree.push_back(0);
        diagonal.push_back(0);
        count.push_back(__builtin_popcountll(U(x))+__builtin_popcountll(U(x>>64)));
        coeff.push_back({});
        product.push_back({});
        endpoint.push_back({});
        seen.push_back(0);
        seen_end.push_back(0);
        return n;
    }
    // The transformed generator has one field flip and one exchange for
    // each adjacent unequal pair. Cache these columns the first time they occur.
    void build(int k) {
        if(offset[k]>=0)return;
        H x=mask[k];
        assert(!(x>>127));
        // never silently discard a nonzero action to site 128
        int a=id(x^1);
        assert(neighbours.size()<INT32_MAX-260);
        offset[k]=int(neighbours.size());
        neighbours.push_back(a);
        H hops=(x^(x>>1));
        int deg=0;
        while(hops) {
            H b=hops&(-hops);
            hops^=b;
            int target=id(x^b^(b<<1));
            neighbours.push_back(target);
            ++deg;
        }
        degree[k]=deg;
        diagonal[k]= (x&1?8-tilt:tilt)+4*deg;
        assert((x&1?8-tilt:tilt)+4*deg<256);
    }
    void action(int k,C z,unsigned tag, vector<int>& active) {
        build(k);
        const int d=degree[k];
        auto link=neighbours.data()+offset[k];
        auto accumulate=[&](int j,int weight) {
            if(seen[j]!=tag) {
                seen[j]=tag;
                product[j]={};
                active.push_back(j);
            }
            product[j].r+=weight*z.r;
            product[j].i+=weight*z.i;
        };
        accumulate(k,diagonal[k]);
        accumulate(link[0],(mask[k]&1)&&tilt==2?3:4);
        for(int l=1;l<=d;l++)accumulate(link[l],-4);
    }
};
static inline I nearest(I v,int denominator) {
    return v>=0?(v+denominator/2)/denominator:-((-v+denominator/2)/denominator);
}
void observe(Nodes &n,const vector<int>& ids,int step,U error,ofstream &out,const vector<int>& sites) {
    for(auto d:sites) {
        H b=H(1)<<d;
        int nm=0;
        for(int k:ids)nm=max(nm,int(n.count[k]));
        vector<Z> mass(nm+1),occ(nm+1),wr(nm+1),wi(nm+1);
        auto inc=[](Z &a,Z x) {
            assert(x<Z(H(1)<<119)&&x>-Z(H(1)<<119));
            assert(a<Z(H(1)<<124)&&a>-Z(H(1)<<124));
            a+=x;
        };
        for(int k:ids) {
            C v=n.endpoint[k];
            int m=n.count[k];
            Z s=Z(sq(v.r)+sq(v.i));
            inc(mass[m],s);
            if(n.mask[k]&b) {
                inc(occ[m],s);
                int z=n.table[n.lookup(n.mask[k]^b)];
                if(z<0||n.seen_end[z]!=(unsigned)step)continue;
                C a=n.endpoint[z];
                inc(wr[m-1],Z(a.r)*v.r+Z(a.i)*v.i);
                inc(wi[m-1],Z(a.r)*v.i-Z(a.i)*v.r);
            }
        }
        for(int m=0;m<=nm;m++)out<<step<<','<<d<<','<<error<<','<<m<<','<<dec(mass[m])<<','<<dec(occ[m])<<','<<dec(wr[m])<<','<<dec(wi[m])<<'\n';
    }
    out.flush();
    assert(out);
}
int main(int argc,char** argv) {
    if(argc!=6) {
        cerr<<"tiltNumerator (2 or 4, over 8), prune units, endpoint prune units, last step, output\n";
        return 2;
    }
    int tilt=stoi(argv[1]),cap=stoi(argv[2]),ep=stoi(argv[3]),last=stoi(argv[4]);
    U weight[129],prune[129],endprune[129];
    weight[0]=1U<<20;
    prune[0]=cap;
    endprune[0]=ep;
    for(int k=1;k<=128;k++) {
        weight[k]=tilt==4?weight[0]:(3*weight[k-1]+3)/4;
        prune[k]=tilt==4?cap:std::min<U>(U(cap)*200,(8*prune[k-1])/7);
        endprune[k]=tilt==4?ep:std::min<U>(U(ep)*200,(8*endprune[k-1])/7);
    }
    // Scale a squared component without multiplying a potentially large
    // 128-bit numerator by the entire fixed-point weight in one operation.
    auto weighted=[&](H s,int number) {
        U w=weight[number];
        return (s>>20)*w+(((s&((1U<<20)-1))*w+(1U<<20)-1)>>20);
    };
    assert(tilt==2||tilt==4);
    assert(cap>=1&&ep>=1&&last>0&&last<INT32_MAX/20);
    ofstream out(argv[5]);
    assert(out);
    out<<"step,d,error_grid,n,mass,occ,wr,wi\n";
    Nodes n(tilt);
    int base=n.id(0);
    n.endpoint[base]={Q,0};
    vector<int> state{base},active,dest;
    unsigned tag=0;
    U error=0;
    for(int step=1;step<=last;step++) {
        active=state;
        for(int k:state) {
            n.coeff[k]=n.endpoint[k];
            n.seen_end[k]=step;
        }
        // The last iteration uses z_15 = 0; its residual is the derivative
        // mismatch for the highest-order coefficient of the polynomial.
        for(int j=1;j<=15;j++) {
            dest.clear();
            ++tag;
            for(int k:active) {
                C v=n.coeff[k];
                assert(max(mag(v.r),mag(v.i))<=U(INT64_MAX/(8*(2*128+3))));
                n.action(k,v,tag,dest);
            }
            active.clear();
            const int den=32*j;
            H err2=0;
            for(int k:dest) {
                C s=n.product[k];
                C v{};
                if(j<=14) {
                    v={nearest(s.i,den),nearest(-s.r,den)};
                    if(max(mag(v.r),mag(v.i))<prune[n.count[k]])v={};
                    if(v.r||v.i) {
                        n.coeff[k]=v;
                        active.push_back(k);
                        if(n.seen_end[k]!=(unsigned)step) {
                            n.seen_end[k]=step;
                            n.endpoint[k]={};
                            state.push_back(k);
                        }
                        auto &end=n.endpoint[k];
                        assert(max(mag(end.r),mag(end.i))<U(INT64_MAX/2)&&max(mag(v.r),mag(v.i))<U(INT64_MAX/2));
                        end.r+=v.r;
                        end.i+=v.i;
                    }
                }
                add(err2,weighted(sq(s.i-den*v.r),n.count[k]));
                add(err2,weighted(sq(s.r+den*v.i),n.count[k]));
            }
            U e=sqrtup(err2);
            U inc=e/den+(e%den!=0);
            assert(error<UINT64_MAX-inc);
            error+=inc;
        }
        H err2=0;
        size_t src=0;
        for(int k:state) {
            auto &a=n.endpoint[k];
            if(max(mag(a.r),mag(a.i))<endprune[n.count[k]]) {
                add(err2,weighted(sq(a.r),n.count[k]));
                add(err2,weighted(sq(a.i),n.count[k]));
                a={};
            }
            else state[src++]=k;
        }
        state.resize(src);
        U lost=sqrtup(err2);
        assert(lost<=UINT64_MAX-error);
        error+=lost;
        assert(error<U(Q/4));
        vector<int> sites;
        if(step==8)sites={1};
        if(step==65)sites={9};
        if(step==108)sites={12};
        if(step==128)sites={13};
        if(step==140)sites={13,14};
        if(step==146)sites={14};
        if(!sites.empty())observe(n,state,step,error,out,sites);
        if(step%16==0||!sites.empty())cerr<<"step "<<step<<" kept "<<state.size()<<" nodes "<<n.mask.size()<<" residual "<<double(error)/Q<<'\n';
    }
}
