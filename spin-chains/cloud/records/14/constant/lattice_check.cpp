// Finite-distance audit of the counting-process transfer; no continuum approximation.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>
struct Mode { int s,k; double amplitude,frequency; };
double matrix_element(int k,int d) {
    const int top=std::min(k,d);
    std::vector<double> state(top+1),stay(top+1),finish(top+1);
    state[0]=1;
    double left=1;
    for(int q=0;q<=top;++q) {
        double a=(2.*q-1)/(2.*k-1),b=(2.*q-1)/(2.*k+1);
        stay[q]=a*b;
        // The right overlap product telescopes as prod sqrt(1-1/(k+i)^2).
        double right=std::sqrt((k+q-1.)/(k+q)*(2.*k)/(2.*k-1.));
        finish[q]=a*std::sqrt(1-b*b)*left*right;
        if(q<k)left*=std::sqrt(std::max(0.,1-std::pow((a-b)/(1-a*b),2)));
    }
    for(int j=0;j<d;++j) {
        for(int q=std::min(j+1,top);q>0;--q)
            state[q]=stay[q]*state[q]+(1-stay[q-1])*state[q-1];
        state[0]*=stay[0];
    }
    double out=0;
    for(int q=0;q<=top;++q)out+=state[q]*finish[q];
    return out;
}
double gap(const std::vector<Mode>& modes,double t,int cutoff) {
    std::complex<double> a{},b{};
    for(const auto& m:modes) {
        if(m.k>cutoff)break;
        auto value=m.amplitude*std::exp(std::complex<double>(0,-m.frequency*t));
        (m.s==4?a:b)+=value;
    }
    return std::real(a*std::conj(b));
}
int main() {
    std::puts("d,truncation_k_over_d,first_grid_bracketed_scaled_root");
    for(int d: {16,32,64,128,256,512}) {
        std::vector<Mode> modes;
        for(int k=2;k<=32*d;k+=3) {
            int s=(k%6==2)?4:8;
            modes.push_back({s,k,6*std::pow(double(d)/k,s)*matrix_element(k,d)/d,
                             2.*d*d/(4.*k*k-1.)});
        }
        for(int multiplier: {16,32}) {
            int cutoff=multiplier*d;
            double a=0,b=.001;
            while(b<1&&gap(modes,b,cutoff)>0){a=b;b+=.001;}
            if(b>=1) return 1;
            for(int j=0;j<45;++j) {
                double mid=(a+b)/2;
                if(gap(modes,mid,cutoff)>0)a=mid;else b=mid;
            }
            std::printf("%d,%d,%.12f\n",d,multiplier,(a+b)/2);
        }
    }
}
