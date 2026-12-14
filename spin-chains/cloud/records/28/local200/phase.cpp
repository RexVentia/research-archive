#include <complex>
#include <cstdio>
int main(){
 for(double h : {0.5,0.0125,0.015625}){
  auto a=std::exp(std::complex<double>(0.,-h/2));
  std::printf("%a %a\n",a.real(),a.imag());
 }
}
