// Composite Simpson quadrature for the scaling-limit first crossing. Independent interval
// boxes cover the entire pre-crossing time interval. MPFI/MPFR provide outward arithmetic.
// This ABI subset targets 64-bit Linux MPFR 4, MPFI 1.5, and GMP's installed limb type.
#include <gmp.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <algorithm>
#include <vector>
extern "C" {
struct realnum{long prec;int sign;long exp;mp_limb_t* mant;};
struct interval{realnum left,right;};
void mpfi_init2(interval*,long);void mpfi_clear(interval*);
int mpfi_set(interval*,const interval*);int mpfi_set_ui(interval*,unsigned long);
int mpfi_interv_d(interval*,double,double);
int mpfi_add(interval*,const interval*,const interval*);int mpfi_sub(interval*,const interval*,const interval*);
int mpfi_mul(interval*,const interval*,const interval*);int mpfi_div_ui(interval*,const interval*,unsigned long);
int mpfi_mul_ui(interval*,const interval*,unsigned long);int mpfi_sin(interval*,const interval*);
int mpfi_cos(interval*,const interval*);int mpfi_tanh(interval*,const interval*);int mpfi_sech(interval*,const interval*);
double mpfr_get_d(const realnum*,int);
}
struct I{
 interval z;
 I(){mpfi_init2(&z,96);mpfi_set_ui(&z,0);}
 I(const I&b):I(){mpfi_set(&z,&b.z);}
 I&operator=(const I&b){mpfi_set(&z,&b.z);return *this;}
 ~I(){mpfi_clear(&z);}
 double lo()const{return mpfr_get_d(&z.left,3);}
 double hi()const{return mpfr_get_d(&z.right,2);}
};
I box(double a,double b){I q;mpfi_interv_d(&q.z,a,b);return q;}
I operator+(const I&a,const I&b){I q;mpfi_add(&q.z,&a.z,&b.z);return q;}
I operator-(const I&a,const I&b){I q;mpfi_sub(&q.z,&a.z,&b.z);return q;}
I operator*(const I&a,const I&b){I q;mpfi_mul(&q.z,&a.z,&b.z);return q;}
I divi(const I&a,unsigned long n){I q;mpfi_div_ui(&q.z,&a.z,n);return q;}
I muli(const I&a,unsigned long n){I q;mpfi_mul_ui(&q.z,&a.z,n);return q;}
struct Node{I v[4],x2half;};
struct Pair{I p,dp;};
double down(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x,INFINITY);}
unsigned long fact(int n){unsigned long t=1;for(int j=2;j<=n;++j)t*=j;return t;}
struct Integrals{
 int s;std::vector<Node> tab;I rem[4];
 Integrals(int steps):s(steps),tab(48*s+1){
  assert((s&(s-1))==0);
  for(int j=0;j<=48*s;++j){
   double x=double(j)/s;auto u=box(x,x);I h,c;mpfi_tanh(&h.z,&u.z);mpfi_sech(&c.z,&u.z);
   auto&n=tab[j];auto x2=u*u;n.x2half=divi(x2,2);
   auto v=divi(muli(x2*h*c,(j==0||j==48*s)?1:(j%2?4:2)),3*s);
   for(int k=0;k<4;++k){n.v[k]=v;v=v*x2;}
  }
  // M4 <= 24*8*exp(1.2)*sup (x+1)^m exp(-.8x) <=
  // 768*(1.25*m)^m*exp(.8-m). Retain a simpler POWER-OF-TWO bound
  // for its exponential factor: exp(.8-m) <= 2^(2-m), for integer m>=2.
  for(int k=0;k<4;++k){
   int m=2+2*k;I power=box(1,1);
   for(int j=0;j<m;++j)power=power*box(1.25*m,1.25*m);
   auto M=divi(muli(power,768),1ul<<(m-2));
   // tail <= 2 e^-48 m! sum(48^j/j!), using e^-48<2^-69
   I tail=box(0,0),term=box(1,1);
   for(int j=0;j<=m;++j){tail=tail+term;term=divi(muli(term,48),j+1);}
   tail=muli(tail,2*fact(m))*box(std::ldexp(1.,-69),std::ldexp(1.,-69));
   I err=divi(muli(M,48),180);
   for(int j=0;j<4;++j)err=divi(err,s);
   const double e=(tail+err).hi();rem[k]=box(-e,e);
  }
 }
 Pair calc(double tl,double th)const{
  I T=box(down(tl),up(th)),re[4],im[4];
  for(const auto&n:tab){
   I phi=T*n.x2half,c,si;mpfi_cos(&c.z,&phi.z);mpfi_sin(&si.z,&phi.z);
   for(int k=0;k<4;++k){re[k]=re[k]+c*n.v[k];im[k]=im[k]+si*n.v[k];}
  }
  for(int k=0;k<4;++k){re[k]=re[k]+rem[k];im[k]=im[k]+rem[k];}
  return {re[0]*re[2]+im[0]*im[2],divi(re[1]*im[2]-im[1]*re[2]+im[0]*re[3]-re[0]*im[3],2)};
 }
};
int main(){
 Integrals coarse(32);double worst=INFINITY,maxd=-INFINITY;
 auto test=[&](auto&& self,double lo,double hi,bool derivative,int depth)->void{
  auto b=coarse.calc(lo,hi);
  if((!derivative && b.p.lo()>0)||(derivative && b.dp.hi()<0)){
     if(derivative)maxd=std::max(maxd,b.dp.hi());else worst=std::min(worst,b.p.lo());
     return;
  }
  assert(depth<12);
  double m=(lo+hi)/2;self(self,lo,m,derivative,depth+1);self(self,m,hi,derivative,depth+1);
 };
 for(int j=0;j<150;++j)test(test,j/1000.,(j+1)/1000.,false,0);
 for(int j=150;j<170;++j)test(test,j/1000.,(j+1)/1000.,true,0);
 std::printf("all of [0,.15]: P >= %.12g; all of [.15,.17]: P' <= %.12g\n",worst,maxd);std::fflush(stdout);
 assert(worst>0&&maxd<0);
 Integrals fine(512);
 auto a=fine.calc(.159844,.159844);auto b=fine.calc(.159847,.159847);
 std::printf("P(.159844) in [%.12g, %.12g]; P(.159847) in [%.12g, %.12g]\n",a.p.lo(),a.p.hi(),b.p.lo(),b.p.hi());
 assert(a.p.lo()>0&&b.p.hi()<0);
}
