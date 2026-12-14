// Complete finite/moving half-line spin-basis TEBD. Exchange couplings are invariant
// under the global rotation that maps the initial tilted product state to all zeros.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Z=complex<double>;
#ifdef SCIPY_BLAS
#define zgemm_ scipy_zgemm_
#define zgesvd_ scipy_zgesvd_
#endif
extern "C" void zgemm_(char*,char*,int*,int*,int*,Z*,Z*,int*,Z*,int*,Z*,Z*,int*);
extern "C" void zgesvd_(char*,char*,int*,int*,Z*,int*,double*,Z*,int*,Z*,int*,Z*,int*,double*,int*);
struct Site {
  int l=1, r=1;
  vector<Z> data = {1.,0.};
  void resize(int left,int right){l=left;r=right;data.resize(2*l*r);}
};
struct Sweep {
  int dim;
  vector<Site> sites;
  double discarded=0;
  vector<Z> b,u,v,work;
  vector<double> s,rwork;
  Sweep(int rank):dim(rank),b(4*rank*rank),u(4*rank*rank),v(4*rank*rank),
    work(400*rank+16*rank*rank),s(2*rank),rwork(20*rank){}
  void gate(int j,bool right,Z c0,Z c1){
    Site &a=sites[j],&d=sites[j+1];
    int l=a.l,r=d.r,k=a.r; assert(k==d.l);
    if(l==1&&r==1&&k==1&&a.data[1]==Z(0)&&d.data[1]==Z(0)){
      Z g=a.data[0]*d.data[0]; a.data[0]=right?1.:g;d.data[0]=right?g:1.;return;
    }
    int rows=2*l,cols=2*r,sv=min(rows,cols),lw=work.size(),info=0;
    char normal='N',thin='S'; Z one=1.,zero=0.;
    zgemm_(&normal,&normal,&rows,&cols,&k,&one,a.data.data(),&rows,d.data.data(),&k,&zero,b.data(),&rows);
    for(int ir=0;ir<r;ir++)for(int il=0;il<l;il++){
      int hi=4*l*ir+2*l+il,lo=hi-l;
      Z x=b[lo],y=b[hi]; b[lo]=c0*x+c1*y; b[hi]=c0*y+c1*x;
    }
    zgesvd_(&thin,&thin,&rows,&cols,b.data(),&rows,s.data(),u.data(),&rows,v.data(),&sv,
            work.data(),&lw,rwork.data(),&info);
    assert(info==0);
    int keep=1;
    while(keep<min(dim,sv)&&s[keep]>1.e-12)++keep;
    for(int i=keep;i<sv;i++)discarded+=s[i]*s[i];
    a.resize(l,keep);d.resize(keep,r);
    for(int n=0;n<keep;n++){
      const double mult=right?1.:s[n];
      for(int i=0;i<rows;i++)a.data[i+rows*n]=mult*u[i+rows*n];
    }
    for(int jcol=0;jcol<cols;jcol++)for(int i=0;i<keep;i++){
      d.data[i+keep*jcol]=v[i+sv*jcol]*(right?s[i]:1.);
    }
  }
  void kick(double p,Z phase){
    auto &x=sites[0];assert(x.l==1);
    double sc=sqrt(p*(1-p));
    for(int i=0;i<x.r;i++){
      Z a=x.data[2*i],b=x.data[2*i+1];
      x.data[2*i]=a+(phase-1.)*(p*a+sc*b);
      x.data[2*i+1]=b+(phase-1.)*(sc*a+(1-p)*b);
    }
  }
  void step(double dt,double p){
    Z phase=exp(Z(0.,-.5*dt)); Z c0=(1.+phase)/2.,c1=(1.-phase)/2.;
    kick(p,phase);
    for(int j=0;j+1<(int)sites.size();j++)gate(j,true,c0,c1);
    for(int j=(int)sites.size()-2;j>=0;j--)gate(j,false,c0,c1);
    kick(p,phase);
  }
  double h(double a){
    a=clamp(a,0.,1.);
    if(a==0||a==1)return 0;
    return -a*log(a)-(1.-a)*log1p(-a);
  }
  void measure(double time,int maxd,double p,ofstream &out){
    vector<Z> env(1,1.);
    for(int j=0;j<=(int)min(size_t(maxd),sites.size()-1);j++){
      Site &a=sites[j];int l=a.l,r=a.r;
      vector<Z> next(r*r), eblock(2*l*r);
      for(int rr=0;rr<r;rr++)for(int z=0;z<2;z++)for(int y=0;y<l;y++){
        Z sum=0;for(int x=0;x<l;x++)sum+=env[x+l*y]*a.data[x+l*(z+2*rr)];
        eblock[y+l*(z+2*rr)]=sum;
      }
      double p0=0,p1=0;Z cross=0;
      for(int rr=0;rr<r;rr++)for(int x=0;x<l;x++){
        int i=x+2*l*rr; p0+=real(eblock[i]*conj(a.data[i]));
        p1+=real(eblock[i+l]*conj(a.data[i+l]));cross+=eblock[i]*conj(a.data[i+l]);
      }
      double tr=p0+p1;assert(tr>.1&&tr<1.2);
      p1/=tr;cross/=tr;
      double z=p*(1-p1)+(1-p)*p1+2.*sqrt(p*(1-p))*real(cross);
      double eig=(1.-hypot(1.-2.*p1,2.*abs(cross)))*.5;
      out<<time<<','<<j<<','<<h(z)-h(eig)<<','<<z<<','<<eig<<','<<discarded<<'\n';
      for(int rr=0;rr<r;rr++)for(int cc=0;cc<r;cc++)for(int z=0;z<2;z++){
        Z sum=0;for(int x=0;x<l;x++){
          sum+=eblock[x+l*(z+2*rr)]*conj(a.data[x+l*(z+2*cc)]);
        }
        next[rr+r*cc]+=sum;
      }
      env=move(next);
    }
    out.flush();
  }
};
int main(int argc,char**argv){
  if(argc!=8){cerr<<"D dt stop p sample_each maxd output.csv\n";return 2;}
  int D=stoi(argv[1]),stop=stoi(argv[3]),sample=stoi(argv[5]),dmax=stoi(argv[6]);
  double dt=stod(argv[2]),p=stod(argv[4]);
  assert(D>=2&&dt>0&&dt<=2&&p>0&&p<1&&sample>0);
  int every=lround(sample/dt);assert(abs(every*dt-sample)<1e-10);
  ofstream f(argv[7]);assert(f);
  f<<"theta,d,asymmetry,occupation,small_eigenvalue,discarded_weight\n"<<setprecision(12);
  Sweep state(D);
  int nsteps=lround(stop/dt);
  for(int step=1;step<=nsteps;step++){
    double time=dt*step;
    int n=ceil(1.1*time)+66;
    state.sites.resize(n);
    state.step(dt,p);
    if(step%every==0)state.measure(time,dmax,p,f);
    if(step%max(1L,lround(50/dt))==0){
      cerr<<time<<" sites "<<n<<" cumulative discarded weight "<<state.discarded<<'\n';
    }
  }
  return 0;
}
