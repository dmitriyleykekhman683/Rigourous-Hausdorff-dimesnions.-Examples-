#include "edge.hpp"
#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>
#include <cmath>
#include <cstdint>
#include <cfenv>
#include <set>
namespace {
using rb::B;
using rb::C;
using rb::mag;
using rb::add_up;
using rb::mul_up;
template<class T> void read_items(std::ifstream& in,T* p,size_t n) {
 in.read(reinterpret_cast<char*>(p),sizeof(T)*n);
 if (!in) throw std::runtime_error("incomplete certificate");
}
template<int K,int M> void verify(std::ifstream& in,int count,int dim,double s) {
 constexpr int klen=K+1, mlen=M+1;
 if(K!=dim || count!=1510 || !(s>1 && s<2)) throw std::runtime_error("invalid input");
 std::vector<C> z(count),h(size_t(count)*klen*klen);
 std::vector<double> r(count);
 std::vector<std::array<int,2>> js(count);
 read_items(in,z.data(),z.size()); read_items(in,r.data(),r.size());
 read_items(in,js.data(),js.size()); read_items(in,h.data(),h.size());
 // The verifier covers a real exponent interval containing the exact
 // decimal trial as well as its nearest binary64 approximation. The
 // driver checks decimal membership using rational arithmetic.
 const double sr=std::max(s-rb::dn(s),rb::up(s)-s);
 const B exponent(C(s,0),sr);
 // For 1<s<2, sr=2^-52 and these neighboring endpoints are exact.
 const double slo=s-sr,shi=s+sr;
 if(!(slo>1 && shi<2))throw std::runtime_error("exponent interval outside (1,2)");
 for(const auto x:z) if(!std::isfinite(x.real())||!std::isfinite(x.imag())) throw std::runtime_error("nonfinite center");
 for(const auto x:r) if(!(x>0 && std::isfinite(x))) throw std::runtime_error("invalid radius");
 for(const auto x:h) if(!std::isfinite(x.real())||!std::isfinite(x.imag())) throw std::runtime_error("nonfinite coefficient");
 B c(-1.);
 B beta=(B(1.)+rb::root(B(1.)-B(4.)*c))/B(2.);
 if (!(mag(beta-B(z[0])) < r[0] && rb::low(B(2.)*beta)>1)) throw std::runtime_error("repelling basepoint");
 std::set<std::pair<int,int>> sites;
 for(int i=0;i<count;++i){
   double x=z[i].real()*64,y=z[i].imag()*64;
   if(std::abs(x)>10000 || std::abs(y)>10000 || x!=std::nearbyint(x) || y!=std::nearbyint(y)
      || r[i]*65536!=std::nearbyint(r[i]*65536))
      throw std::runtime_error("incorrect dyadic disk geometry");
   sites.insert({int(x),int(y)});
 }
 if(sites.size()!=size_t(count) || z[0]!=C(1.625,0.))throw std::runtime_error("incorrect center set");
 double lower=std::numeric_limits<double>::infinity(),upper=-lower,hmin=lower,qmax=0,tailmax=0,hmax=0,umax=0;
 for(int i=0;i<count;++i) {
   C* hi=&h[size_t(i)*klen*klen];
   double off=0;
   for(int k=0;k<klen;++k) for(int l=0;l<klen;++l) {
     if(hi[k*klen+l]!=std::conj(hi[l*klen+k])) throw std::runtime_error("non-Hermitian test");
     if(k||l) off=add_up(off,mag(B(hi[k*klen+l])));
   }
   if (!(hi[0].real()>off)) throw std::runtime_error("positivity of test");
   hmin=std::min(hmin,rb::dn(hi[0].real()-off));
   hmax=std::max(hmax,add_up(hi[0].real(),off));
   B v=B(z[i])-c;
   if(!(r[i]<rb::low(v)))throw std::runtime_error("critical-value avoidance");
   B u=B(r[i])/v,g=rb::root(v);
   B b=rb::weight(g,rb::dn(-shi/2.),rb::up(-slo/2.));
   umax=std::max(umax,mag(u));
   std::array<std::array<B,mlen>,mlen> d{};
   for(int k=0;k<klen;++k) for(int l=0;l<klen;++l) d[k][l]=B(-hi[k*klen+l]);
   double tail=0;
   for(int p=0;p<2;++p) {
     int j=js[i][p];
     if(j<0 || j>=count) throw std::runtime_error("invalid edge");
     B pre=(p==0)?g:(B(0.)-g);
     const auto a=rb::make_edge<K,M>(u,(pre-B(z[j]))/B(r[j]),pre/B(r[j]),b,exponent);
     if(!(a.qnorm<1)) throw std::runtime_error("edge inclusion");
     qmax=std::max(qmax,a.qnorm);
     C* hj=&h[size_t(j)*klen*klen];
     std::array<std::array<B,klen>,mlen> vmat{};
     for(int n=0;n<mlen;++n) for(int l=0;l<klen;++l) for(int k=0;k<klen;++k)
        vmat[n][l]=vmat[n][l]+a.a[k][n]*B(hj[k*klen+l]);
     for(int n=0;n<mlen;++n) for(int m=0;m<=n;++m) for(int l=0;l<klen;++l) {
       B ah=a.a[l][m]; ah.m=std::conj(ah.m);
       d[n][m]=d[n][m]+vmat[n][l]*ah;
     }
     for(int k=0;k<klen;++k) for(int l=0;l<klen;++l) {
       double lost=add_up(mul_up(a.tail[k],add_up(a.norm[l],a.tail[l])),mul_up(a.norm[k],a.tail[l]));
       tail=add_up(tail,mul_up(mag(B(hj[k*klen+l])),lost));
     }
   }
   double err=add_up(tail,d[0][0].r);
   for(int n=1;n<mlen;++n) {
     err=add_up(err,mag(d[n][n]));
     for(int m=0;m<n;++m) err=add_up(err,mul_up(2.,mag(d[n][m])));
   }
   if(!(std::isfinite(err) && std::isfinite(d[0][0].m.real()))) throw std::runtime_error("nonfinite residual");
   tailmax=std::max(tailmax,tail);
   lower=std::min(lower,rb::dn(d[0][0].m.real()-err));
   upper=std::max(upper,rb::up(d[0][0].m.real()+err));
 }
 std::cout<<std::setprecision(17)<<"s "<<s<<" centers "<<count<<" residual ["<<lower<<", "<<upper<<"] H ["<<hmin<<", "<<hmax<<"] max Q "<<qmax<<" max tail "<<tailmax<<" max u "<<umax<<" K "<<K<<" L "<<M<<" s_interval ["<<slo<<", "<<shi<<"]"<<std::endl;
 if (!(lower>0 || upper<0)) throw std::runtime_error("inconclusive sign");
}
}
int main(int argc,char** argv) {
 try {
  if(std::fegetround()!=FE_TONEAREST) throw std::runtime_error("binary64 round-to-nearest required");
  volatile double smallest_normal=std::numeric_limits<double>::min(),half=0.5;
  volatile double subnormal=smallest_normal*half;
  if(!(subnormal>0))throw std::runtime_error("gradual underflow required");
  if(argc!=2) throw std::runtime_error("usage: check certificate.bin");
  std::ifstream in(argv[1],std::ios::binary);
  int32_t count,dim; double s;
  read_items(in,&count,1); read_items(in,&dim,1); read_items(in,&s,1);
  switch(dim) {
   case 6:verify<6,24>(in,count,dim,s); break;
   case 8:verify<8,28>(in,count,dim,s); break;
   case 12:verify<12,36>(in,count,dim,s); break;
   case 10:verify<10,32>(in,count,dim,s); break;
   case 16:verify<16,36>(in,count,dim,s); break;
   case 20:verify<20,44>(in,count,dim,s); break;
   default:throw std::runtime_error("unsupported degree");
  }
  if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing certificate data");
 } catch(const std::exception& err) {std::cerr<<err.what()<<std::endl;return 1;}
}
