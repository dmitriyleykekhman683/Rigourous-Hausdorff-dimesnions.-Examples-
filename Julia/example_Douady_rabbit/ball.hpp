#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <limits>
#if __has_include(<mpfr.h>)
#include <mpfr.h>
#else
#include <gmp.h>
// Public MPFR 4.x ABI (only the declarations used here).
extern "C" {
typedef long mpfr_prec_t;
typedef long mpfr_exp_t;
typedef struct {mpfr_prec_t _mpfr_prec; int _mpfr_sign; mpfr_exp_t _mpfr_exp; mp_limb_t *_mpfr_d;} __mpfr_struct;
typedef __mpfr_struct mpfr_t[1];
typedef enum { MPFR_RNDN=0, MPFR_RNDZ=1, MPFR_RNDU=2, MPFR_RNDD=3, MPFR_RNDA=4, MPFR_RNDF=5 } mpfr_rnd_t;
void mpfr_init2(__mpfr_struct *,mpfr_prec_t);
void mpfr_clear(__mpfr_struct *);
int mpfr_set_d(__mpfr_struct *,double,mpfr_rnd_t);
double mpfr_get_d(const __mpfr_struct *,mpfr_rnd_t);
int mpfr_pow(__mpfr_struct *,const __mpfr_struct *,const __mpfr_struct *,mpfr_rnd_t);
}
#endif
namespace rb {
using C=std::complex<double>;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
[[noreturn]] inline void fail(const char *msg){std::fprintf(stderr,"ball verification failed: %s\n",msg);std::abort();}
inline double up(double a){return std::nextafter(a,INFINITY);}
inline double dn(double a){return std::nextafter(a,-INFINITY);}
inline double add_up(double a,double b){return up(a+b);}
inline double mul_up(double a,double b){return up(a*b);}
inline double div_up(double a,double b){return up(a/b);}
inline double sqrt_up(double a){return up(std::sqrt(a));}
inline double sqrt_dn(double a){return std::max(0.,dn(std::sqrt(a)));}
struct B {
 C m; double r;
 B(C v=C(0.,0.),double radius=0.):m(v),r(radius){}
 B(double v):m(v,0.),r(0.){}
};
inline bool exact0(B a){return a.r==0 && a.m==C(0,0);}
inline bool exact1(B a){return a.r==0 && a.m==C(1,0);}
inline double l1(C a){return std::abs(a.real())+std::abs(a.imag());}
// Inputs in this verifier have small finite magnitudes. The absolute cushion covers
// underflow in either square; the relative cushion covers both squares, add, sqrt,
// and the final arithmetic. Ordinary non-FTZ, binary64 RN arithmetic is required.
inline double abshi(C a){double x=a.real(),y=a.imag();return std::sqrt(x*x+y*y)*(1.+0x1p-47)+1e-150;}
inline double abslo(C a){double x=a.real(),y=a.imag();return std::max(0.,std::sqrt(x*x+y*y)*(1.-0x1p-47)-1e-150);}
inline double mag(B a){return add_up(abshi(a.m),a.r);}
inline double low(B a){return std::max(0.,dn(abslo(a.m)-a.r));}
inline B checked(C m,double r){if(!std::isfinite(r)||!std::isfinite(m.real())||!std::isfinite(m.imag())||!(r>=0))fail("non-finite ball");return B(m,r);}
inline double inflate(double v){return v*(1.+0x1p-46)+1e-300;}
inline B operator-(B a){return B(-a.m,a.r);}
inline B operator+(B a,B b){
 if(exact0(a))return b;
 if(exact0(b))return a;
 C m=a.m+b.m;
 // Each rounded output component has relative backwards error < 2^-52,
 // plus at most one minimum subnormal. l1 bounds the Euclidean error.
 return checked(m,inflate(a.r+b.r+0x1p-50*l1(m)));
}
inline B operator-(B a,B b){return a+(-b);}
inline B operator*(B a,B b){
 if(exact0(a)||exact0(b))return B(0.);
 if(exact1(a))return b;
 if(exact1(b))return a;
 double la=l1(a.m),lb=l1(b.m);
 // Four real products and two additions, each with unit roundoff 2^-53.
 // The sum of absolute real-product magnitudes equals ||a||_1 ||b||_1.
 C m(a.m.real()*b.m.real()-a.m.imag()*b.m.imag(),a.m.real()*b.m.imag()+a.m.imag()*b.m.real());
 double r=abshi(a.m)*b.r+abshi(b.m)*a.r+a.r*b.r+0x1p-49*la*lb;
 return checked(m,inflate(r));
}
inline B operator/(B a,B b){
 double lb=low(b);
 if(!(lb>0))fail("division by a ball containing 0");
 if(exact0(a))return B(0.);
 if(exact1(b))return a;
 C m=a.m/b.m;
 // Centre from the library is a candidate; enclose its precise residual.
 return checked(m,div_up(mag(a-B(m)*b),lb));
}
inline B& operator+=(B &a,B b){a=a+b;return a;}
inline B& operator-=(B &a,B b){a=a-b;return a;}
inline B& operator*=(B &a,B b){a=a*b;return a;}
inline B& operator/=(B &a,B b){a=a/b;return a;}
inline B conj(B a){return B(std::conj(a.m),a.r);}
inline B root(B a){
 C q=std::sqrt(a.m);
 B qball(q);
 double lo=low(qball), E=mag(qball*qball-a), gap=dn(dn(lo*lo)-E);
 if(!(gap>0))fail("square-root disk crosses branch point");
 double R=div_up(E,dn(lo+sqrt_dn(gap)));
 R=add_up(mul_up(R,1.+0x1p-43),1.e-295);
 if(!(R<lo && dn(R*dn(2.*lo-R))>E))fail("square-root Rouche bound");
 return checked(q,R);
}
inline B rabbit_c(){
 // m=(X+iY)/D, with D=2^56, X=-8831462807612647, Y=8*6709118349182419.
 // Substitution into P(c)=c^3+2c^2+c+1 by integer arithmetic gives
 // |Re P(m)|+|Im P(m)|<2^-55, Im P'(m)>2, and |3m+2|<5.
 // On radius 2^-55, |P'(m)| R > |P(m)|+5 R^2+R^3. Rouche gives the upper root.
 return B(C(-0x1.f602b2b7eace7p-4,0x1.7d5e857f585d3p-1),0x1p-55);
}
inline B from_bounds(double lo,double hi){
 if(!(lo<=hi))fail("invalid real interval");
 double m=lo+(hi-lo)/2.;
 return checked(C(m,0),up(std::max(std::abs(m-lo),std::abs(hi-m))));
}
inline double pow_rd(double x,double y,mpfr_rnd_t dir){
 if(!(x>0 && std::isfinite(x)&&std::isfinite(y)))fail("invalid pow arguments");
 mpfr_t a,b,r; mpfr_init2(a,96);mpfr_init2(b,96);mpfr_init2(r,96);
 mpfr_set_d(a,x,MPFR_RNDN);mpfr_set_d(b,y,MPFR_RNDN);mpfr_pow(r,a,b,dir);
 double v=mpfr_get_d(r,dir);
 mpfr_clear(r);mpfr_clear(b);mpfr_clear(a);return v;
}
inline B weight(B g,double elo,double ehi){
 double lo=dn(2.*low(g)),hi=up(2.*mag(g));
 if(!(lo>0 && elo<=ehi))fail("invalid weight base or exponent");
 // Positive-base power has its extrema at corners of the rectangle.
 double a=INFINITY,b=-INFINITY;
 for(double x:{lo,hi})for(double y:{elo,ehi}){
  a=std::min(a,pow_rd(x,y,MPFR_RNDD)); b=std::max(b,pow_rd(x,y,MPFR_RNDU));
 }
 return from_bounds(a,b);
}
inline B weight(B g,double exponent){return weight(g,exponent,exponent);}
} // namespace rb
