"""Full-lattice 2D dimension: exact geometry, Arb powers, positive sums."""
from pathlib import Path
from itertools import product
import math,time,json,ctypes
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigs,LinearOperator
from scipy.interpolate import RegularGridInterpolator
from numba import njit,prange,set_num_threads
from flint import arb,fmpq,ctx
ctx.prec=128;set_num_threads(4)
assert ctypes.CDLL(None).fesetround(0)==0
HERE=Path(__file__).resolve().parent

def down(x):
 v=float(np.nextafter(float(x.lower()),-np.inf));assert arb(v)<=x;return v

def up(x):
 v=float(np.nextafter(float(x.upper()),np.inf));assert arb(v)>=x;return v

def constants(units,N,R):
 assert units>1500000 and R>=2
 t=arb(fmpq(int(units),1000000));p=2*t;r=arb(R);rho=arb(5).sqrt()/2
 ch=5*t*(2*t+1)/16/N**2*(arb(10).sqrt()*t/N).exp()
 def lu(m):
  c=arb(m).sqrt()/2;om=2*arb.pi() if m==2 else arb(2)
  return om/(p-m)*((m-p)*(r+c).log()-p*(1+c/(r+c)).log()).exp(),om/(p-m)*((m-p)*(r-c).log()-p*(1-c/(r-c)).log()).exp()
 l1,u1=lu(1);l2,u2=lu(2);sl=(l2-u1)/2;su=(u2-l1)/2;assert sl>0 and su>0
 cl=(-arb(5).sqrt()*t/(r-rho)-p*(1+rho/r).log()).exp()*sl
 cu=( arb(5).sqrt()*t/(r-rho)-p*(1-rho/r).log()).exp()*su
 return ch,cl,cu

def alphabet(R):
 assert isinstance(R,int) and 2<=R<=1000
 return np.array([e for e in product(range(1,R),range(-R+1,R)) if sum(x*x for x in e)<R*R],dtype=np.int64)

def grid(N):
 assert isinstance(N,int) and N%2==0 and 16<=N<=4096
 return np.array(list(product(range(N+1),range(N//2+1))),np.int64)

@njit(cache=True)
def geom_coords(ix,iy,e,N):
 ny=N//2;dx=ix+N*e[0];dy=iy+N*e[1];den=dx*dx+dy*dy
 u=N*N*dx;v=N*N*abs(dy);inv=1.0/den
 i=min(int(u*inv),N-1);j=min(int(v*inv),ny-1);r=u-i*den;s=v-j*den
 while r<0:i-=1;r+=den
 while r>den:i+=1;r-=den
 while s<0:j-=1;s+=den
 while s>den:j+=1;s-=den
 assert 0<=i<N and 0<=j<ny and 0<=r<=den and 0<=s<=den
 return den,i,j,r,s

@njit(cache=True)
def bucket(den):
 # den<2^50: conversion to binary64 is exact. IEEE exponent gives floor(log2).
 bits=np.float64(den).view(np.uint64)
 k=int((bits>>np.uint64(52))&np.uint64(2047))-1023
 shift=k-7;assert 0<=shift<=43
 q=den>>shift;idx=128*k+q-128
 return idx,(q+1)<<shift

@njit(cache=True)
def binpower(den,coeff):
 idx,b=bucket(den);z=(b-den)/b
 p=coeff[idx,5]
 p=p*z+coeff[idx,4];p=p*z+coeff[idx,3];p=p*z+coeff[idx,2];p=p*z+coeff[idx,1];p=p*z+coeff[idx,0]
 assert p>0
 return p

def power_coefficients(N,R,units,kind):
 assert kind in ['lower','upper']
 # Bounds all possible den, avoiding a prohibitively large dense table.
 md=(N*(R+1))**2+(N*R+N//2)**2
 assert md<2**50 and N**3*(R+2)<2**50
 t=arb(fmpq(int(units),1000000));a=[arb(1)]
 for k in range(1,7):a.append(a[-1]*(t+k-1)/k)
 coeff=np.zeros((51*128,6));kmin=(N*N).bit_length()-1;kmax=md.bit_length()-1;count=0
 for k in range(kmin,kmax+1):
  shift=k-7;assert shift>=0
  for q in range(128,256):
   idx=k*128+q-128;b=(q+1)<<shift
   f=(-t*arb(fmpq(b,N*N)).log()).exp()
   zm=arb(fmpq(1,q+1));ratio=(t+6)/7*zm;assert ratio<1
   rem=a[6]*zm**6/(1-ratio)
   for j in range(6):
    value=f*(a[j]+rem if j==0 and kind=='upper' else a[j])
    coeff[idx,j]=up(value) if kind=='upper' else down(value)
   assert np.all(coeff[idx]>0);count+=1
 return coeff,md,count

@njit(cache=True,parallel=True)
def row_counts(A,N):
 nd=(N+1)*(N//2+1);ny=N//2;out=np.zeros(nd,np.int64)
 for block in prange(16):
  seen=np.full(nd,-1,np.int64)
  for row in range(block*nd//16,(block+1)*nd//16):
   ix=row//(ny+1);iy=row%(ny+1);count=0
   for d in range(len(A)):
    den,i,j,r,s=geom_coords(ix,iy,A[d],N)
    for a in range(2):
     for b in range(2):
      col=(i+a)*(ny+1)+j+b
      if seen[col]!=row:seen[col]=row;count+=1
   out[row]=count
 return out

@njit(cache=True,parallel=True)
def fill_csr(A,N,coeff,ptr,cols,data):
 ny=N//2;nd=len(ptr)-1
 for block in prange(16):
  seen=np.full(nd,-1,np.int64);vals=np.zeros(nd);touched=np.empty(nd,np.int64)
  for row in range(block*nd//16,(block+1)*nd//16):
   ix=row//(ny+1);iy=row%(ny+1);count=0
   for d in range(len(A)):
    den,i,j,r,s=geom_coords(ix,iy,A[d],N);x=r/den;y=s/den;wt=binpower(den,coeff)
    for a in range(2):
     for b in range(2):
      col=(i+a)*(ny+1)+j+b
      if seen[col]!=row:seen[col]=row;touched[count]=col;count+=1;vals[col]=0.
      vals[col]+=wt*(x if a else 1-x)*(y if b else 1-y)
   for q in range(count):col=touched[q];cols[ptr[row]+q]=col;data[ptr[row]+q]=vals[col]

def matrix(A,N,R,units):
 tm=time.time();coeff,_,_=power_coefficients(N,R,units,'lower');counts=row_counts(A,N);ptr=np.r_[0,counts.cumsum()]
 print('Candidate counts N',N,'nnz',ptr[-1],'seconds',time.time()-tm,flush=True)
 cols=np.empty(ptr[-1],np.int32);data=np.empty(ptr[-1]);fill_csr(A,N,coeff,ptr,cols,data)
 M=csr_matrix((data,cols,ptr),shape=(len(counts),len(counts)));M.sort_indices();return M

@njit(cache=True,parallel=True)
def positive_sum(A,N,w,coeff):
 ny=N//2;sx=ny+1;out=np.empty(len(w))
 for row in prange(len(w)):
  ix=row//sx;iy=row%sx;total=0.
  for d in range(len(A)):
   den,i,j,r,s=geom_coords(ix,iy,A[d],N);inv=1./den
   ax=(den-r)*inv;bx=r*inv;ay=(den-s)*inv;by=s*inv;o=i*sx+j
   y0=ay*w[o]+by*w[o+1];y1=ay*w[o+sx]+by*w[o+sx+1]
   v=ax*y0+bx*y1;total+=v*binpower(den,coeff)
  out[row]=total
 return out

def candidate(units,kind,Nc=100,R=400,Ntarget=600):
 tm=time.time();A=alphabet(R);M=matrix(A,Nc,R,units);ch,cl,cu=constants(units,Ntarget,R)
 M.data/=(1-float(ch)) if kind=='upper' else (1+float(ch));tail=float(cu if kind=='upper' else cl)
 op=LinearOperator(M.shape,matvec=lambda x:M@x+tail*x[0],dtype=float)
 vals,vec=eigs(op,k=1,tol=1e-13,maxiter=500);v=abs(vec[:,0]);v/=v[0]
 print('Coarse candidate',kind,units/1e6,'eigenvalue',float(abs(vals[0])),'seconds',time.time()-tm,flush=True)
 np.savez_compressed(HERE/f'coarse_{kind}_N{Nc}_t{units}.npz',N=Nc,R=R,units=units,kind=kind,w=v)
 full=v.reshape((Nc+1,Nc//2+1));nodes=grid(Ntarget);q=nodes*(Nc/Ntarget)
 interp=RegularGridInterpolator([np.arange(Nc+1),np.arange(Nc//2+1)],full,method='cubic',solver_args={'rtol':1e-13})
 fine=interp(q);fine=np.maximum(fine,1e-12);fine/=fine[0]
 path=HERE/f'endpoint_{kind}_N{Ntarget}_t{units}.npz';np.savez_compressed(path,N=Ntarget,R=R,units=units,kind=kind,w=fine);return path

def verify_endpoint(path):
 tm=time.time();s=np.load(path,allow_pickle=False);N=int(s['N']);R=int(s['R']);units=int(s['units']);kind=str(s['kind']);w=s['w']
 assert kind in ['lower','upper'] and len(w)==len(grid(N)) and np.all(np.isfinite(w)) and np.all(w>0)
 A=alphabet(R);C,cl,cu=constants(units,N,R);ch=up(C);assert 0<=ch<1
 coeff,md,bins=power_coefficients(N,R,units,kind);nz=coeff[coeff>0]
 small=arb(2)**-1000;large=arb(2)**900;minw=arb(float(min(w)));minc=arb(float(min(nz)))
 assert minw>small and minc>small and minw*minc/(1024*arb(md)**2)>small
 assert minw/(1024*arb(md)**2)>small and arb(1)/(1024*arb(md)**2)>small
 assert 256*len(A)*arb(float(max(w)))*arb(float(max(nz)))<large
 # <40 nonnegative operations per branch, including polynomial and reciprocals.
 m=96*len(A)+1024;g=up(arb(fmpq(m,2**53-m)));assert 0<g<0.001
 assert ctypes.CDLL(None).fegetround()==0
 print('Rigorous action',kind,'t',units/1e6,'N',N,'R',R,'nodes',len(w),'maps',len(A),flush=True)
 raw=positive_sum(A,N,w,coeff);assert np.all(np.isfinite(raw)) and np.all(raw>=0)
 # A coefficientwise comparison encloses the opposite power polynomial too.
 # Thus the same positive action can prove either pressure sign at this t.
 other,_,_=power_coefficients(N,R,units,'upper' if kind=='lower' else 'lower')
 lowc,highc=(coeff,other) if kind=='lower' else (other,coeff)
 nzmask=lowc>0;assert np.all(highc[nzmask]>=lowc[nzmask])
 kappa=max(up(arb(float(b))/arb(float(a))) for a,b in zip(lowc[nzmask],highc[nzmask]))
 rawlo=np.maximum(0,np.nextafter(raw/np.nextafter(1+g,np.inf),-np.inf))
 rawup=np.nextafter(raw/np.nextafter(1-g,-np.inf),np.inf)
 if kind=='lower':rawup=np.nextafter(rawup*kappa,np.inf)
 else:rawlo=np.maximum(0,np.nextafter(rawlo/kappa,-np.inf))
 lower=np.maximum(0,np.nextafter(rawlo/np.nextafter(1+ch,np.inf),-np.inf))
 lower=np.maximum(0,np.nextafter(lower+max(0,float(np.nextafter(down(cl)*w[0],-np.inf))),-np.inf))
 upper=np.nextafter(rawup/np.nextafter(1-ch,-np.inf),np.inf)
 upper=np.nextafter(upper+np.nextafter(up(cu)*w[0],np.inf),np.inf)
 lr=float(min(np.nextafter(lower/w,-np.inf)));ur=float(max(np.nextafter(upper/w,np.inf)))
 ls=float(min(np.nextafter(lower-w,-np.inf)));us=float(max(np.nextafter(upper-w,np.inf)))
 lp=lr>1 and ls>0;hp=ur<1 and us<0
 ratio,res,passed=(lr,ls,lp) if kind=='lower' else (ur,us,hp)
 result={'passed':bool(passed),'N':N,'R':R,'tUnits':units,'kind':kind,'ratio_bound':ratio,'residual_bound':res,'lower_ratio_bound':lr,'upper_ratio_bound':ur,'lower_residual_bound':ls,'upper_residual_bound':us,'lower_passed':bool(lp),'upper_passed':bool(hp),'C_h_upper':ch,'C_R_lower':down(cl),'C_R_upper':up(cu),'tail_coefficient_used':down(cl) if kind=='lower' else up(cu),'nodes':len(w),'full_unfolded_nodes':(N+1)**2,'maps':len(A),'power_bins':bins,'power_polynomial_ratio_upper':kappa,'gamma_upper':g,'seconds':round(time.time()-tm,3),'witness':Path(path).name}
 print(json.dumps(result),flush=True);return result

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['lower','upper']);ap.add_argument('--units',type=int);ap.add_argument('--N',type=int,default=600);ap.add_argument('--R',type=int,default=400);ap.add_argument('--coarse',type=int);ap.add_argument('--replay',action='store_true');ap.add_argument('--candidate-only',action='store_true');args=ap.parse_args()
 units=args.units if args.units is not None else (1855800 if args.kind=='lower' else 1855848)
 path=HERE/f'endpoint_{args.kind}_N{args.N}_t{units}.npz'
 if not args.replay:path=candidate(units,args.kind,args.coarse or (200 if args.kind=='upper' else 100),args.R,args.N)
 if not args.candidate_only:
  result=verify_endpoint(path);(HERE/f'result_{args.kind}_N{args.N}_t{units}.json').write_text(json.dumps(result,indent=2))
