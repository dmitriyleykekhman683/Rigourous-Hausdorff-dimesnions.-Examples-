"""Verified full 3D continued-fraction dimension with y/z permutation symmetry."""
from pathlib import Path
from itertools import product,combinations_with_replacement
import math,time,json,ctypes
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigs,LinearOperator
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
 t=arb(fmpq(int(units),1000000));p=2*t;r=arb(R);rho=arb(6).sqrt()/2;assert units>1500000 and R>=2
 ch=3*t*(2*t+1)/8/N**2*(arb(18).sqrt()*t/N).exp()
 def lu(m):
  c=arb(m).sqrt()/2;om=2*arb.pi() if m==2 else 4*arb.pi()
  return om/(p-m)*((m-p)*(r+c).log()-p*(1+c/(r+c)).log()).exp(),om/(p-m)*((m-p)*(r-c).log()-p*(1-c/(r-c)).log()).exp()
 l2,u2=lu(2);l3,u3=lu(3);sl=(l3-u2)/2;su=(u3-l2)/2
 if sl<0:sl=arb(0)
 else:assert sl>=0
 cl=(-arb(6).sqrt()*t/(r-rho)-p*(1+rho/r).log()).exp()*sl
 cu=( arb(6).sqrt()*t/(r-rho)-p*(1-rho/r).log()).exp()*su
 return ch,cl,cu

def alphabet(R):
 assert isinstance(R,int) and 2<=R<=150
 return np.array([e for e in product(range(1,R),range(-R+1,R),range(-R+1,R)) if sum(x*x for x in e)<R*R],dtype=np.int64)

def grid(N):
 assert isinstance(N,int) and N%2==0 and 2<=N<=256
 ny=N//2;reps=[];nodes=[];ids={};mapping=np.empty((N+1)*(ny+1)**2,np.int32)
 for iy,iz in combinations_with_replacement(range(ny+1),2):
  for ix in range(N+1):
   row=iz*(ny+1)*(N+1)+ix*(ny+1)+iy
   ids[(ix,iy,iz)]=len(reps);reps.append(row);nodes.append((ix,iy,iz))
 for iz,ix,iy in product(range(ny+1),range(N+1),range(ny+1)):
  a,b=sorted((iy,iz));row=iz*(ny+1)*(N+1)+ix*(ny+1)+iy;mapping[row]=ids[(ix,a,b)]
 assert len(reps)==(N+1)*math.comb(ny+2,2)
 T=mapping.reshape((ny+1,N+1,ny+1));assert np.array_equal(T,T.swapaxes(0,2))
 assert np.array_equal(mapping[np.array(reps,dtype=np.int64)],np.arange(len(reps)))
 return np.array(reps,np.int64),np.array(nodes,np.int64),mapping

@njit(cache=True)
def geom_coords(ix,iy,iz,e,N):
 ny=N//2
 dx=ix+N*e[0];dy=iy+N*e[1];dz=iz+N*e[2];den=dx*dx+dy*dy+dz*dz
 u=N*N*dx;y=N*N*abs(dy);z=N*N*abs(dz);inv=1.0/den
 # Floating guesses are repaired using exact integer remainders. Any
 # resulting closed cell is valid; boundary representations agree.
 i=min(int(u*inv),N-1);j=min(int(y*inv),ny-1);k=min(int(z*inv),ny-1)
 r=u-i*den;s=y-j*den;t=z-k*den
 while r<0:i-=1;r+=den
 while r>den:i+=1;r-=den
 while s<0:j-=1;s+=den
 while s>den:j+=1;s-=den
 while t<0:k-=1;t+=den
 while t>den:k+=1;t-=den
 assert 0<=i<N and 0<=j<ny and 0<=k<ny and 0<=r<=den and 0<=s<=den and 0<=t<=den
 return den,i,j,k,r,s,t

@njit(cache=True)
def geom(row,e,N):
 ny=N//2;iy=row%(ny+1);q=row//(ny+1);ix=q%(N+1);iz=q//(N+1)
 return geom_coords(ix,iy,iz,e,N)

@njit(cache=True,parallel=True)
def row_counts(A,N,reps,mapping):
 ny=N//2;nd=len(reps);out=np.zeros(nd,np.int64)
 for block in prange(16):
  seen=np.full(nd,-1,np.int64)
  for row in range(block*nd//16,(block+1)*nd//16):
   count=0
   for d in range(len(A)):
    den,i,j,k,r,s,t=geom(reps[row],A[d],N)
    for a in range(2):
     for b in range(2):
      for c in range(2):
       col=mapping[(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b]
       if seen[col]!=row:seen[col]=row;count+=1
   out[row]=count
 return out

@njit(cache=True,parallel=True)
def fill_csr(A,N,reps,mapping,powers,ptr,cols,data):
 ny=N//2;nd=len(reps)
 for block in prange(16):
  seen=np.full(nd,-1,np.int64);vals=np.zeros(nd);touched=np.empty(nd,np.int64)
  for row in range(block*nd//16,(block+1)*nd//16):
   count=0
   for d in range(len(A)):
    den,i,j,k,r,s,t=geom(reps[row],A[d],N);x=r/den;y=s/den;z=t/den;weight=powers[den]
    for a in range(2):
     hx=x if a else 1-x
     for b in range(2):
      hy=y if b else 1-y
      for c in range(2):
       hz=z if c else 1-z
       col=mapping[(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b]
       if seen[col]!=row:seen[col]=row;touched[count]=col;count+=1;vals[col]=0.0
       vals[col]+=weight*hx*hy*hz
   for k in range(count):
    col=touched[k];cols[ptr[row]+k]=col;data[ptr[row]+k]=vals[col]

def max_den(A,N):return max((N*(int(a)+1))**2+(N//2+N*abs(int(b)))**2+(N//2+N*abs(int(c)))**2 for a,b,c in A)

def matrix(A,N,units):
 reps,nodes,mapping=grid(N);md=max_den(A,N);p=np.zeros(md+1);ids=np.arange(N*N,md+1);p[ids]=(ids/(N*N))**(-units/1e6)
 tm=time.time();counts=row_counts(A,N,reps,mapping);ptr=np.r_[0,counts.cumsum()];print('Candidate counts',N,'nnz',ptr[-1],'seconds',time.time()-tm,flush=True)
 cols=np.empty(ptr[-1],np.int32);data=np.empty(ptr[-1]);fill_csr(A,N,reps,mapping,p,ptr,cols,data)
 M=csr_matrix((data,cols,ptr),shape=(len(reps),len(reps)));M.sort_indices();return M,nodes,mapping

@njit(cache=True)
def checked_power(powers,den):
 v=powers[den];assert v>0;return v

@njit(cache=True,parallel=True)
def positive_sum(A,N,reps,w,powers):
 ny=N//2;sx=ny+1;sz=(ny+1)*(N+1);out=np.empty(len(reps))
 for row in prange(len(reps)):
  total=0.0;node=reps[row];iy=node%(ny+1);q=node//(ny+1);ix=q%(N+1);iz=q//(N+1)
  for d in range(len(A)):
   den,i,j,k,r,s,t=geom_coords(ix,iy,iz,A[d],N);inv=1.0/den
   ax=(den-r)*inv;bx=r*inv;ay=(den-s)*inv;by=s*inv;az=(den-t)*inv;bz=t*inv
   o=k*sz+i*sx+j
   y00=ay*w[o]+by*w[o+1];y10=ay*w[o+sx]+by*w[o+sx+1]
   y01=ay*w[o+sz]+by*w[o+sz+1];y11=ay*w[o+sz+sx]+by*w[o+sz+sx+1]
   x0=ax*y00+bx*y10;x1=ax*y01+bx*y11;v=az*x0+bz*x1
   total+=v*checked_power(powers,den)
  out[row]=total
 return out

def power_table(A,N,units,kind):
 # Positive binomial expansion about each bin's upper endpoint.
 # Degree seven; the remainder is bounded by a geometric series.
 md=max_den(A,N);assert md<2**50 and N**3*(int(np.max(np.abs(A)))+2)<2**50
 t=arb(fmpq(int(units),1000000));coeff=[arb(1)]
 for k in range(1,9):coeff.append(coeff[-1]*(t+k-1)/k)
 cs=[up(x) if kind=='upper' else max(0,down(x)) for x in coeff]
 powers=np.zeros(md+1);a=N*N;bins=0
 while a<=md:
  b=min(md,a+max(1,a//100));d=np.arange(a,b+1,dtype=np.int64)
  z=(b-d)/b
  if kind=='upper':z=np.nextafter(z,np.inf)
  else:z=np.maximum(0,np.nextafter(z,-np.inf))
  poly=np.full(len(d),cs[7])
  for k in range(6,-1,-1):
   if kind=='upper':poly=np.nextafter(np.nextafter(poly*z,np.inf)+cs[k],np.inf)
   else:poly=np.maximum(0,np.nextafter(np.maximum(0,np.nextafter(poly*z,-np.inf))+cs[k],-np.inf))
  f=(-t*arb(fmpq(b,N*N)).log()).exp()
  if kind=='upper':
   zm=arb(fmpq(b-a,b));ratio=(t+8)/9*zm;assert ratio<1
   rem=coeff[8]*zm**8/(1-ratio)
   poly=np.nextafter(poly+up(rem),np.inf);powers[d]=np.nextafter(poly*up(f),np.inf)
  else:powers[d]=np.maximum(0,np.nextafter(poly*max(0,down(f)),-np.inf))
  a=b+1;bins+=1
 assert np.all(np.isfinite(powers)) and np.all(powers[N*N:]>0)
 return powers,bins

def verify_endpoint(path):
 tm=time.time();s=np.load(path,allow_pickle=False);N=int(s['N']);R=int(s['R']);units=int(s['units']);kind=str(s['kind']);v=s['w']
 finite=bool(s['finite']) if 'finite' in s.files else False
 A=alphabet(R);reps,nodes,mapping=grid(N);assert len(v)==len(reps) and np.all(np.isfinite(v)) and np.all(v>0)
 w=v[mapping];C,cl,cu=constants(units,N,R);ch=up(C);assert 0<=ch<1
 powers,bins=power_table(A,N,units,kind);nz=powers[powers>0];md=len(powers)-1
 small=arb(2)**-1000;large=arb(2)**900;minw=arb(float(min(w)));minp=arb(float(min(nz)))
 assert arb(1)/(512*arb(md)**3)>small and minw/(512*arb(md)**3)>small
 assert minw*minp/(512*arb(md)**3)>small and minw>small and minp>small
 assert arb(float(max(nz)))<2 and 64*len(A)*arb(float(max(w)))<large
 # 30 operations per branch, including a rounded reciprocal; the cell
 # guesses do not enter the error model because integer repairs are exact.
 m=96*len(A)+1024;g=up(arb(fmpq(m,2**53-m)));assert 0<g<0.001
 assert ctypes.CDLL(None).fegetround()==0
 print('Rigorous action',kind,'t',units/1e6,'N',N,'R',R,'nodes',len(reps),'maps',len(A),flush=True)
 raw=positive_sum(A,N,reps,w,powers);assert np.all(np.isfinite(raw)) and np.all(raw>=0)
 tail=0.0 if finite else (max(0,up(cu)) if kind=='upper' else max(0,down(cl)))
 if kind=='upper':
  raw=np.nextafter(raw/np.nextafter(1-g,-np.inf),np.inf)
  action=np.nextafter(raw/np.nextafter(1-ch,-np.inf),np.inf)
  action=np.nextafter(action+np.nextafter(tail*w[0],np.inf),np.inf)
  ratios=np.nextafter(action/v,np.inf);residual=np.nextafter(action-v,np.inf);ratio=float(max(ratios));res=float(max(residual));passed=ratio<1 and res<0
 else:
  raw=np.maximum(0,np.nextafter(raw/np.nextafter(1+g,np.inf),-np.inf))
  action=np.maximum(0,np.nextafter(raw/np.nextafter(1+ch,np.inf),-np.inf))
  action=np.maximum(0,np.nextafter(action+max(0,float(np.nextafter(tail*w[0],-np.inf))),-np.inf))
  ratios=np.nextafter(action/v,-np.inf);residual=np.nextafter(action-v,-np.inf);ratio=float(min(ratios));res=float(min(residual));passed=ratio>1 and res>0
 result={'passed':bool(passed),'finite_alphabet':finite,'N':N,'R':R,'tUnits':units,'kind':kind,'ratio_bound':ratio,'residual_bound':res,'C_h_upper':ch,'C_R_lower':down(cl),'C_R_upper':up(cu),'tail_coefficient_used':tail,'representative_nodes':len(reps),'full_folded_nodes':len(w),'maps':len(A),'power_bins':bins,'seconds':round(time.time()-tm,3),'witness':Path(path).name}
 print(json.dumps(result),flush=True);return result

def candidate(units,kind,Nc=40,R=50,Ntarget=96):
 tm=time.time();A=alphabet(R);M,nodes,mapping=matrix(A,Nc,units);ch,cl,cu=constants(units,Ntarget,R)
 M.data/=(1-float(ch)) if kind=='upper' else (1+float(ch));tail=float(cu if kind=='upper' else cl)
 op=LinearOperator(M.shape,matvec=lambda x:M@x+tail*x[0],dtype=float)
 vals,vec=eigs(op,k=1,tol=1e-12,maxiter=500);v=abs(vec[:,0]);v/=v[0]
 print('Coarse candidate eigenvalue',kind,units/1e6,float(abs(vals[0])),'seconds',time.time()-tm,flush=True)
 np.savez_compressed(HERE/('coarse_'+kind+'_t%d.npz'%units),N=Nc,R=R,units=units,kind=kind,w=v)
 from scipy.interpolate import RegularGridInterpolator
 full=v[mapping].reshape((Nc//2+1,Nc+1,Nc//2+1));reps2,nodes2,map2=grid(Ntarget);q=nodes2*(Nc/Ntarget)
 axes=[np.arange(Nc//2+1),np.arange(Nc+1),np.arange(Nc//2+1)]
 interp=RegularGridInterpolator(axes,full,method='cubic',solver_args={'rtol':1e-12});fine=interp(np.column_stack([q[:,2],q[:,0],q[:,1]]));fine=np.maximum(fine,1e-12);fine/=fine[0]
 path=HERE/('endpoint_'+kind+'_N%d_t%d.npz'%(Ntarget,units));np.savez_compressed(path,N=Ntarget,R=R,units=units,kind=kind,w=fine);return path

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['lower','upper']);ap.add_argument('--units',type=int);ap.add_argument('--N',type=int,default=96);ap.add_argument('--R',type=int,default=50);ap.add_argument('--coarse',type=int,default=40);ap.add_argument('--replay',action='store_true');args=ap.parse_args()
 units=args.units if args.units is not None else (2577350 if args.kind=='lower' else 2578990)
 path=HERE/('endpoint_'+args.kind+'_N%d_t%d.npz'%(args.N,units))
 if not args.replay:path=candidate(units,args.kind,args.coarse,args.R,args.N)
 result=verify_endpoint(path);(HERE/('result_'+args.kind+'_N%d_t%d.json'%(args.N,units))).write_text(json.dumps(result,indent=2))
