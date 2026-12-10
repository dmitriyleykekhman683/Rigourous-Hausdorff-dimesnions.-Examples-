"""Full 4D lattice dimension: exact tensor geometry and rigorous actions.
Uses coordinate sign and transverse permutation symmetry, with exact
bitwise-invariant positive witnesses; retained digits remain explicit.
"""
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
 t=arb(fmpq(int(units),1000000));p=2*t;r=arb(R);rho=arb(7).sqrt()/2;assert units>2000000 and R>2
 ch=7*t*(2*t+1)/16/N**2*(arb(28).sqrt()*t/N).exp()
 def lu(m):
  c=arb(m).sqrt()/2;om=4*arb.pi() if m==3 else 2*arb.pi()**2
  return om/(p-m)*((m-p)*(r+c).log()-p*(1+c/(r+c)).log()).exp(),om/(p-m)*((m-p)*(r-c).log()-p*(1-c/(r-c)).log()).exp()
 l3,u3=lu(3);l4,u4=lu(4);sl=(l4-u3)/2;su=(u4-l3)/2
 if sl<0:sl=arb(0)
 else:assert sl>=0
 cl=(-arb(7).sqrt()*t/(r-rho)-p*(1+rho/r).log()).exp()*sl
 cu=( arb(7).sqrt()*t/(r-rho)-p*(1-rho/r).log()).exp()*su
 return ch,cl,cu

def alphabet(R):
 assert isinstance(R,int) and 3<=R<=32
 return np.array([e for e in product(range(1,R),range(-R+1,R),range(-R+1,R),range(-R+1,R)) if sum(x*x for x in e)<R*R],dtype=np.int64)

def grid(N):
 assert isinstance(N,int) and 2<=N<=128 and N%2==0
 ny=N//2;full=(N+1)*(ny+1)**3
 reps=[];nodes=[];mapping=np.empty(full,dtype=np.int32)
 ids={}
 for iz,iw,iv in combinations_with_replacement(range(ny+1),3):
  for ix in range(N+1):
   fullrow=iv*(ny+1)**2*(N+1)+iw*(ny+1)*(N+1)+ix*(ny+1)+iz
   ids[(ix,iz,iw,iv)]=len(reps);reps.append(fullrow);nodes.append((ix,iz,iw,iv))
 for iv,iw,ix,iy in product(range(ny+1),range(ny+1),range(N+1),range(ny+1)):
  a,b,c=sorted((iy,iw,iv));row=iv*(ny+1)**2*(N+1)+iw*(ny+1)*(N+1)+ix*(ny+1)+iy
  mapping[row]=ids[(ix,a,b,c)]
 assert len(reps)==(N+1)*math.comb(ny+3,3)
 T=mapping.reshape((ny+1,ny+1,N+1,ny+1))
 assert np.array_equal(T,T.swapaxes(1,3)) and np.array_equal(T,T.swapaxes(0,3))
 assert np.array_equal(mapping[np.array(reps,dtype=np.int64)],np.arange(len(reps)))
 return np.array(reps,dtype=np.int64),np.array(nodes,dtype=np.int64),mapping

@njit(cache=True)
def geom(row,e,N):
 ny=N//2;iy=row%(ny+1);q=row//(ny+1);ix=q%(N+1);q//=N+1;iz=q%(ny+1);iv=q//(ny+1)
 dx=ix+N*e[0];dy=iy+N*e[1];dz=iz+N*e[2];dv=iv+N*e[3]
 den=dx*dx+dy*dy+dz*dz+dv*dv
 u=N*N*dx;y=N*N*abs(dy);z=N*N*abs(dz);v=N*N*abs(dv)
 i=min(u//den,N-1);j=min(y//den,ny-1);k=min(z//den,ny-1);l=min(v//den,ny-1)
 r=u-i*den;s=y-j*den;t=z-k*den;h=v-l*den
 assert 0<=i<N and 0<=j<ny and 0<=k<ny and 0<=l<ny
 assert 0<=r<=den and 0<=s<=den and 0<=t<=den and 0<=h<=den
 return den,i,j,k,l,r,s,t,h

@njit(cache=True,parallel=True)
def row_counts(A,N,reps,mapping):
 ny=N//2;nd=len(reps);out=np.zeros(nd,np.int64)
 for block in prange(16):
  seen=np.full(nd,-1,np.int64)
  for row in range(block*nd//16,(block+1)*nd//16):
   count=0
   for d in range(len(A)):
    den,i,j,k,l,r,s,t,h=geom(reps[row],A[d],N)
    for a in range(2):
     for b in range(2):
      for c in range(2):
       for e in range(2):
        col=mapping[(l+e)*(ny+1)**2*(N+1)+(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b]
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
    den,i,j,k,l,r,s,t,h=geom(reps[row],A[d],N)
    x=r/den;y=s/den;z=t/den;v=h/den;weight=powers[den]
    for a in range(2):
     hx=x if a else 1-x
     for b in range(2):
      hy=y if b else 1-y
      for c in range(2):
       hz=z if c else 1-z
       for e in range(2):
        hv=v if e else 1-v
        col=mapping[(l+e)*(ny+1)**2*(N+1)+(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b]
        if seen[col]!=row:seen[col]=row;touched[count]=col;count+=1;vals[col]=0.0
        vals[col]+=weight*hx*hy*hz*hv
   for k in range(count):
    col=touched[k];cols[ptr[row]+k]=col;data[ptr[row]+k]=vals[col]

def max_den(A,N):
 return max((N*(int(a)+1))**2+(N//2+N*abs(int(b)))**2+(N//2+N*abs(int(c)))**2+(N//2+N*abs(int(d)))**2 for a,b,c,d in A)

def matrix(A,N,units):
 reps,nodes,mapping=grid(N);md=max_den(A,N);powers=np.zeros(md+1);ids=np.arange(N*N,md+1);powers[ids]=(ids/(N*N))**(-units/1e6)
 tm=time.time();counts=row_counts(A,N,reps,mapping);ptr=np.r_[0,counts.cumsum()];print('counts done',N,'nnz',ptr[-1],'seconds',time.time()-tm,flush=True)
 cols=np.empty(ptr[-1],np.int32);data=np.empty(ptr[-1]);fill_csr(A,N,reps,mapping,powers,ptr,cols,data)
 M=csr_matrix((data,cols,ptr),shape=(len(reps),len(reps)));M.sort_indices();return M,nodes,mapping

@njit(cache=True)
def checked_power(powers,den):
 value=powers[den];assert value>0;return value

@njit(cache=True,parallel=True)
def positive_sum(A,N,reps,w,powers):
 ny=N//2;sx=ny+1;sz=(ny+1)*(N+1);sv=sz*(ny+1);out=np.empty(len(reps))
 for row in prange(len(reps)):
  total=0.0
  for d in range(len(A)):
   den,i,j,k,l,r,s,t,h=geom(reps[row],A[d],N)
   ax=(den-r)/den;bx=r/den;ay=(den-s)/den;by=s/den;az=(den-t)/den;bz=t/den;av=(den-h)/den;bv=h/den
   o=l*sv+k*sz+i*sx+j
   y000=ay*w[o]+by*w[o+1];y100=ay*w[o+sx]+by*w[o+sx+1]
   y010=ay*w[o+sz]+by*w[o+sz+1];y110=ay*w[o+sz+sx]+by*w[o+sz+sx+1]
   y001=ay*w[o+sv]+by*w[o+sv+1];y101=ay*w[o+sv+sx]+by*w[o+sv+sx+1]
   y011=ay*w[o+sv+sz]+by*w[o+sv+sz+1];y111=ay*w[o+sv+sz+sx]+by*w[o+sv+sz+sx+1]
   x00=ax*y000+bx*y100;x10=ax*y010+bx*y110;x01=ax*y001+bx*y101;x11=ax*y011+bx*y111
   z0=az*x00+bz*x10;z1=az*x01+bz*x11;value=av*z0+bv*z1
   total+=value*checked_power(powers,den)
  out[row]=total
 return out

def power_table(A,N,units,kind):
 # All integer denominators in range, including unused ones; no guessed support.
 md=max_den(A,N);assert md<2**50 and N**3*(int(np.max(np.abs(A)))+2)<2**50
 powers=np.zeros(md+1);t=arb(fmpq(units,1000000));converter=up if kind=='upper' else down
 for den in range(N*N,md+1):powers[den]=max(0,converter((-t*arb(fmpq(den,N*N)).log()).exp()))
 return powers

def verify_endpoint(path):
 tm=time.time();s=np.load(path,allow_pickle=False);N=int(s['N']);R=int(s['R']);units=int(s['units']);kind=str(s['kind']);v=s['w']
 A=alphabet(R);reps,nodes,mapping=grid(N)
 finite=bool(s['finite']) if 'finite' in s.files else False
 assert len(v)==len(reps) and np.all(np.isfinite(v)) and np.all(v>0)
 w=v[mapping];assert np.array_equal(w[reps],v)
 # w is exactly permutation invariant by construction from canonical nodes.
 C,cl,cu=constants(units,N,R);ch=up(C);assert 0<=ch<1
 p=power_table(A,N,units,kind);nz=p[p>0];md=len(p)-1
 small=arb(2)**-1000;large=arb(2)**900;minw=arb(float(min(w)));minp=arb(float(min(nz)))
 assert arb(1)/(1024*arb(md)**4)>small and minw/(1024*arb(md)**4)>small
 assert minw*minp/(1024*arb(md)**4)>small and minw>small and minp>small
 assert arb(float(max(nz)))<2 and 64*len(A)*arb(float(max(w)))<large
 # 55 nonnegative operations per branch; choose the larger bound 128*A+1024.
 m=128*len(A)+1024;g=up(arb(fmpq(m,2**53-m)));assert 0<g<0.001
 assert ctypes.CDLL(None).fegetround()==0
 print('Rigorous action starting:',kind,'N',N,'R',R,'nodes',len(reps),'maps',len(A),flush=True)
 raw=positive_sum(A,N,reps,w,p);assert np.all(np.isfinite(raw)) and np.all(raw>=0)
 tail=0.0 if finite else (max(0,up(cu)) if kind=='upper' else max(0,down(cl)))
 if kind=='upper':
  raw=np.nextafter(raw/np.nextafter(1-g,-np.inf),np.inf)
  action=np.nextafter(raw/np.nextafter(1-ch,-np.inf),np.inf)
  action=np.nextafter(action+np.nextafter(tail*w[0],np.inf),np.inf)
  ratios=np.nextafter(action/v,np.inf);residual=np.nextafter(action-v,np.inf)
  ratio=float(max(ratios));res=float(max(residual));passed=ratio<1 and res<0
 else:
  raw=np.maximum(0,np.nextafter(raw/np.nextafter(1+g,np.inf),-np.inf))
  action=np.maximum(0,np.nextafter(raw/np.nextafter(1+ch,np.inf),-np.inf))
  action=np.maximum(0,np.nextafter(action+max(0,float(np.nextafter(tail*w[0],-np.inf))),-np.inf))
  ratios=np.nextafter(action/v,-np.inf);residual=np.nextafter(action-v,-np.inf)
  ratio=float(min(ratios));res=float(min(residual));passed=ratio>1 and res>0
 result={'passed':bool(passed),'finite_alphabet':finite,'tail_coefficient_used':tail,'N':N,'R':R,'tUnits':units,'kind':kind,'ratio_bound':ratio,'residual_bound':res,'C_h_upper':ch,'C_R_lower':down(cl),'C_R_upper':up(cu),'representative_nodes':len(reps),'full_folded_nodes':len(w),'maps':len(A),'seconds':round(time.time()-tm,3),'witness':Path(path).name}
 print(json.dumps(result),flush=True);return result


def candidate(units,kind,Nc=12,R=16,Ntarget=28):
 tm=time.time();A=alphabet(R);M,nodes,mapping=matrix(A,Nc,units);ch,cl,cu=constants(units,Ntarget,R)
 M.data/=(1-float(ch)) if kind=='upper' else (1+float(ch));tail=float(cu if kind=='upper' else cl)
 op=LinearOperator(M.shape,matvec=lambda x:M@x+tail*x[0],dtype=float)
 vals,vec=eigs(op,k=1,tol=1e-12,maxiter=500);v=np.abs(vec[:,0]);v/=max(v)
 print('Candidate coarse eigenvalue',kind,units/1e6,float(abs(vals[0])),'seconds',time.time()-tm,flush=True)
 np.savez_compressed(HERE/('coarse_'+kind+'_t%d.npz'%units),N=Nc,R=R,units=units,kind=kind,w=v)
 # Cubic interpolation of the full even, permutation-invariant nodal field;
 # candidate only. The independent action checker trusts none of this step.
 from scipy.interpolate import RegularGridInterpolator
 full=v[mapping].reshape((Nc//2+1,Nc//2+1,Nc+1,Nc//2+1))
 reps2,nodes2,map2=grid(Ntarget);q=nodes2*(Nc/Ntarget)
 coords=np.column_stack([q[:,3],q[:,2],q[:,0],q[:,1]])
 axes=[np.arange(Nc//2+1)]*2+[np.arange(Nc+1),np.arange(Nc//2+1)]
 interp=RegularGridInterpolator(axes,full,method='cubic',solver_args={'rtol':1e-12})
 fine=interp(coords);fine=np.maximum(fine,1e-12);fine/=fine[0]
 path=HERE/('endpoint_'+kind+'_t%d.npz'%units);np.savez_compressed(path,N=Ntarget,R=R,units=units,kind=kind,w=fine)
 return path

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['upper','lower']);ap.add_argument('--units',type=int);ap.add_argument('--N',type=int,default=28);ap.add_argument('--R',type=int,default=16);ap.add_argument('--coarse',type=int,default=12);ap.add_argument('--replay',action='store_true');args=ap.parse_args()
 units=args.units if args.units is not None else (3250000 if args.kind=='upper' else 3180000)
 path=HERE/('endpoint_'+args.kind+'_t%d.npz'%units)
 if not args.replay:path=candidate(units,args.kind,args.coarse,args.R,args.N)
 result=verify_endpoint(path);(HERE/('result_'+args.kind+'_t%d.json'%units)).write_text(json.dumps(result,indent=2))
