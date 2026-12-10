"""5D full lattice: exact tensor geometry, Arb powers, verified positive sums."""
from pathlib import Path
from itertools import combinations_with_replacement, permutations
import math,time,json,ctypes
import numpy as np
from scipy.sparse import csr_matrix,save_npz,load_npz
from scipy.sparse.linalg import eigs,LinearOperator
from numba import njit,prange,set_num_threads
from flint import arb,fmpq,ctx
ctx.prec=128
set_num_threads(4)
assert ctypes.CDLL(None).fesetround(0)==0
HERE=Path(__file__).resolve().parent

def down(x):
 v=float(np.nextafter(float(x.lower()),-np.inf));assert arb(v)<=x;return v

def up(x):
 v=float(np.nextafter(float(x.upper()),np.inf));assert arb(v)>=x;return v

def constants(units,N,R):
 assert isinstance(units,int) and units>2500000 and isinstance(R,int) and R>=3
 t=arb(fmpq(units,1000000));p=2*t;r=arb(R);rho=arb(2).sqrt()
 ch=t*(2*t+1)/2/N**2*(arb(40).sqrt()*t/N).exp()
 def lu(m):
  c=arb(m).sqrt()/2;om=2*arb.pi()**(arb(m)/2)/arb(fmpq(m,2)).gamma()
  return om/(p-m)*(r+c)**(m-p)*(1+c/(r+c))**(-p),om/(p-m)*(r-c)**(m-p)*(1-c/(r-c))**(-p)
 l4,u4=lu(4);l5,u5=lu(5);sl=(l5-u4)/2;su=(u5-l4)/2
 if sl<0:sl=arb(0)
 else:assert sl>=0
 assert su>0
 cl=(-arb(8).sqrt()*t/(r-rho)).exp()*(1+rho/r)**(-p)*sl
 cu=(arb(8).sqrt()*t/(r-rho)).exp()*(1-rho/r)**(-p)*su
 return ch,cl,cu

@njit(cache=True)
def _alphabet(R):
 count=0
 for a in range(1,R):
  for b in range(-R+1,R):
   for c in range(-R+1,R):
    q=a*a+b*b+c*c
    if q>=R*R:continue
    for d in range(-R+1,R):
     z=q+d*d
     if z>=R*R:continue
     for e in range(-R+1,R):
      if z+e*e<R*R:count+=1
 out=np.empty((count,5),np.int64);i=0
 for a in range(1,R):
  for b in range(-R+1,R):
   for c in range(-R+1,R):
    q=a*a+b*b+c*c
    if q>=R*R:continue
    for d in range(-R+1,R):
     z=q+d*d
     if z>=R*R:continue
     for e in range(-R+1,R):
      if z+e*e<R*R:
       out[i,0]=a;out[i,1]=b;out[i,2]=c;out[i,3]=d;out[i,4]=e;i+=1
 assert i==count
 return out

def alphabet(R):
 assert isinstance(R,int) and 3<=R<=24
 return _alphabet(R)

def grid(N):
 assert isinstance(N,int) and 2<=N<=64 and N%2==0
 q=N//2+1;tuples=list(combinations_with_replacement(range(q),4));nc=len(tuples)
 assert nc==math.comb(N//2+4,4)
 lookup=np.full((q,q,q,q),-1,np.int32)
 for k,t in enumerate(tuples):
  for v in set(permutations(t)):lookup[v]=k
 assert np.all(lookup>=0)
 for ax in [1,2,3]:assert np.array_equal(lookup,lookup.swapaxes(0,ax))
 mapping=(np.arange(N+1,dtype=np.int32)[:,None]*nc+lookup.ravel()[None,:]).ravel()
 nodes=np.array([(x,*t) for x in range(N+1) for t in tuples],dtype=np.int64)
 reps=((((nodes[:,0]*q+nodes[:,1])*q+nodes[:,2])*q+nodes[:,3])*q+nodes[:,4])
 assert np.array_equal(mapping[reps],np.arange(len(reps)))
 return reps,nodes,mapping

@njit(cache=True)
def geom(node,e,N):
 m=N//2
 x=node[0]+N*e[0];y=node[1]+N*e[1];z=node[2]+N*e[2];v=node[3]+N*e[3];w=node[4]+N*e[4]
 den=x*x+y*y+z*z+v*v+w*w
 a=N*N*x;b=N*N*abs(y);c=N*N*abs(z);d=N*N*abs(v);f=N*N*abs(w)
 i=min(a//den,N-1);j=min(b//den,m-1);k=min(c//den,m-1);l=min(d//den,m-1);p=min(f//den,m-1)
 r=a-i*den;s=b-j*den;t=c-k*den;u=d-l*den;v=f-p*den
 assert 0<=i<N and 0<=j<m and 0<=k<m and 0<=l<m and 0<=p<m
 assert 0<=r<=den and 0<=s<=den and 0<=t<=den and 0<=u<=den and 0<=v<=den
 return den,i,j,k,l,p,r,s,t,u,v

@njit(cache=True,parallel=True)
def row_counts(A,N,nodes,mapping):
 q=N//2+1;nd=len(nodes);out=np.zeros(nd,np.int64)
 for block in prange(16):
  seen=np.full(nd,-1,np.int64)
  for row in range(block*nd//16,(block+1)*nd//16):
   count=0
   for digit in range(len(A)):
    den,i,j,k,l,p,r,s,t,u,v=geom(nodes[row],A[digit],N)
    for a in range(2):
     for b in range(2):
      for c in range(2):
       for d in range(2):
        for e in range(2):
         col=mapping[((((i+a)*q+j+b)*q+k+c)*q+l+d)*q+p+e]
         if seen[col]!=row:seen[col]=row;count+=1
   out[row]=count
 return out

@njit(cache=True,parallel=True)
def fill_csr(A,N,nodes,mapping,powers,ptr,cols,data):
 q=N//2+1;nd=len(nodes)
 for block in prange(16):
  seen=np.full(nd,-1,np.int64);vals=np.zeros(nd);touched=np.empty(nd,np.int64)
  for row in range(block*nd//16,(block+1)*nd//16):
   count=0
   for digit in range(len(A)):
    den,i,j,k,l,p,r,s,t,u,v=geom(nodes[row],A[digit],N)
    x=r/den;y=s/den;z=t/den;h=u/den;w=v/den;weight=powers[den]
    for a in range(2):
     aa=x if a else 1-x
     for b in range(2):
      bb=y if b else 1-y
      for c in range(2):
       cc=z if c else 1-z
       for d in range(2):
        dd=h if d else 1-h
        for e in range(2):
         ee=w if e else 1-w
         col=mapping[((((i+a)*q+j+b)*q+k+c)*q+l+d)*q+p+e]
         if seen[col]!=row:seen[col]=row;touched[count]=col;count+=1;vals[col]=0
         vals[col]+=weight*aa*bb*cc*dd*ee
   for k in range(count):
    col=touched[k];cols[ptr[row]+k]=col;data[ptr[row]+k]=vals[col]

def max_den(A,N):
 # A conservative exact integer bound covering every node and digit.
 r=int(np.max(np.abs(A)));return (N*(r+1))**2+4*(N*(2*r+1)//2)**2

def matrix(A,N,units):
 reps,nodes,mapping=grid(N);md=max_den(A,N)
 powers=np.zeros(md+1);ids=np.arange(N*N,md+1);powers[ids]=(ids/(N*N))**(-units/1e6)
 tm=time.time();counts=row_counts(A,N,nodes,mapping);ptr=np.r_[0,counts.cumsum()]
 print('Candidate sparsity',len(nodes),'nodes',len(A),'digits',int(ptr[-1]),'entries',round(time.time()-tm,2),'seconds',flush=True)
 cols=np.empty(ptr[-1],np.int32);data=np.empty(ptr[-1]);fill_csr(A,N,nodes,mapping,powers,ptr,cols,data)
 M=csr_matrix((data,cols,ptr),shape=(len(nodes),len(nodes)));M.sort_indices();return M,nodes,mapping

@njit(cache=True)
def checked_power(powers,den):
 value=powers[den];assert value>0;return value

@njit(cache=True,parallel=True)
def positive_sum(A,N,nodes,w,powers):
 q=N//2+1;out=np.empty(len(nodes))
 for row in prange(len(nodes)):
  total=0.0
  for digit in range(len(A)):
   den,i,j,k,l,p,r,s,t,u,v=geom(nodes[row],A[digit],N)
   lo0=(den-r)/den;hi0=r/den;lo1=(den-s)/den;hi1=s/den
   lo2=(den-t)/den;hi2=t/den;lo3=(den-u)/den;hi3=u/den;lo4=(den-v)/den;hi4=v/den
   o=((((i*q+j)*q+k)*q+l)*q+p)
   v0=lo4*w[o]+hi4*w[o+1]
   v1=lo4*w[o+q]+hi4*w[o+q+1]
   v2=lo3*v0+hi3*v1
   v3=lo4*w[o+q**2]+hi4*w[o+q**2+1]
   v4=lo4*w[o+q**2+q]+hi4*w[o+q**2+q+1]
   v5=lo3*v3+hi3*v4
   v6=lo2*v2+hi2*v5
   v7=lo4*w[o+q**3]+hi4*w[o+q**3+1]
   v8=lo4*w[o+q**3+q]+hi4*w[o+q**3+q+1]
   v9=lo3*v7+hi3*v8
   v10=lo4*w[o+q**3+q**2]+hi4*w[o+q**3+q**2+1]
   v11=lo4*w[o+q**3+q**2+q]+hi4*w[o+q**3+q**2+q+1]
   v12=lo3*v10+hi3*v11
   v13=lo2*v9+hi2*v12
   v14=lo1*v6+hi1*v13
   v15=lo4*w[o+q**4]+hi4*w[o+q**4+1]
   v16=lo4*w[o+q**4+q]+hi4*w[o+q**4+q+1]
   v17=lo3*v15+hi3*v16
   v18=lo4*w[o+q**4+q**2]+hi4*w[o+q**4+q**2+1]
   v19=lo4*w[o+q**4+q**2+q]+hi4*w[o+q**4+q**2+q+1]
   v20=lo3*v18+hi3*v19
   v21=lo2*v17+hi2*v20
   v22=lo4*w[o+q**4+q**3]+hi4*w[o+q**4+q**3+1]
   v23=lo4*w[o+q**4+q**3+q]+hi4*w[o+q**4+q**3+q+1]
   v24=lo3*v22+hi3*v23
   v25=lo4*w[o+q**4+q**3+q**2]+hi4*w[o+q**4+q**3+q**2+1]
   v26=lo4*w[o+q**4+q**3+q**2+q]+hi4*w[o+q**4+q**3+q**2+q+1]
   v27=lo3*v25+hi3*v26
   v28=lo2*v24+hi2*v27
   v29=lo1*v21+hi1*v28
   v30=lo0*v14+hi0*v29
   total+=v30*checked_power(powers,den)
  out[row]=total
 return out

def power_table(A,N,units,kind):
 md=max_den(A,N);assert md<2**50 and N**3*(int(np.max(np.abs(A)))+2)<2**50
 t=arb(fmpq(units,1000000));converter=up if kind=='upper' else down;p=np.zeros(md+1)
 for den in range(N*N,md+1):p[den]=max(0,converter((-t*arb(fmpq(den,N*N)).log()).exp()))
 return p

def bounded_action(A,N,nodes,w,powers,ch,tail,upper):
 nz=powers[powers>0];md=len(powers)-1;small=arb(2)**-1000;large=arb(2)**900
 minw=arb(float(min(w)));minp=arb(float(min(nz)))
 assert arb(1)/(1024*arb(md)**5)>small and minw/(1024*arb(md)**5)>small
 assert minw*minp/(1024*arb(md)**5)>small and minw>small and minp>small
 assert arb(float(max(nz)))<2 and 128*len(A)*arb(float(max(w)))<large
 # Ten coordinate divisions, 31 nested three-operation interpolations,
 # one power multiplication and one accumulation: 105 nonnegative ops/branch.
 m=256*len(A)+2048;assert m<2**53;g=up(arb(fmpq(m,2**53-m)));assert 0<g<0.001
 assert ctypes.CDLL(None).fegetround()==0
 raw=positive_sum(A,N,nodes,w,powers);assert np.all(np.isfinite(raw)) and np.all(raw>=0)
 if upper:
  raw=np.nextafter(raw/np.nextafter(1-g,-np.inf),np.inf)
  action=np.nextafter(raw/np.nextafter(1-ch,-np.inf),np.inf)
  action=np.nextafter(action+np.nextafter(tail*w[0],np.inf),np.inf)
 else:
  raw=np.maximum(0,np.nextafter(raw/np.nextafter(1+g,np.inf),-np.inf))
  action=np.maximum(0,np.nextafter(raw/np.nextafter(1+ch,np.inf),-np.inf))
  action=np.maximum(0,np.nextafter(action+max(0,float(np.nextafter(tail*w[0],-np.inf))),-np.inf))
 return action,g

def verify_endpoint(path):
 tm=time.time()
 with np.load(path,allow_pickle=False) as s:
  N=int(s['N']);R=int(s['R']);units=int(s['units']);kind=str(s['kind']);v=s['w'].copy()
 assert kind in ['upper','lower']
 A=alphabet(R);reps,nodes,mapping=grid(N)
 assert len(v)==len(reps) and np.all(np.isfinite(v)) and np.all(v>0)
 w=v[mapping];assert np.array_equal(w[reps],v)
 C,cl,cu=constants(units,N,R);ch=up(C);assert 0<=ch<1
 powers=power_table(A,N,units,kind);tail=max(0,up(cu)) if kind=='upper' else max(0,down(cl))
 print('Rigorous 5D action:',kind,'N',N,'R',R,'nodes',len(nodes),'maps',len(A),flush=True)
 action,g=bounded_action(A,N,nodes,w,powers,ch,tail,kind=='upper')
 if kind=='upper':
  ratio=float(max(np.nextafter(action/v,np.inf)));res=float(max(np.nextafter(action-v,np.inf)));passed=ratio<1 and res<0
 else:
  ratio=float(min(np.nextafter(action/v,-np.inf)));res=float(min(np.nextafter(action-v,-np.inf)));passed=ratio>1 and res>0
 result={'passed':bool(passed),'dimension':5,'N':N,'R':R,'tUnits':units,'kind':kind,'ratio_bound':ratio,'residual_bound':res,'C_h_upper':ch,'C_R_lower':max(0,down(cl)),'C_R_upper':up(cu),'tail_coefficient_used':tail,'gamma_upper':g,'representative_nodes':len(reps),'full_folded_nodes':len(w),'maps':len(A),'seconds':round(time.time()-tm,3),'witness':Path(path).name}
 print(json.dumps(result),flush=True);return result

def candidate(units,kind,Nc=8,R=14,Ntarget=20):
 tm=time.time();cache=HERE/('candidate_matrix_N%d_R%d_t%d.npz'%(Nc,R,units))
 if cache.exists():
  M=load_npz(cache);_,nodes,mapping=grid(Nc)
 else:
  A=alphabet(R);M,nodes,mapping=matrix(A,Nc,units);save_npz(cache,M)
 ch,cl,cu=constants(units,Ntarget,R)
 M.data/=(1-float(ch)) if kind=='upper' else (1+float(ch))
 tail=float(cu if kind=='upper' else cl)
 op=LinearOperator(M.shape,matvec=lambda x:M@x+tail*x[0],dtype=float)
 vals,vec=eigs(op,k=1,tol=1e-12,maxiter=500);v=np.abs(vec[:,0]);v/=v[0]
 print('Candidate eigenvalue',kind,units/1e6,float(abs(vals[0])),'seconds',round(time.time()-tm,2),flush=True)
 from scipy.interpolate import RegularGridInterpolator
 full=v[mapping].reshape((Nc+1,)+(Nc//2+1,)*4)
 reps2,nodes2,map2=grid(Ntarget);coords=nodes2*(Nc/Ntarget)
 interp=RegularGridInterpolator([np.arange(Nc+1)]+[np.arange(Nc//2+1)]*4,full,method='cubic',solver_args={'rtol':1e-12})
 fine=interp(coords);fine=np.maximum(fine,1e-12);fine/=fine[0]
 path=HERE/('endpoint_'+kind+'_N%d_R%d_t%d.npz'%(Ntarget,R,units))
 np.savez_compressed(path,N=Ntarget,R=R,units=units,kind=kind,w=fine)
 return path

if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('kind',choices=['upper','lower']);ap.add_argument('--units',type=int);ap.add_argument('--N',type=int);ap.add_argument('--R',type=int);ap.add_argument('--coarse',type=int,default=8);ap.add_argument('--candidate-only',action='store_true');ap.add_argument('--replay',action='store_true');args=ap.parse_args()
 args.N=args.N if args.N is not None else (20 if args.kind=='upper' else 24)
 args.R=args.R if args.R is not None else (14 if args.kind=='upper' else 8)
 units=args.units if args.units is not None else (3900000 if args.kind=='upper' else 3700000)
 path=HERE/('endpoint_'+args.kind+'_N%d_R%d_t%d.npz'%(args.N,args.R,units))
 if not args.replay:path=candidate(units,args.kind,args.coarse,args.R,args.N)
 if not args.candidate_only:
  result=verify_endpoint(path);(HERE/('result_'+args.kind+'_t%d.json'%units)).write_text(json.dumps(result,indent=2)+'\n')
