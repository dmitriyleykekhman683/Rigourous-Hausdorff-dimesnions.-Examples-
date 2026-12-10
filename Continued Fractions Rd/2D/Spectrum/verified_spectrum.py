"""Verified spectrum arithmetic for HOLOMORPHIC theta_e(z)=1/(z+e).
Exact integer grid geometry; Arb scalar functions; controlled rounding for
nonnegative binary64 sums. Floating matrices/eigenvectors are proposals.
"""
from pathlib import Path
import ctypes,json,math,time
from itertools import product
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigs,LinearOperator
from numba import njit,prange,set_num_threads
from flint import arb,fmpq,ctx
ctx.prec=128
set_num_threads(4)
assert ctypes.CDLL(None).fesetround(0)==0

def Q(e):return (2*e[0]+1)**2+4*e[1]**2

def alphabet(mode,D,cutoff):
    D={tuple(map(int,e)) for e in D};assert all(e[0]>=1 for e in D)
    if mode=='prefix':
        B=math.isqrt(int(cutoff))+1
        assert all(Q(e)<=cutoff for e in D)
        A=[e for e in product(range(1,B//2+1),range(-(B//2),B//2+1)) if Q(e)<=cutoff and e not in D]
    else:
        assert mode=='cofinite';R=int(cutoff)
        assert all(sum(v*v for v in e)<R*R for e in D)
        A=[e for e in product(range(1,R),range(-R+1,R)) if sum(v*v for v in e)<R*R and e not in D]
    A=np.array(sorted(A,key=lambda e:(Q(e),*e)),dtype=np.int64)
    assert len(A)>0 and len(set(map(tuple,A)))==len(A)
    return A

def down(x):
    v=float(np.nextafter(float(x.lower()),-np.inf));assert arb(v)<=x;return v

def up(x):
    v=float(np.nextafter(float(x.upper()),np.inf));assert arb(v)>=x;return v

def scalar_constants(units,N,R=None):
    assert units>0
    t=arb(fmpq(int(units),1000000));p=2*t;h=arb(1)/N
    A=2*t*(2*t+1);B=t*(2*t+1)/2 if units>=1500000 else 2*t
    ch=(A+B)/8*h*h*(arb(10).sqrt()*t*h).exp();cl=arb(0);cu=arb(0)
    if R is not None:
        assert units>1000000 and R>=2
        r=arb(R);rho=arb(5).sqrt()/2
        def lu(m):
            c=arb(m).sqrt()/2;omega=2*arb.pi() if m==2 else arb(2)
            return (omega/(p-m)*((m-p)*(r+c).log()-p*(1+c/(r+c)).log()).exp(),
                    omega/(p-m)*((m-p)*(r-c).log()-p*(1-c/(r-c)).log()).exp())
        l1,u1=lu(1);l2,u2=lu(2);sl=(l2-u1)/2;su=(u2-l1)/2
        if sl<0:sl=arb(0)
        else:assert sl>=0
        assert su>0
        cl=(-arb(5).sqrt()*t/(r-rho)-p*(1+rho/r).log()).exp()*sl
        cu=( arb(5).sqrt()*t/(r-rho)-p*(1-rho/r).log()).exp()*su
    return ch,cl,cu

@njit(cache=True)
def geom(row,e,N):
    ix=row//(N+1);iy=row%(N+1)-N//2
    dx=ix+N*e[0];dy=iy+N*e[1];den=dx*dx+dy*dy
    u=N*N*dx;v=-N*N*dy+(N//2)*den  # HOLOMORPHIC: minus sign!
    i=min(u//den,N-1);j=min(v//den,N-1);r=u-i*den;s=v-j*den
    assert 0<=i<N and 0<=j<N and 0<=r<=den and 0<=s<=den
    return den,i,j,r,s

@njit(cache=True,parallel=True)
def row_counts(A,N):
    nd=(N+1)**2;counts=np.zeros(nd,np.int64)
    for block in prange(16):
        seen=np.full(nd,-1,np.int64)
        for row in range(block*nd//16,(block+1)*nd//16):
            n=0
            for d in range(len(A)):
                den,i,j,r,s=geom(row,A[d],N)
                for a in range(2):
                    for b in range(2):
                        col=(i+a)*(N+1)+j+b
                        if seen[col]!=row:seen[col]=row;n+=1
            counts[row]=n
    return counts

@njit(cache=True,parallel=True)
def fill_csr(A,N,t,ptr,cols,vals):
    nd=(N+1)**2
    for block in prange(16):
        seen=np.full(nd,-1,np.int64);v=np.zeros(nd);touched=np.empty(nd,np.int64)
        for row in range(block*nd//16,(block+1)*nd//16):
            n=0
            for d in range(len(A)):
                den,i,j,r,s=geom(row,A[d],N);weight=(den/(N*N))**(-t)
                x=r/den;y=s/den
                for a in range(2):
                    for b in range(2):
                        col=(i+a)*(N+1)+j+b
                        if seen[col]!=row:seen[col]=row;touched[n]=col;n+=1;v[col]=0.0
                        v[col]+=weight*(x if a else 1-x)*(y if b else 1-y)
            for k in range(n):
                col=touched[k];cols[ptr[row]+k]=col;vals[ptr[row]+k]=v[col]

def matrix(A,N,units):
    counts=row_counts(A,N);ptr=np.r_[0,counts.cumsum()]
    cols=np.empty(ptr[-1],np.int32);vals=np.empty(ptr[-1]);fill_csr(A,N,units/1e6,ptr,cols,vals)
    M=csr_matrix((vals,cols,ptr),shape=(len(counts),len(counts)));M.sort_indices();return M

@njit(cache=True,parallel=True)
def denominator_marks(A,N,maxden):
    nd=(N+1)**2;marks=np.zeros((16,maxden+1),np.uint8)
    for block in prange(16):
        for row in range(block*nd//16,(block+1)*nd//16):
            ix=row//(N+1);iy=row%(N+1)-N//2
            for d in range(len(A)):
                dx=ix+N*A[d,0];dy=iy+N*A[d,1];marks[block,dx*dx+dy*dy]=1
    return marks

def power_table(A,N,units,kind):
    maxden=max((N*(int(a)+1))**2+(N//2+N*abs(int(b)))**2 for a,b in A)
    assert maxden<2**50 and N**3*(int(np.max(np.abs(A)))+2)<2**50
    ids=np.flatnonzero(np.any(denominator_marks(A,N,maxden),axis=0));powers=np.zeros(maxden+1)
    t=arb(fmpq(int(units),1000000));converter=up if kind=='upper' else down
    for den in ids:powers[den]=max(0,converter((-t*arb(fmpq(int(den),N*N)).log()).exp()))
    assert np.all(np.isfinite(powers)) and np.all(powers[ids]>0)
    return powers,len(ids)

@njit(cache=True)
def checked_power(powers,den):
    v=powers[den];assert v>0;return v

@njit(cache=True,parallel=True)
def positive_sum(A,N,w,powers):
    out=np.empty(len(w))
    for row in prange(len(w)):
        total=0.0
        for d in range(len(A)):
            den,i,j,r,s=geom(row,A[d],N);val=0.0
            for a in range(2):
                hx=(r if a else den-r)/den
                for b in range(2):
                    hy=(s if b else den-s)/den;col=(i+a)*(N+1)+j+b
                    val+=hx*hy*w[col]
            total+=val*checked_power(powers,den)
        out[row]=total
    return out

def verified_action(A,N,w,powers,chU,tail,upper):
    nonzero=powers[powers>0];assert len(nonzero)>0
    d=len(powers)-1;small=arb(2)**-1000;large=arb(2)**900
    minw=arb(float(min(w)));minp=arb(float(min(nonzero)))
    assert minw>small and minp>small and arb(1)/d>small
    assert arb(1)/(256*arb(d)**2)>small and minw/(256*arb(d)**2)>small
    assert minw*minp/(256*arb(d)**2)>small
    assert arb(float(max(nonzero)))<2 and 32*len(A)*arb(float(max(w)))<large
    # At most 20 nonnegative floating operations per branch; use 64*A+1024.
    m=64*len(A)+1024;g=up(arb(fmpq(m,2**53-m)));assert 0<g<0.001
    assert ctypes.CDLL(None).fegetround()==0
    raw=positive_sum(A,N,w,powers);assert np.all(np.isfinite(raw)) and np.all(raw>=0)
    origin=N//2
    if upper:
        raw=np.nextafter(raw/np.nextafter(1-g,-np.inf),np.inf)
        action=np.nextafter(raw/np.nextafter(1-chU,-np.inf),np.inf)
        action=np.nextafter(action+np.nextafter(tail*w[origin],np.inf),np.inf)
        return np.nextafter(action/w,np.inf),np.nextafter(action-w,np.inf)
    raw=np.maximum(0,np.nextafter(raw/np.nextafter(1+g,np.inf),-np.inf))
    action=np.maximum(0,np.nextafter(raw/np.nextafter(1+chU,np.inf),-np.inf))
    action=np.maximum(0,np.nextafter(action+max(0,float(np.nextafter(tail*w[origin],-np.inf))),-np.inf))
    return np.nextafter(action/w,-np.inf),np.nextafter(action-w,-np.inf)

def verify_endpoint(path):
    tm=time.time();s=np.load(path,allow_pickle=False)
    N=int(s['N']);units=int(s['units']);mode=str(s['mode']);D=s['D'].tolist();cutoff=int(s['cutoff']);kind=str(s['kind']);w=s['w']
    assert 2<=N<=256 and N%2==0 and len(w)==(N+1)**2 and np.all(np.isfinite(w)) and np.all(w>0)
    A=alphabet(mode,D,cutoff);assert 0<len(A)<=200000
    ch,cl,cu=scalar_constants(units,N,cutoff if mode=='cofinite' else None);chU=up(ch);assert 0<=chU<1
    powers,nvalues=power_table(A,N,units,kind)
    tail=max(0,up(cu)) if kind=='upper' else max(0,down(cl))
    ratios,residuals=verified_action(A,N,w,powers,chU,tail,kind=='upper')
    assert np.all(np.isfinite(ratios)) and np.all(np.isfinite(residuals))
    bound=float(max(ratios) if kind=='upper' else min(ratios));res=float(max(residuals) if kind=='upper' else min(residuals))
    passed=bound<1 and res<0 if kind=='upper' else bound>1 and res>0
    result={'passed':bool(passed),'mode':mode,'kind':kind,'tUnits':units,'N':N,'maps':len(A),'nodes':len(w),'cutoff':cutoff,'D':D,'ratio_bound':bound,'residual_bound':res,'C_h_upper':chU,'tail_bound':tail,'power_values':nvalues,'witness':Path(path).name,'seconds':round(time.time()-tm,3)}
    print('VERIFIED ACTION',json.dumps(result),flush=True);return result

def endpoint(spec,units,N,path):
    A=alphabet(spec['mode'],spec['D'],spec['cutoff']);kind=spec['kind'];R=spec['cutoff'] if spec['mode']=='cofinite' else None
    print('Candidate',kind,spec['mode'],'t',units/1e6,'N',N,'maps',len(A),flush=True)
    ch,cl,cu=scalar_constants(units,N,R);assert up(ch)<1
    M=matrix(A,N,units);M.data/=(1-float(ch)) if kind=='upper' else (1+float(ch))
    tail=float(cu if kind=='upper' else cl);origin=N//2
    op=LinearOperator(M.shape,matvec=lambda x:M@x+tail*x[origin],dtype=float)
    _,v=eigs(op,k=1,tol=1e-12,maxiter=500);w=np.abs(v[:,0]);w=np.maximum(w/max(w),1e-15)
    ratios=(M@w+tail*w[origin])/w;bound=float(max(ratios) if kind=='upper' else min(ratios));del M
    print('Floating ratio',bound,flush=True)
    if not(bound<1-1e-7 if kind=='upper' else bound>1+1e-7):return {'passed':False,'floating_ratio':bound}
    np.savez_compressed(path,N=N,units=units,mode=spec['mode'],D=np.array(spec['D'],dtype=np.int64).reshape(-1,2),cutoff=spec['cutoff'],kind=kind,w=w)
    return verify_endpoint(path)
