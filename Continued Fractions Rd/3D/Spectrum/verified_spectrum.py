"""3D continued-fraction spectrum: candidates and independent verified actions.

Arithmetic certificate: exact int64 rational geometry, Arb scalar functions,
and a proved gamma_m bound for positive binary64 sums, followed by outward
nextafter bounds for scalar comparisons. A slower operationwise outward
checker is also provided. No fast-math. SciPy candidates are never trusted.
"""
from pathlib import Path
import ctypes, json, math, time
from itertools import product
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigs
from numba import njit, prange, set_num_threads
from flint import arb, fmpq, ctx
ctx.prec=128
set_num_threads(4)
assert ctypes.CDLL(None).fesetround(0)==0


def Q(e): return (2*e[0]+1)**2+4*e[1]**2+4*e[2]**2

def alphabet(mode, D, cutoff):
    D={tuple(map(int,e)) for e in D}
    assert all(e[0]>=1 for e in D)
    if mode=='prefix':
        B=math.isqrt(int(cutoff))+1
        assert all(Q(e)<=cutoff for e in D)
        A=[e for e in product(range(1,B//2+1),range(-B//2,B//2+1),range(-B//2,B//2+1)) if Q(e)<=cutoff and e not in D]
    else:
        assert mode=='cofinite';R=int(cutoff)
        assert all(sum(x*x for x in e)<R*R for e in D)
        A=[e for e in product(range(1,R),range(-R+1,R),range(-R+1,R)) if sum(x*x for x in e)<R*R and e not in D]
    fold=all((a,-b,c) in D and (a,b,-c) in D for a,b,c in D)
    A=np.array(sorted(A,key=lambda e:(Q(e),*e)),dtype=np.int64)
    assert len(A)>0 and len(set(map(tuple,A)))==len(A)
    return A,fold


def scalar_constants(units,N,R=None):
    t=arb(fmpq(int(units),1000000));h=arb(1)/N;p=2*t
    assert units>=1500000
    ch=3*t*(2*t+1)/8*h*h*(arb(18).sqrt()*t*h).exp()
    cl=arb(0);cu=arb(0)
    if R is not None:
        assert units>1500000 and R>=2
        r=arb(R);rho=arb(6).sqrt()/2
        def lu(m):
            c=arb(m).sqrt()/2;om=(2 if m==2 else 4)*arb.pi()
            return (om/(p-m)*((m-p)*(r+c).log()-p*(1+c/(r+c)).log()).exp(),
                    om/(p-m)*((m-p)*(r-c).log()-p*(1-c/(r-c)).log()).exp())
        l2,u2=lu(2);l3,u3=lu(3)
        sl=(l3-u2)/2;su=(u3-l2)/2
        if sl<0:sl=arb(0)
        else:assert sl>=0
        assert su>0
        cl=(-arb(6).sqrt()*t/(r-rho)-p*(1+rho/r).log()).exp()*sl
        cu=( arb(6).sqrt()*t/(r-rho)-p*(1-rho/r).log()).exp()*su
    return ch,cl,cu


def down(x):
    value=float(np.nextafter(float(x.lower()),-np.inf))
    assert arb(value)<=x
    return value

def up(x):
    value=float(np.nextafter(float(x.upper()),np.inf))
    assert arb(value)>=x
    return value

@njit(cache=True)
def gridrow(i,N,ny,offset):
    iy=i%(ny+1);q=i//(ny+1);ix=q%(N+1);iz=q//(N+1)
    return ix,iy-offset,iz-offset

@njit(cache=True)
def geom(ix,iy,iz,e,N,ny,offset,fold):
    dx=ix+N*e[0];dy=iy+N*e[1];dz=iz+N*e[2]
    den=dx*dx+dy*dy+dz*dz
    if fold:dy=abs(dy);dz=abs(dz)
    u=N*N*dx;v=N*N*dy+offset*den;w=N*N*dz+offset*den
    i=min(u//den,N-1);j=min(v//den,ny-1);k=min(w//den,ny-1)
    r=u-i*den;s=v-j*den;t=w-k*den
    assert 0<=i<N and 0<=j<ny and 0<=k<ny
    assert 0<=r<=den and 0<=s<=den and 0<=t<=den
    return den,i,j,k,r,s,t

@njit(cache=True,parallel=True)
def row_counts(A,N,ny,offset,fold):
    nd=(N+1)*(ny+1)**2;counts=np.zeros(nd,np.int64)
    for block in prange(16):
        mark=np.full(nd,-1,np.int64)
        for row in range(block*nd//16,(block+1)*nd//16):
            ix,iy,iz=gridrow(row,N,ny,offset);n=0
            for d in range(len(A)):
                den,i,j,k,r,s,t=geom(ix,iy,iz,A[d],N,ny,offset,fold)
                for a in range(2):
                    for b in range(2):
                        for c in range(2):
                            col=(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b
                            if mark[col]!=row:mark[col]=row;n+=1
            counts[row]=n
    return counts

@njit(cache=True,parallel=True)
def fill_csr(A,N,ny,offset,fold,t,indptr,indices,data):
    nd=(N+1)*(ny+1)**2
    for block in prange(16):
        vals=np.zeros(nd);mark=np.full(nd,-1,np.int64);touched=np.empty(nd,np.int64)
        for row in range(block*nd//16,(block+1)*nd//16):
            ix,iy,iz=gridrow(row,N,ny,offset);n=0
            for d in range(len(A)):
                den,i,j,k,r,s,z=geom(ix,iy,iz,A[d],N,ny,offset,fold)
                weight=(den/(N*N))**(-t)
                rx=r/den;ry=s/den;rz=z/den
                for a in range(2):
                    hx=rx if a else 1-rx
                    for b in range(2):
                        hy=ry if b else 1-ry
                        for c in range(2):
                            hz=rz if c else 1-rz
                            col=(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b
                            if mark[col]!=row:
                                mark[col]=row;touched[n]=col;n+=1;vals[col]=0.0
                            vals[col]+=weight*hx*hy*hz
            for z in range(n):
                col=touched[z];indices[indptr[row]+z]=col;data[indptr[row]+z]=vals[col]


def matrix(A,N,fold,units):
    ny=N//2 if fold else N;offset=0 if fold else N//2
    counts=row_counts(A,N,ny,offset,fold);ptr=np.r_[0,counts.cumsum()]
    indices=np.empty(ptr[-1],np.int32);data=np.empty(ptr[-1])
    fill_csr(A,N,ny,offset,fold,units/1e6,ptr,indices,data)
    M=csr_matrix((data,indices,ptr),shape=(len(counts),len(counts)));M.sort_indices()
    return M,offset*(ny+1)*(N+1)+offset

@njit(cache=True,parallel=True)
def denominator_marks(A,N,ny,offset,fold,maxden):
    # Separate deterministic per-block marks; OR is performed after return.
    nd=(N+1)*(ny+1)**2;marks=np.zeros((16,maxden+1),np.uint8)
    for block in prange(16):
        for row in range(block*nd//16,(block+1)*nd//16):
            ix,iy,iz=gridrow(row,N,ny,offset)
            for d in range(len(A)):
                dx=ix+N*A[d,0];dy=iy+N*A[d,1];dz=iz+N*A[d,2]
                den=dx*dx+dy*dy+dz*dz
                marks[block,den]=1
    return marks


def power_table(A,N,fold,units,kind):
    ny=N//2 if fold else N;offset=0 if fold else N//2
    maxden=max((N*(int(a)+1))**2+(N//2+N*abs(int(b)))**2+(N//2+N*abs(int(c)))**2 for a,b,c in A)
    assert maxden<2**50 and N**3*(int(np.max(np.abs(A)))+2)<2**50
    seen=np.any(denominator_marks(A,N,ny,offset,fold,maxden),axis=0)
    ids=np.flatnonzero(seen);p=np.zeros(maxden+1);t=arb(fmpq(int(units),1000000))
    converter=up if kind=='upper' else down
    for den in ids:
        value=(-t*arb(fmpq(int(den),N*N)).log()).exp()
        p[den]=max(0,converter(value))
    assert np.all(np.isfinite(p)) and np.all(p[ids]>0)
    return p,len(ids)

@njit(cache=True)
def rd(x):return max(0.0,np.nextafter(x,-np.inf))
@njit(cache=True)
def ru(x):return np.nextafter(x,np.inf)

@njit(cache=True)
def checked_power(powers,den):
    value=powers[den]
    assert value>0
    return value

@njit(cache=True,parallel=True)
def verified_action_slow(A,N,ny,offset,fold,w,powers,chU,tail,upper):
    nd=len(w);ratios=np.empty(nd);residuals=np.empty(nd)
    origin=offset*(ny+1)*(N+1)+offset
    divisor=np.nextafter(1-chU,-np.inf) if upper else ru(1+chU)
    assert divisor>0
    for row in prange(nd):
        ix,iy,iz=gridrow(row,N,ny,offset);total=0.0
        for d in range(len(A)):
            den,i,j,k,r,s,z=geom(ix,iy,iz,A[d],N,ny,offset,fold)
            val=0.0
            for a in range(2):
                hx=(r if a else den-r)/den;hx=ru(hx) if upper else rd(hx)
                for b in range(2):
                    hy=(s if b else den-s)/den;hy=ru(hy) if upper else rd(hy)
                    for c in range(2):
                        hz=(z if c else den-z)/den;hz=ru(hz) if upper else rd(hz)
                        col=(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b
                        if upper:
                            term=ru(hx*hy);term=ru(term*hz);term=ru(term*w[col]);val=ru(val+term)
                        else:
                            term=rd(hx*hy);term=rd(term*hz);term=rd(term*w[col]);val=rd(val+term)
            weight=checked_power(powers,den)
            if upper:total=ru(total+ru(val*weight))
            else:total=rd(total+rd(val*weight))
        if upper:
            action=ru(ru(total/divisor)+ru(tail*w[origin]));ratios[row]=ru(action/w[row]);residuals[row]=ru(action-w[row])
        else:
            action=rd(rd(total/divisor)+rd(tail*w[origin]));ratios[row]=rd(action/w[row]);residuals[row]=np.nextafter(action-w[row],-np.inf)
    return ratios,residuals


@njit(cache=True,parallel=True)
def positive_sum(A,N,ny,offset,fold,w,powers):
    # Every noninteger operation here is a nonnegative +, *, or /.
    # No transcendental function is evaluated in this floating kernel.
    nd=len(w);out=np.empty(nd)
    for row in prange(nd):
        ix,iy,iz=gridrow(row,N,ny,offset);total=0.0
        for d in range(len(A)):
            den,i,j,k,r,s,z=geom(ix,iy,iz,A[d],N,ny,offset,fold)
            val=0.0
            for a in range(2):
                hx=(r if a else den-r)/den
                for b in range(2):
                    hy=(s if b else den-s)/den
                    for c in range(2):
                        hz=(z if c else den-z)/den
                        col=(k+c)*(ny+1)*(N+1)+(i+a)*(ny+1)+j+b
                        val+=hx*hy*hz*w[col]
            total+=val*checked_power(powers,den)
        out[row]=total
    return out


def verified_action(A,N,ny,offset,fold,w,powers,chU,tail,upper):
    # At most 48 nonnegative floating operations per branch in positive_sum.
    # Use the deliberately larger bound m=128*len(A)+1024.
    # Standard relative-error composition gives |fl(S)-S|<=gamma_m*S,
    # gamma_m=m*u/(1-m*u), u=2^-53, in the absence of under/overflow.
    # The guards below prove normality of every nonzero intermediate.
    nonzero=powers[powers>0];assert len(nonzero)>0
    maxden=len(powers)-1;small=arb(2)**-1000;large=arb(2)**900
    minw=arb(float(min(w)));minp=arb(float(min(nonzero)))
    assert minw>small and minp>small and arb(1)/maxden>small
    assert arb(1)/(256*arb(maxden)**3)>small
    assert minw/(256*arb(maxden)**3)>small
    assert minw*minp/(256*arb(maxden)**3)>small
    assert arb(float(max(nonzero)))<2
    assert 32*len(A)*arb(float(max(w)))<large
    m=128*len(A)+1024;gamma=arb(fmpq(m,2**53-m));g=up(gamma)
    assert 0<g<0.001
    raw=positive_sum(A,N,ny,offset,fold,w,powers)
    assert np.all(np.isfinite(raw)) and np.all(raw>=0)
    origin=offset*(ny+1)*(N+1)+offset
    if upper:
        raw=np.nextafter(raw/np.nextafter(1-g,-np.inf),np.inf)
        action=np.nextafter(raw/np.nextafter(1-chU,-np.inf),np.inf)
        tailterm=np.nextafter(tail*w[origin],np.inf)
        action=np.nextafter(action+tailterm,np.inf)
        return np.nextafter(action/w,np.inf),np.nextafter(action-w,np.inf)
    raw=np.maximum(0,np.nextafter(raw/np.nextafter(1+g,np.inf),-np.inf))
    action=np.maximum(0,np.nextafter(raw/np.nextafter(1+chU,np.inf),-np.inf))
    tailterm=max(0,float(np.nextafter(tail*w[origin],-np.inf)))
    action=np.maximum(0,np.nextafter(action+tailterm,-np.inf))
    return np.nextafter(action/w,-np.inf),np.nextafter(action-w,-np.inf)


def endpoint(spec,units,N,path,verify=True):
    mode=spec['mode'];D=spec['D'];cutoff=spec['cutoff'];kind=spec['kind']
    A,fold=alphabet(mode,D,cutoff);R=cutoff if mode=='cofinite' else None
    ch,cl,cu=scalar_constants(units,N,R);chU=up(ch)
    assert 0<=chU<1
    print('Candidate',mode,kind,'t=',units/1e6,'N=',N,'maps=',len(A),'fold=',fold,flush=True)
    tm=time.time();M,origin=matrix(A,N,fold,units)
    M.data/=(1-float(ch)) if kind=='upper' else (1+float(ch))
    tail=float(cu if kind=='upper' else cl)
    # Rank one term applied as a LinearOperator, avoiding dense sparse column mutation.
    from scipy.sparse.linalg import LinearOperator
    op=LinearOperator(M.shape,matvec=lambda x:M@x+tail*x[origin],dtype=float)
    vals,vec=eigs(op,k=1,tol=2e-12,maxiter=500);w=np.abs(vec[:,0]);w=np.maximum(w/w.max(),1e-15)
    ratios=(M@w+tail*w[origin])/w;del M
    floating=float(max(ratios) if kind=='upper' else min(ratios))
    print('  floating ratio:',floating,'seconds',round(time.time()-tm,2),flush=True)
    if not ((floating<1-1e-7) if kind=='upper' else (floating>1+1e-7)):
        return {'passed':False,'floating_ratio':floating,'N':N}
    if not verify:return {'passed':False,'floating_ratio':floating,'N':N,'candidate_only':True}
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(path,w=w,N=N,units=units,mode=mode,D=np.array(D,dtype=np.int64).reshape(-1,3),cutoff=cutoff,kind=kind)
    return verify_endpoint(path)


def verify_endpoint(path):
    tm=time.time();s=np.load(path,allow_pickle=False)
    N=int(s['N']);units=int(s['units']);mode=str(s['mode']);D=s['D'].tolist();cutoff=int(s['cutoff']);kind=str(s['kind']);w=s['w']
    assert 2<=N<=128 and N%2==0 and np.all(np.isfinite(w)) and np.all(w>0)
    A,fold=alphabet(mode,D,cutoff);ny=N//2 if fold else N;offset=0 if fold else N//2
    assert len(w)==(N+1)*(ny+1)**2 and 0<len(A)<=100000
    ch,cl,cu=scalar_constants(units,N,cutoff if mode=='cofinite' else None);chU=up(ch)
    assert 0<=chU<1
    powers,nvalues=power_table(A,N,fold,units,kind)
    tc=max(0,up(cu)) if kind=='upper' else max(0,down(cl))
    ratios,residuals=verified_action(A,N,ny,offset,fold,w,powers,chU,tc,kind=='upper')
    assert np.all(np.isfinite(ratios)) and np.all(np.isfinite(residuals))
    extreme=float(max(ratios) if kind=='upper' else min(ratios));res=float(max(residuals) if kind=='upper' else min(residuals))
    passed=bool(extreme<1 and res<0) if kind=='upper' else bool(extreme>1 and res>0)
    out={'passed':passed,'mode':mode,'kind':kind,'tUnits':units,'N':N,'fold':fold,'maps':len(A),'nodes':len(w),'cutoff':cutoff,'D':D,'ratio_bound':extreme,'residual_bound':res,'C_h_upper':chU,'tail_bound':tc,'power_values':nvalues,'witness':Path(path).name,'seconds':round(time.time()-tm,3)}
    print('  VERIFIED ACTION:',json.dumps(out),flush=True)
    return out
