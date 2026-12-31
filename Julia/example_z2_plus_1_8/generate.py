"""Numerical polynomial candidates for f(z)=z^2+1/8; not the verifier."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from pathlib import Path
import argparse
import numpy as np

C = complex(1/8)

def disks():
    beta = (1 + np.sqrt(0.5))/2
    def rounded(z):
        return (round(8*z.real), round(8*z.imag))
    sites = [rounded(complex(beta))]
    index = {sites[0]: 0}
    targets = []
    for m,n in sites:
        g = np.sqrt(complex(m/8,n/8)-C)
        pair = []
        for w in (g,-g):
            dest = rounded(w)
            if dest not in index:
                index[dest] = len(sites)
                sites.append(dest)
            pair.append(index[dest])
        targets.append(pair)
    assert len(sites)==60
    z = np.array([complex(m/8,n/8) for m,n in sites])
    return z,np.array(targets,dtype=np.int32),np.full(60,0.25)

def matrices(z,targets,r,s,K):
    g = np.sqrt(z-C)
    u = r/(z-C)
    b = (2*abs(g))**(-s/2)
    result=[]
    for branch,j in zip((g,-g),targets.T):
        q=np.zeros((len(z),K+1),dtype=complex)
        weight=q.copy()
        q[:,0]=(branch-z[j])/r[j]
        weight[:,0]=b
        term=branch/r[j]
        for n in range(1,K+1):
            term=term*u*(0.5-(n-1))/n
            q[:,n]=term
            weight[:,n]=weight[:,n-1]*u*(-s/4-(n-1))/n
        a=np.empty((len(z),K+1,K+1),dtype=complex)
        a[:,:,0]=weight
        for k in range(1,K+1):
            for n in range(K+1):
                a[:,n,k]=np.sum(a[:,:n+1,k-1]*q[:,n::-1],axis=1)
        result.append(a)
    return result

def candidate(s,K=10,seed=None,tol=8e-16,maxiter=1000):
    z,j,r=disks()
    aa=matrices(z,j,r,s,K)
    adj=[a.conj().transpose(0,2,1).copy() for a in aa]
    if seed is None:
        h=np.zeros((len(z),K+1,K+1),dtype=complex)
        h[:,0,0]=1
    else:h=seed.copy()
    for it in range(maxiter):
        new=sum((a @ h[dest]) @ astar for a,dest,astar in zip(aa,j.T,adj))
        eta=float(new[0,0,0].real)
        new/=eta
        change=float(np.max(abs(new-h)))
        h=new
        if change<tol:break
    h=(h+h.conj().transpose(0,2,1))/2
    # Store the Hermitian condition exactly, independently of arithmetic
    # symmetry in the eigensolver.
    for k in range(K+1):
        h[:,k,k]=h[:,k,k].real
        for l in range(k):h[:,l,k]=h[:,k,l].conj()
    return h,eta,it+1,change

def write(path,s,K,h):
    z,j,r=disks()
    with Path(path).open('wb') as f:
        for block in (np.array([len(z),K],np.int32),np.array([s],np.float64),z,r,j,h):
            block.tofile(f)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--s',type=float,required=True)
    p.add_argument('--degree',type=int,default=10)
    p.add_argument('--output',default='candidate.bin')
    a=p.parse_args()
    h,eta,it,change=candidate(a.s,a.degree)
    write(a.output,a.s,a.degree,h)
    print(f's={a.s:.17g} K={a.degree} eta={eta:.17g} iterations={it} change={change:.4g}',flush=True)

if __name__=='__main__':main()
