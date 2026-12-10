"""Independent exact shell counts and Arb all-index norm-tail certificate."""
import math,json
import numpy as np
from flint import arb,fmpq,ctx
from verified_spectrum import Q,down,up
ctx.prec=128

def shell_counts(L):
    assert isinstance(L,int) and 16<=L<=1024
    b=np.arange(-L,L+1,dtype=np.int64)
    nn=b[:,None]**2+b[None,:]**2
    r2=np.bincount(nn[nn<=L*L],minlength=L*L+1)
    counts=np.zeros(4*L*L+1,dtype=np.int64)
    for a in range(1,L):
        q=(2*a+1)**2;nmax=(4*L*L-q)//4
        counts[q:q+4*nmax+1:4]+=r2[:nmax+1]
    qs=np.flatnonzero(counts);cs=counts[qs]
    assert list(qs[:8])==[9,13,17,25,29,33,41,45]
    assert list(cs[:8])==[1,4,4,5,12,4,8,12]
    return qs,cs


def certify_tail(units,qcut,L=128):
    t=arb(fmpq(int(units),1000000));p=2*t;li=arb(L);pi=arb.pi()
    qs,cs=shell_counts(L)
    assert units>1500000 and qcut<4*L*L
    a=(4*pi/(p-3)*(-p*(1+arb(3).sqrt()/li).log()).exp()-2*pi/((p-2)*li)*(-p*(1-arb(2).sqrt()/li).log()).exp())/2
    K=(2*t*arb(4).log()).exp()
    globalRatio=a*li**3*(p*(1-1/(2*li)).log()).exp()/K
    assert globalRatio>1
    r=li+arb(1)/2;c3=arb(3).sqrt()/2;c2=arb(2).sqrt()/2
    l3=4*pi/(p-3)*((3-p)*(r+c3).log()-p*(1+c3/(r+c3)).log()).exp()
    u2=2*pi/(p-2)*((2-p)*(r-c2).log()-p*(1-c2/(r-c2)).log()).exp()
    tail=(l3-u2)/2
    if tail<0:tail=arb(0)
    else:assert tail>=0
    minmargin=math.inf;nchecks=0
    for q,c in zip(qs[::-1],cs[::-1]):
        w=(t*(arb(4).log()-2*(arb(int(q)).sqrt()-1).log())).exp()
        if q>qcut:
            margin=tail-K*w
            assert margin>0,(units,int(q),str(margin))
            minmargin=min(minmargin,down(margin));nchecks+=1
        tail+=int(c)*w
    count=int(sum(cs[qs<=qcut]))
    return {'passed':True,'tUnits':int(units),'Qcut':int(qcut),'original_prefix_count':count,'L':L,'finite_shell_checks':nchecks,'minimum_finite_margin_lower':minmargin,'global_ratio_lower':down(globalRatio)}


def certify_terminal(L=128):
    units=1857000;t=arb(fmpq(units,1000000));qs,cs=shell_counts(L)
    assert int(sum(cs[qs<=45]))==50
    total=arb(0);n=0
    for q,c in zip(qs,cs):
        if 49<=q<=400:
            total+=int(c)*(t*(arb(4).log()-2*(arb(int(q)).sqrt()+1).log())).exp();n+=int(c)
    assert n==1715 and total>1
    tail=certify_tail(units,45,L)
    return {'passed':True,'upperUnits':units,'k0':1,'deletedQmax':45,'deletedCount':50,'finiteMaps':n,'finiteLowerSum':down(total),'tail':tail}
