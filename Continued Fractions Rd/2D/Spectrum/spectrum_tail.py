"""All-index spectrum-tail checks for N+iZ, with infinite completion."""
import numpy as np
from flint import arb,fmpq,ctx
from verified_spectrum import down,Q
ctx.prec=128

def shell_counts(L=128):
    assert isinstance(L,int) and 16<=L<=1024
    a,b=np.meshgrid(np.arange(1,L,dtype=np.int64),np.arange(-L,L+1,dtype=np.int64),indexing='ij')
    q=(2*a+1)**2+4*b*b;q=q[q<=4*L*L]
    counts=np.bincount(q,minlength=4*L*L+1);qs=np.flatnonzero(counts);cs=counts[qs]
    assert list(qs[:5])==[9,13,25,29,41] and list(cs[:5])==[1,2,3,2,2]
    return qs,cs

def remainder(t,R):
    p=2*t;r=arb(R);c2=arb(2).sqrt()/2;c1=arb(1)/2
    l2=2*arb.pi()/(p-2)*((2-p)*(r+c2).log()-p*(1+c2/(r+c2)).log()).exp()
    u1=2/(p-1)*((1-p)*(r-c1).log()-p*(1-c1/(r-c1)).log()).exp()
    sl=(l2-u1)/2
    if sl<0:return arb(0)
    assert sl>=0;return sl

def certify_tail(units,qcut,L=128):
    assert units>1000000 and 0<=qcut<4*L*L
    t=arb(fmpq(int(units),1000000));p=2*t;li=arb(L);qs,cs=shell_counts(L)
    a=(2*arb.pi()/(p-2)*(-p*(1+arb(2).sqrt()/li).log()).exp()-2/((p-1)*li)*(-p*(1-1/li).log()).exp())/2
    K=(2*t*arb(4).log()).exp();global_ratio=a*li**2*(p*(1-1/(2*li)).log()).exp()/K
    assert global_ratio>1
    tail=remainder(t,li+arb(1)/2);minimum=float('inf');nchecks=0
    for q,c in zip(qs[::-1],cs[::-1]):
        weight=(t*(arb(4).log()-2*(arb(int(q)).sqrt()-1).log())).exp()
        if q>qcut:
            margin=tail-K*weight;assert margin>0,(units,int(q),str(margin))
            minimum=min(minimum,down(margin));nchecks+=1
        tail+=int(c)*weight
    return {'passed':True,'tUnits':int(units),'Qcut':int(qcut),'original_prefix_count':int(sum(cs[qs<=qcut])),'L':L,'finite_shell_checks':nchecks,'minimum_finite_margin_lower':minimum,'global_ratio_lower':down(global_ratio)}

def suggest_cut(units,L=128):
    # Floating proposal only; the actual all-index certificate is recomputed.
    qs,cs=shell_counts(L);t=units/1e6
    weights=(4/(np.sqrt(qs)-1)**2)**t
    far=float(remainder(arb(fmpq(units,1000000)),arb(L)+arb(1)/2))
    tail=np.cumsum((cs*weights)[::-1])[::-1]-cs*weights+far
    bad=np.flatnonzero(tail<=4**(2*t)*weights);q=int(qs[bad[-1]]) if len(bad) else 0
    certify_tail(units,q,L)
    return q

def certify_terminal(L=128):
    units=1232000;t=arb(fmpq(units,1000000));qs,cs=shell_counts(L)
    assert sum(cs[qs<=41])==10
    total=arb(0);n=0
    for q,c in zip(qs,cs):
        if 41<q<=400:
            total+=int(c)*(t*(arb(4).log()-2*(arb(int(q)).sqrt()+1).log())).exp();n+=int(c)
    assert n==127 and total>1
    return {'passed':True,'upperUnits':units,'k0':1,'deletedQmax':41,'deletedCount':10,'finiteMaps':n,'finiteLowerSum':down(total),'tail':certify_tail(units,41,L)}
