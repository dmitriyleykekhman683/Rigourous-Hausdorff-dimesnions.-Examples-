"""Cross-check binary64 outward actions against an independent Arb evaluator."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import random,json
import numpy as np
from flint import arb,fmpq
from verified_spectrum import alphabet,scalar_constants,power_table,verified_action,verified_action_slow,down,up,Q,geom,gridrow

def exact_arb_action(row,A,N,fold,w,units,upper,mode,R):
    ny=N//2 if fold else N;offset=0 if fold else N//2
    ix,iy,iz=gridrow(row,N,ny,offset)
    x,y,z=F(ix,N),F(iy,N),F(iz,N)
    total=arb(0);ta=arb(fmpq(units,1000000))
    for a,b,c in A:
        dx=x+int(a);dy=y+int(b);dz=z+int(c);den=dx*dx+dy*dy+dz*dz
        U=N*dx/den;V=N*(abs(dy) if fold else dy)/den+offset;W=N*(abs(dz) if fold else dz)/den+offset
        cell=[min(q.numerator//q.denominator,n-1) for q,n in zip([U,V,W],[N,ny,ny])]
        rem=[q-i for q,i in zip([U,V,W],cell)];value=F(0)
        for aa,bb,cc in product([0,1],repeat=3):
            idx=(cell[2]+cc)*(ny+1)*(N+1)+(cell[0]+aa)*(ny+1)+cell[1]+bb
            value+=(rem[0] if aa else 1-rem[0])*(rem[1] if bb else 1-rem[1])*(rem[2] if cc else 1-rem[2])*F.from_float(float(w[idx]))
        total+=(-ta*arb(fmpq(den.numerator,den.denominator)).log()).exp()*arb(fmpq(value.numerator,value.denominator))
    ch,cl,cu=scalar_constants(units,N,R if mode=='cofinite' else None)
    origin=offset*(ny+1)*(N+1)+offset
    action=total/(1-ch)+cu*arb(float(w[origin])) if upper else total/(1+ch)+cl*arb(float(w[origin]))
    return action/arb(float(w[row])),action-arb(float(w[row]))


def run():
    rng=random.Random(294022);checks=0;gchecks=0
    cases=[('prefix',[],25,2573455),('cofinite',[],4,2000000),('cofinite',[(1,0,-1),(1,-1,0)],4,2000000)]
    for mode,D,cutoff,units in cases:
        A,fold=alphabet(mode,D,cutoff);N=8;ny=N//2 if fold else N;offset=0 if fold else N//2
        nd=(N+1)*(ny+1)**2;origin=offset*(ny+1)*(N+1)+offset
        w=np.array([1+rng.randrange(1000)/256 for _ in range(nd)])
        ch,cl,cu=scalar_constants(units,N,cutoff if mode=='cofinite' else None)
        rows=sorted({0,origin,nd-1,*[rng.randrange(nd) for _ in range(8)]})
        for kind in ['upper','lower']:
            powers,_=power_table(A,N,fold,units,kind)
            tail=max(0,up(cu)) if kind=='upper' else max(0,down(cl))
            ratios,residuals=verified_action(A,N,ny,offset,fold,w,powers,up(ch),tail,kind=='upper')
            slow_ratios,slow_residuals=verified_action_slow(A,N,ny,offset,fold,w,powers,up(ch),tail,kind=='upper')
            for row in rows:
                ratio,residual=exact_arb_action(row,A,N,fold,w,units,kind=='upper',mode,cutoff)
                if kind=='upper':
                    assert arb(float(ratios[row]))>=ratio and arb(float(residuals[row]))>=residual
                    assert arb(float(slow_ratios[row]))>=ratio and arb(float(slow_residuals[row]))>=residual
                else:
                    assert arb(float(ratios[row]))<=ratio and arb(float(residuals[row]))<=residual
                    assert arb(float(slow_ratios[row]))<=ratio and arb(float(slow_residuals[row]))<=residual
                checks+=1
        for _ in range(100):
            row=rng.randrange(nd);e=A[rng.randrange(len(A))];ix,iy,iz=gridrow(row,N,ny,offset)
            den,i,j,k,r,s,t=geom(ix,iy,iz,e,N,ny,offset,fold)
            dx=F(ix,N)+int(e[0]);dy=F(iy,N)+int(e[1]);dz=F(iz,N)+int(e[2]);dd=dx*dx+dy*dy+dz*dz
            assert F(den,N*N)==dd
            assert F(i)+F(r,den)==N*dx/dd
            assert F(j)+F(s,den)==N*(abs(dy) if fold else dy)/dd+offset
            assert F(k)+F(t,den)==N*(abs(dz) if fold else dz)/dd+offset
            gchecks+=1
    out={'passed':True,'independent_Arb_fast_action_checks':checks,'independent_Arb_direct_outward_checks':checks,'exact_fraction_geometry_checks':gchecks,'folded_and_full_grids':True,'upper_and_lower_actions':True}
    Path(__file__).with_name('ARITHMETIC_TESTS.json').write_text(json.dumps(out,indent=2));print(json.dumps(out))
    return out
if __name__=='__main__':run()
