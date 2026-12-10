"""Independent Fraction/Arb check of the holomorphic verified actions."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import random,json
import numpy as np
from flint import arb,fmpq
from verified_spectrum import alphabet,scalar_constants,power_table,verified_action,down,up,geom

def exact_action(row,A,N,w,units,upper,mode,R):
    ix=row//(N+1);iy=row%(N+1)-N//2;x,y=F(ix,N),F(iy,N)
    total=arb(0);ta=arb(fmpq(units,1000000))
    for m,n in A:
        dx=x+int(m);dy=y+int(n);den=dx*dx+dy*dy
        U=N*dx/den;V=-N*dy/den+N//2
        i=min(U.numerator//U.denominator,N-1);j=min(V.numerator//V.denominator,N-1)
        r=U-i;s=V-j;value=F(0)
        for a,b in product([0,1],repeat=2):
            idx=(i+a)*(N+1)+j+b
            value+=(r if a else 1-r)*(s if b else 1-s)*F.from_float(float(w[idx]))
        total+=(-ta*arb(fmpq(den.numerator,den.denominator)).log()).exp()*arb(fmpq(value.numerator,value.denominator))
    ch,cl,cu=scalar_constants(units,N,R if mode=='cofinite' else None)
    action=total/(1-ch)+cu*arb(float(w[N//2])) if upper else total/(1+ch)+cl*arb(float(w[N//2]))
    return action/arb(float(w[row])),action-arb(float(w[row]))

def run():
    rng=random.Random(294023);checks=0;geometry=0
    cases=[('prefix',[],41,1232000),('cofinite',[],4,1500000),('cofinite',[(1,-2)],4,1837954)]
    for mode,D,cutoff,units in cases:
        A=alphabet(mode,D,cutoff);N=8;nd=(N+1)**2
        w=np.array([1+rng.randrange(1000)/256 for _ in range(nd)])
        ch,cl,cu=scalar_constants(units,N,cutoff if mode=='cofinite' else None)
        rows=sorted({0,N//2,nd-1,*[rng.randrange(nd) for _ in range(10)]})
        for kind in ['upper','lower']:
            powers,_=power_table(A,N,units,kind);tail=max(0,up(cu)) if kind=='upper' else max(0,down(cl))
            ratios,residuals=verified_action(A,N,w,powers,up(ch),tail,kind=='upper')
            for row in rows:
                ratio,residual=exact_action(row,A,N,w,units,kind=='upper',mode,cutoff)
                if kind=='upper':assert arb(float(ratios[row]))>=ratio and arb(float(residuals[row]))>=residual
                else:assert arb(float(ratios[row]))<=ratio and arb(float(residuals[row]))<=residual
                checks+=1
        for _ in range(100):
            row=rng.randrange(nd);e=A[rng.randrange(len(A))]
            den,i,j,r,s=geom(row,e,N);x=F(row//(N+1),N);y=F(row%(N+1)-N//2,N)
            dx=x+int(e[0]);dy=y+int(e[1]);d=dx*dx+dy*dy
            assert F(den,N*N)==d and F(i)+F(r,den)==N*dx/d
            assert F(j)+F(s,den)==-N*dy/d+N//2
            geometry+=1
    result={'passed':True,'independent_Arb_action_checks':checks,'exact_fraction_geometry_checks':geometry,'holomorphic_minus_sign_checked':True,'both_Bt_branches_exercised':True,'full_grid_and_nonsymmetric_alphabet':True}
    Path(__file__).with_name('ARITHMETIC_TESTS.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));return result
if __name__=='__main__':run()
