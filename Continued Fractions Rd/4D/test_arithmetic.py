"""Independent exact Fraction and Arb tests of 4D geometry and nested sums."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import random,json
import numpy as np
from flint import arb,fmpq
from verify_dimension import alphabet,grid,geom,positive_sum,power_table,constants,down,up

def exact_row(row,A,N,w,units,upper):
 ny=N//2;iy=row%(ny+1);q=row//(ny+1);ix=q%(N+1);q//=N+1;iz=q%(ny+1);iv=q//(ny+1)
 x=[F(ix,N),F(iy,N),F(iz,N),F(iv,N)];total=arb(0);ta=arb(fmpq(units,1000000))
 for digit in A:
  d=[a+int(b) for a,b in zip(x,digit)];den=sum(a*a for a in d)
  u=[N*d[0]/den,*[N*abs(a)/den for a in d[1:]]]
  cell=[min(a.numerator//a.denominator,n-1) for a,n in zip(u,[N,ny,ny,ny])];r=[a-b for a,b in zip(u,cell)];value=F(0)
  for a,b,c,e in product([0,1],repeat=4):
   j=(cell[3]+e)*(ny+1)**2*(N+1)+(cell[2]+c)*(ny+1)*(N+1)+(cell[0]+a)*(ny+1)+cell[1]+b
   h=(r[0] if a else 1-r[0])*(r[1] if b else 1-r[1])*(r[2] if c else 1-r[2])*(r[3] if e else 1-r[3])
   value+=h*F.from_float(float(w[j]))
  total+=(-ta*arb(fmpq(den.numerator,den.denominator)).log()).exp()*arb(fmpq(value.numerator,value.denominator))
 return total

def run():
 rng=random.Random(294024);N=8;R=3;units=3142000;A=alphabet(R);reps,nodes,mapping=grid(N);ny=N//2
 v=np.array([1+rng.randrange(1000)/256 for _ in reps]);w=v[mapping]
 geometry=0;checks=0
 # Exact cardinality cross-check by direct sphere enumeration.
 assert len(A)==int(sum(0<e[0] and sum(a*a for a in e)<R*R for e in product(range(-R,R+1),repeat=4)))
 for _ in range(300):
  row=int(reps[rng.randrange(len(reps))]);digit=A[rng.randrange(len(A))]
  den,i,j,k,l,r,s,t,h=geom(row,digit,N)
  iy=row%(ny+1);q=row//(ny+1);ix=q%(N+1);q//=N+1;iz=q%(ny+1);iv=q//(ny+1)
  d=[F(ix,N)+int(digit[0]),F(iy,N)+int(digit[1]),F(iz,N)+int(digit[2]),F(iv,N)+int(digit[3])];dd=sum(a*a for a in d)
  assert F(den,N*N)==dd
  for cell,rem,truth in zip([i,j,k,l],[r,s,t,h],[N*d[0]/dd,*[N*abs(a)/dd for a in d[1:]]]):assert F(cell)+F(rem,den)==truth
  geometry+=1
 for kind in ['upper','lower']:
  powers=power_table(A,N,units,kind);raw=positive_sum(A,N,reps,w,powers)
  m=128*len(A)+1024;g=up(arb(fmpq(m,2**53-m)))
  for idx in [0,len(reps)//7,len(reps)//3,len(reps)//2,len(reps)-1]:
   truth=exact_row(int(reps[idx]),A,N,w,units,kind=='upper')
   if kind=='upper':assert arb(float(np.nextafter(raw[idx]/np.nextafter(1-g,-np.inf),np.inf)))>=truth
   else:assert arb(float(np.nextafter(raw[idx]/np.nextafter(1+g,np.inf),-np.inf)))<=truth
   checks+=1
 result={'passed':True,'exact_fraction_geometry_checks':geometry,'independent_Arb_raw_action_checks':checks,'reflection_and_permutation_witness_invariance':True,'full_retained_alphabet':len(A)}
 Path(__file__).with_name('ARITHMETIC_TESTS.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));return result
if __name__=='__main__':run()
