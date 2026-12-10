"""Independent Arb/Fraction regression tests, including the power-bin bounds."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import random,json
import numpy as np
from flint import arb,fmpq
from verify_dimension import alphabet,grid,geom,power_table,positive_sum,down,up

def exact_row(row,A,N,w,units):
 ny=N//2;iy=row%(ny+1);q=row//(ny+1);ix=q%(N+1);iz=q//(N+1)
 x=[F(ix,N),F(iy,N),F(iz,N)];total=arb(0);t=arb(fmpq(units,1000000))
 for e in A:
  d=[a+int(b) for a,b in zip(x,e)];den=sum(a*a for a in d)
  u=[N*d[0]/den,N*abs(d[1])/den,N*abs(d[2])/den]
  cells=[min(v.numerator//v.denominator,n-1) for v,n in zip(u,[N,ny,ny])];r=[v-i for v,i in zip(u,cells)];value=F(0)
  for a,b,c in product([0,1],repeat=3):
   idx=(cells[2]+c)*(ny+1)*(N+1)+(cells[0]+a)*(ny+1)+cells[1]+b
   value+=(r[0] if a else 1-r[0])*(r[1] if b else 1-r[1])*(r[2] if c else 1-r[2])*F.from_float(float(w[idx]))
  total+=(-t*arb(fmpq(den.numerator,den.denominator)).log()).exp()*arb(fmpq(value.numerator,value.denominator))
 return total

def run():
 rng=random.Random(294025);N=8;R=3;units=2578990;A=alphabet(R);reps,nodes,mapping=grid(N)
 v=np.array([1+rng.randrange(1000)/256 for _ in reps]);w=v[mapping];geometry=0;actionchecks=0;powerchecks=0
 ny=N//2
 for _ in range(300):
  row=int(reps[rng.randrange(len(reps))]);e=A[rng.randrange(len(A))];den,i,j,k,r,s,t=geom(row,e,N)
  iy=row%(ny+1);q=row//(ny+1);ix=q%(N+1);iz=q//(N+1)
  d=[F(ix,N)+int(e[0]),F(iy,N)+int(e[1]),F(iz,N)+int(e[2])];dd=sum(a*a for a in d)
  assert F(den,N*N)==dd
  for cell,rem,truth in zip([i,j,k],[r,s,t],[N*d[0]/dd,N*abs(d[1])/dd,N*abs(d[2])/dd]):assert F(cell)+F(rem,den)==truth
  geometry+=1
 for kind in ['lower','upper']:
  powers,bins=power_table(A,N,units,kind);raw=positive_sum(A,N,reps,w,powers);m=96*len(A)+1024;g=up(arb(fmpq(m,2**53-m)))
  for idx in [0,len(reps)//7,len(reps)//3,len(reps)//2,len(reps)-1]:
   truth=exact_row(int(reps[idx]),A,N,w,units)
   if kind=='upper':assert arb(float(np.nextafter(raw[idx]/np.nextafter(1-g,-np.inf),np.inf)))>=truth
   else:assert arb(float(np.nextafter(raw[idx]/np.nextafter(1+g,np.inf),-np.inf)))<=truth
   actionchecks+=1
  # Exhaustive small-grid power bounds.
  ta=arb(fmpq(units,1000000))
  for den in range(N*N,len(powers)):
   truth=(-ta*arb(fmpq(den,N*N)).log()).exp()
   assert (arb(float(powers[den]))>=truth) if kind=='upper' else (arb(float(powers[den]))<=truth)
   powerchecks+=1
 # Large production-size range, including all bin edges and random indices.
 B=alphabet(50);Nbig=96;ta=arb(fmpq(units,1000000))
 for kind in ['lower','upper']:
  powers,bins=power_table(B,Nbig,units,kind);ids=set();a=Nbig*Nbig
  while a<len(powers):
   b=min(len(powers)-1,a+max(1,a//100));ids.update([a,b]);a=b+1
  ids.update(rng.randrange(Nbig*Nbig,len(powers)) for _ in range(1000))
  for den in ids:
   truth=(-ta*arb(fmpq(den,Nbig*Nbig)).log()).exp()
   assert (arb(float(powers[den]))>=truth) if kind=='upper' else (arb(float(powers[den]))<=truth)
   powerchecks+=1
 result={'passed':True,'exact_fraction_geometry_checks':geometry,'independent_Arb_raw_action_checks':actionchecks,'independent_Arb_power_bound_checks':powerchecks,'large_power_range_tested':True}
 Path(__file__).with_name('ARITHMETIC_TESTS.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));return result
if __name__=='__main__':run()
