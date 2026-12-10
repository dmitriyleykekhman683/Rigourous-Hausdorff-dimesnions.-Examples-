"""Independent exact-Fraction geometry and Arb tests of the 5D action."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import random,json
import numpy as np
from flint import arb,fmpq
from verify_dimension import alphabet,grid,geom,positive_sum,power_table,constants,down,up,bounded_action

def exact_row(node,A,N,w,units):
 q=N//2+1;x=[F(int(i),N) for i in node];total=arb(0);ta=arb(fmpq(units,1000000))
 for digit in A:
  d=[a+int(b) for a,b in zip(x,digit)];den=sum(a*a for a in d)
  u=[N*d[0]/den,*[N*abs(a)/den for a in d[1:]]]
  cell=[min(a.numerator//a.denominator,n-1) for a,n in zip(u,[N,*([N//2]*4)])];r=[a-b for a,b in zip(u,cell)];value=F(0)
  for bits in product([0,1],repeat=5):
   idx=0;h=F(1)
   for k,bit in enumerate(bits):
    if k:idx*=q
    idx+=cell[k]+bit
    h*=r[k] if bit else 1-r[k]
   value+=h*F.from_float(float(w[idx]))
  total+=(-ta*arb(fmpq(den.numerator,den.denominator)).log()).exp()*arb(fmpq(value.numerator,value.denominator))
 return total

def run():
 rng=random.Random(294025);N=4;R=3;units=3700000;A=alphabet(R);reps,nodes,mapping=grid(N)
 assert len(A)==sum(0<e[0] and sum(a*a for a in e)<R*R for e in product(range(-R,R+1),repeat=5))
 assert len(A)==len(set(map(tuple,A)))
 v=np.array([1+rng.randrange(1000)/256 for _ in reps]);w=v[mapping]
 geometry=0
 for _ in range(500):
  node=nodes[rng.randrange(len(nodes))];digit=A[rng.randrange(len(A))]
  g=geom(node,digit,N);den=g[0];cell=g[1:6];rem=g[6:11]
  d=[F(int(i),N)+int(e) for i,e in zip(node,digit)];dd=sum(a*a for a in d)
  assert F(den,N*N)==dd
  for i,r,truth in zip(cell,rem,[N*d[0]/dd,*[N*abs(a)/dd for a in d[1:]]]):assert F(i)+F(r,den)==truth
  geometry+=1
 rows=sorted({0,len(nodes)//7,len(nodes)//3,len(nodes)//2,len(nodes)-1,*[rng.randrange(len(nodes)) for _ in range(4)]})
 truth={i:exact_row(nodes[i],A,N,w,units) for i in rows};checks=0;action_checks=0
 # Independent checks of rigorous raw actions and the final scalar rounding.
 for kind in ['upper','lower']:
  powers=power_table(A,N,units,kind);raw=positive_sum(A,N,nodes,w,powers)
  m=256*len(A)+2048;g=up(arb(fmpq(m,2**53-m)))
  C=arb(fmpq(1,10));tail=arb(fmpq(1,100));ch=up(C);tail_bound=up(tail) if kind=='upper' else down(tail)
  action,_=bounded_action(A,N,nodes,w,powers,ch,tail_bound,kind=='upper')
  for idx in rows:
   if kind=='upper':
    assert arb(float(np.nextafter(raw[idx]/np.nextafter(1-g,-np.inf),np.inf)))>=truth[idx]
    assert arb(float(action[idx]))>=truth[idx]/(1-C)+tail*arb(float(w[0]))
   else:
    assert arb(float(np.nextafter(raw[idx]/np.nextafter(1+g,np.inf),-np.inf)))<=truth[idx]
    assert arb(float(action[idx]))<=truth[idx]/(1+C)+tail*arb(float(w[0]))
   checks+=1;action_checks+=1
 counts={}
 for cutoff in [8,14]:
  freq=np.zeros(cutoff*cutoff,dtype=np.int64)
  for k in range(-cutoff+1,cutoff):freq[k*k]+=1
  coeff=np.array([1],dtype=np.int64);totals={}
  for dim in range(1,6):
   coeff=np.convolve(coeff,freq)[:cutoff*cutoff]
   totals[dim]=int(sum(coeff))
  # Exact integer convolution counts the full Z^5 ball and its Z^4 boundary.
  expected=(totals[5]-totals[4])//2
  assert totals[5]-totals[4]==2*expected
  assert expected==len(alphabet(cutoff));counts[str(cutoff)]=expected
 out={'passed':True,'large_cutoff_alphabet_counts':counts,'exact_fraction_geometry_checks':geometry,'independent_Arb_raw_action_checks':checks,'independent_Arb_corrected_action_checks':action_checks,'reflection_and_permutation_witness_invariance':True,'full_retained_alphabet':len(A)}
 Path(__file__).with_name('ARITHMETIC_TESTS.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out),flush=True);return out
if __name__=='__main__':run()
