"""Independent exact-rational geometry and Arb weight/action checks."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import random,json
import numpy as np
from flint import arb,fmpq
from verify_dimension import alphabet,grid,geom_coords,bucket,binpower,power_coefficients,positive_sum,up,down

def exact_row(ix,iy,A,N,w,units):
 t=arb(fmpq(units,1000000));total=arb(0)
 for m,n in A:
  dx=F(ix,N)+int(m);dy=F(iy,N)+int(n);den=dx*dx+dy*dy
  u=N*dx/den;v=N*abs(dy)/den;i=min(u.numerator//u.denominator,N-1);j=min(v.numerator//v.denominator,N//2-1)
  x=u-i;y=v-j;value=F(0)
  for a,b in product([0,1],repeat=2):
   col=(i+a)*(N//2+1)+j+b
   value+=(x if a else 1-x)*(y if b else 1-y)*F.from_float(float(w[col]))
  total+=(-t*arb(fmpq(den.numerator,den.denominator)).log()).exp()*arb(fmpq(value.numerator,value.denominator))
 return total

def run():
 rng=random.Random(294026);geometry=0;weights=0;actions=0;buckets=0
 for N,R,n in [(16,4,300),(400,400,1000),(600,400,1000)]:
  A=alphabet(R)
  for k in range(n):
   ix=rng.randrange(N+1);iy=rng.randrange(N//2+1);e=A[rng.randrange(len(A))]
   den,i,j,r,s=geom_coords(ix,iy,e,N);dx=F(ix,N)+int(e[0]);dy=F(iy,N)+int(e[1]);dd=dx*dx+dy*dy
   assert F(den,N*N)==dd and F(i)+F(r,den)==N*dx/dd and F(j)+F(s,den)==N*abs(dy)/dd
   geometry+=1
  for units in [1855800,1855848]:
   t=arb(fmpq(units,1000000))
   for kind in ['lower','upper']:
    coeff,md,_=power_coefficients(N,R,units,kind);ids=set();kmin=(N*N).bit_length()-1;kmax=md.bit_length()-1
    for k in range(kmin,kmax+1):
     shift=k-7
     for q in range(128,256):
      for d in [q<<shift,((q+1)<<shift)-1]:
       if N*N<=d<=md:ids.add(d)
    ids.update(rng.randrange(N*N,md+1) for _ in range(2000))
    g=up(arb(fmpq(64,2**53-64)))
    for d in ids:
     idx,b=bucket(d);k=d.bit_length()-1;assert idx==k*128+(d>>(k-7))-128 and b==((d>>(k-7))+1)<<(k-7);buckets+=1
     p=binpower(d,coeff);truth=(-t*arb(fmpq(d,N*N)).log()).exp()
     if kind=='lower':assert arb(float(np.nextafter(p/np.nextafter(1+g,np.inf),-np.inf)))<=truth
     else:assert arb(float(np.nextafter(p/np.nextafter(1-g,-np.inf),np.inf)))>=truth
     weights+=1
 N=16;R=4;A=alphabet(R);nodes=grid(N);w=np.array([1+rng.randrange(1000)/256 for _ in nodes]);units=1855848
 for kind in ['lower','upper']:
  coeff,_,_=power_coefficients(N,R,units,kind);raw=positive_sum(A,N,w,coeff);m=96*len(A)+1024;g=up(arb(fmpq(m,2**53-m)))
  for row in [0,3,len(w)//4,len(w)//2,len(w)-1]:
   ix,iy=nodes[row];truth=exact_row(int(ix),int(iy),A,N,w,units)
   if kind=='lower':assert arb(float(np.nextafter(raw[row]/np.nextafter(1+g,np.inf),-np.inf)))<=truth
   else:assert arb(float(np.nextafter(raw[row]/np.nextafter(1-g,-np.inf),np.inf)))>=truth
   actions+=1
 result={'passed':True,'exact_fraction_geometry_checks':geometry,'independent_Arb_power_checks':weights,'exact_integer_bucket_checks':buckets,'independent_Arb_raw_action_checks':actions,'production_N':[400,600],'production_R':400}
 Path(__file__).with_name('ARITHMETIC_TESTS.json').write_text(json.dumps(result,indent=2));print(json.dumps(result));return result
if __name__=='__main__':run()
