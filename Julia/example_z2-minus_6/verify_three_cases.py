#!/usr/bin/env python3
"""Verify the K=0,1,2 certificates, combining branches before tail bounds.

Dependency: mpmath==1.3.0. Run: python verify_three_cases.py
K=0 is analytic. Both nonconstant cases use L=2 and full complex disks.
The exact terminating decimal candidate coefficients and scalar table
bounds are stored in certificates.json. Translation to powers of w uses
exact rational arithmetic before outward-rounded interval evaluation.
"""
from pathlib import Path
from fractions import Fraction as F
import json
import math
from mpmath import iv

if not __debug__:
    raise RuntimeError("Verification requires assertions: run Python without -O or -OO.")

iv.dps=60


def interval_fraction(q):
    return iv.mpf(q.numerator)/q.denominator


def verify_geometry_and_K0():
    distances=[iv.mpf(17)/2,iv.mpf(7)/2]
    bounds=[2*iv.sqrt(distances[0])-iv.mpf(5)/2-iv.sqrt(distances[0]-1),
            iv.mpf(5)/2-iv.sqrt(distances[1]-1)]
    assert all(x<1 for x in bounds)
    assert distances[1]-1>0
    assert abs(iv.mpf(3)-iv.mpf(5)/2)<1
    assert iv.mpf(3)**2-6==3 and 2*iv.mpf(3)>1
    print('Inverse-image inclusion bounds:',*[str(x) for x in bounds])
    assert 64>38 and 8<10
    assert 2*iv.exp(-iv.ln(38)/6)-1>0
    assert 2*iv.exp(-iv.ln(10)/3)-1<0
    print('PASS K=0: 1/3 < dim_H J(z^2-6) < 2/3.')


def translated_matrix(coefficients):
    K=len(coefficients[0])-1
    c=[[[F(x) for x in row] for row in mat] for mat in coefficients]
    assert K in (1,2) and len(c)==2
    for matrix in c:
        assert len(matrix)==K+1 and all(len(row)==K+1 for row in matrix)
        assert all(matrix[k][l]==matrix[l][k]
                   for k in range(K+1) for l in range(K+1))
    T=[[F(math.comb(k,r))*(-F(5,2))**(k-r) if r<=k else F(0)
        for k in range(K+1)] for r in range(K+1)]
    D=[[c[0][k][l]+(-1)**(k+l)*c[1][k][l]
        for l in range(K+1)] for k in range(K+1)]
    G=[[sum(T[r][k]*D[k][l]*T[q][l]
            for k in range(K+1) for l in range(K+1))
        for q in range(K+1)] for r in range(K+1)]
    return c,G


def verify_case(case):
    K=case['K'];L=2
    c_exact,g_exact=translated_matrix(case['coefficients'])
    assert K==len(c_exact[0])-1
    assert F(case['lower'])<F(case['upper'])
    assert g_exact==[[F(x) for x in row] for row in case['combined_matrix']]
    C=[[[interval_fraction(x) for x in row] for row in mat] for mat in c_exact]
    G=[[interval_fraction(x) for x in row] for row in g_exact]
    print('\nCASE K =',K,'; L =',L)
    print('Combined matrix G (exact rational entries):',g_exact)
    for i in range(2):
        lower=C[i][0][0]-sum(abs(C[i][k][l]) for k in range(K+1)
                              for l in range(K+1) if k or l)
        upper=C[i][0][0]+sum(abs(C[i][k][l]) for k in range(K+1)
                              for l in range(K+1) if k or l)
        assert lower>0
        assert lower>iv.mpf(case['positivity_lower'])
        assert upper<iv.mpf(case['positivity_upper'])
        print('Disk',i,'positivity bounds:',lower,upper)
    for endpoint,epsilon in [('lower',1),('upper',-1)]:
        ss=case[endpoint];s=iv.mpf(ss)
        for i,d in enumerate([iv.mpf(17)/2,iv.mpf(7)/2]):
            a=iv.sqrt(d);kappa=iv.exp(-s/2*iv.ln(2*a))
            vectors=[];E=[];S=[]
            for r in range(K+1):
                alpha=-s/4+iv.mpf(r)/2
                assert -1<alpha and alpha<1
                prefactor=a**r*kappa
                u=[prefactor,prefactor*alpha/d,
                   prefactor*alpha*(alpha-1)/(2*d*d)]
                vectors.append(u)
                E.append(prefactor*abs(alpha*(alpha-1)*(alpha-2))
                         /(6*d**3*(1-1/d)))
                S.append(sum(abs(x) for x in u))
            eta=sum(abs(G[r][q])*(S[r]*E[q]+E[r]*S[q]+E[r]*E[q])
                    for r in range(K+1) for q in range(K+1))
            R=[[sum(G[r][q]*vectors[r][n]*vectors[q][m]
                    for r in range(K+1) for q in range(K+1))
                -(C[i][n][m] if n<=K and m<=K else 0)
                for m in range(3)] for n in range(3)]
            rho=sum(abs(R[n][m]) for n in range(3) for m in range(3) if n or m)
            low_r00,high_rho,high_eta=[iv.mpf(x) for x in case['table'][endpoint][i]]
            assert epsilon*R[0][0]>=low_r00
            assert rho<=high_rho and eta<=high_eta
            margin=low_r00-high_rho-high_eta
            assert margin>0
            print('s =',ss,'disk',i)
            print('r00:',R[0][0],'rho:',rho,'eta:',eta)
            print('Signed residual lower bound from the displayed table:',margin)
    print('PASS K='+str(K)+': '+case['lower']+' < dim_H J(z^2-6) < '+case['upper']+'.')


def main():
    verify_geometry_and_K0()
    cases=json.loads(Path(__file__).with_name('certificates.json').read_text())
    if len(cases)!=2 or sorted(case['K'] for case in cases)!=[1,2]:
        raise ValueError("Expected exactly the K=1 and K=2 certificates.")
    expected={1:(F('0.44'),F('0.462')),2:(F('0.449'),F('0.455'))}
    for case in cases:
        if (F(case['lower']),F(case['upper']))!=expected[case['K']]:
            raise ValueError("Certificate endpoints differ from the paper's bracket.")
        verify_case(case)
    print('All three stored certificates verified.')


if __name__=='__main__':
    main()
