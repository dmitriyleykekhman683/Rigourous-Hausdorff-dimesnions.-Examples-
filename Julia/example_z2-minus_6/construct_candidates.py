#!/usr/bin/env python3
"""Reproduce the numerical K=1,2 construction shown in Section 4.8.

Requires numpy. Verification is separate: python verify_three_cases.py.
This script prints proposals and does not overwrite the certificate data.
"""
from pathlib import Path
import json
import math
import numpy as np


def construct(K,N):
    s0=0.4519
    A=np.zeros((2,2,K+1,K+1))
    for i,d in enumerate((8.5,3.5)):
        a=math.sqrt(d)
        b=s0/(4*d)
        c=s0*(s0+4)/(32*d*d)
        kappa=(2*a)**(-s0/2)
        for j,sigma in enumerate((1,-1)):
            q0=sigma*(a-2.5)
            q1=sigma/(2*a)
            q2=-sigma/(8*a**3)
            if K==1:
                matrix=[[1,q0],[-b,q1-b*q0]]
            elif K==2:
                matrix=[[1,q0,q0*q0],
                        [-b,q1-b*q0,2*q0*q1-b*q0*q0],
                        [c,q2-b*q1+c*q0,
                         q1*q1+2*q0*q2-2*b*q0*q1+c*q0*q0]]
            else:
                raise ValueError('Use K=1 or K=2.')
            A[i,j]=kappa*np.array(matrix)
    C=np.zeros((2,K+1,K+1))
    C[:,0,0]=1
    for _ in range(N):
        new=np.zeros_like(C)
        for i in range(2):
            for j in range(2):
                new[i]+=A[i,j]@C[j]@A[i,j].T
        new/=new[0,0,0]
        C=(new+new.transpose(0,2,1))/2
    return [[[format(x,'.12f') for x in row] for row in matrix]
            for matrix in C]


if __name__=='__main__':
    stored=json.loads(Path(__file__).with_name('certificates.json').read_text())
    for K in (1,2):
        C=construct(K,20)
        expected=next(case['coefficients'] for case in stored
                      if case['K']==K)
        print(f'K={K}, N=20:')
        print(json.dumps(C,indent=2))
        print('Matches the displayed 12-place coefficients:',C==expected)
