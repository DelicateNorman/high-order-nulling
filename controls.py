"""Exact determinant checks, a direct optical projection and negative controls."""
from certify import read,verify,need,S
from math import comb
from flint import fmpz_mat
from copy import deepcopy
from pathlib import Path
import json
import numpy as np

def exact(row):
    n,s,w=read(row)
    # Initially use integer nodes, without the scale factor.
    M=[sum(b*a**k for a,b in zip(s,w)) for k in range(n+1)]
    total=0
    for k in range(n//2+1):
        l=n-2*k
        def det(j):
            if j==0:return 1
            return int(fmpz_mat([[M[l+x+y] for x in range(j)] for y in range(j)]).det())
        from fractions import Fraction as F
        total+=(1 if l==0 else 2)*comb(n,k)**2*F(det(k+1),det(k))
    need(row['lo']<total*10**10/S**(n+1)<row['hi'])

def aperture(row):
    n,s,w=read(row)
    angular=2*n+1
    z=(np.sqrt(np.array(s,dtype=float)[:,None]/S)*
       np.exp(2j*np.pi*np.arange(angular)/angular)).ravel()
    root=np.sqrt(np.repeat(w,angular)/S/angular)
    P=np.array([root*z.real**j*z.imag**(i-j) for i in range(n) for j in range(i+1)])
    Q=np.linalg.qr(P.T,mode='reduced')[0]
    for theta in [0.,.193,1.11,2.897]:
        wave=root*(2*(z*np.exp(-1j*theta)).real)**n
        ans=np.linalg.norm(wave-Q@(Q.T@wave))**2
        need(abs(ans-(row['lo']+row['hi'])/2e10)<2.e-8)

def controls(row):
    cases=[]
    def change(key,i,value):
        r=deepcopy(row)
        r[key][i]=value
        cases.append(r)
    for key,i,v in [('s',0,-1),('s',1,0),('s',2,S-1),('s',1,False),('w',0,1),
                    ('w',1,None),('w',2,True),('s',1,S//2)]:
        change(key,i,v)
    for drift in (-100000,100000):
        cases.append(dict(row,lo=row['lo']+drift,hi=row['hi']+drift))
    for w in ([0,S//2,S//2],[S//3,S//3,S-2*(S//3)]):
        cases.append(dict(row,w=w))
    for r in [dict(row,n=True),dict(row,n=201),dict(row,hi=row['lo']),
              dict(row,lo=1),dict(row,n=6),dict(row,extra=0)]:
        cases.append(r)
    for r in cases:
        try:verify(r)
        except ValueError:continue
        raise ValueError(('accepted corrupted data',r))
    print(len(cases),'corrupted records rejected')

if __name__=='__main__':
    data={r['n']:r for r in json.loads(Path('designs.json').read_text())}
    for j in range(2,25):exact(data[j])
    print('exact integer determinant checks for orders 2 to 24')
    for j in range(2,11):aperture(data[j])
    print('36 Cartesian projections checked')
    controls(data[4])
