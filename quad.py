"""Recompute a fixed fraction of the allowed interior mass using Jacobi nodes and QR."""
from math import comb
from certify import need
import numpy as np
import scipy.special as sp
for n in [3,4,5,11,24,63,64,120,121,200,201]:
 m=n//2
 b=int(n%2==0)
 j=m-b
 x,u=sp.roots_jacobi(j,0,b)
 s=(x+1)/2
 w=u/(2**(1+b)*s**b)
 if b:
    s=np.r_[0.,s]
    w=np.r_[1-w.sum(),w]
 h=sum(w/(1-s))
 t=.6/h
 H=np.r_[0.,np.cumsum(1/np.arange(1,n+1))]
 e=1/(n*comb(n-1,j)**2)
 y=t*w/(1-s)
 s=np.r_[s,1.]
 y=np.r_[y,1-y.sum()]
 need(abs(h-H[j]-H[j+b])<1e-8)
 v=0
 for k in range(m+1):
    l=n-2*k
    R=sp.eval_jacobi(np.arange(k+1)[:,None],0,l,2*s-1)*np.sqrt(y*s**l)
    v+=(1 if l==0 else 2)*np.linalg.qr(R.T,mode='r')[-1,-1]**2
 v0=2+t*(e*comb(2*n,n)-2/n)-t*t*sum((1/k+1/(n-k))**2/(1-t*(H[k-1]+H[n-1-k])) for k in range(1,n))

 need(abs(v-v0)<1.e-9)
print('11 quadrature evaluations via explicit nodes and QR matched within 1e-9')
