"""Optional numerical design search. Use certify.py on the exported file."""
from certify import S,compute,verify,need
import json
import numpy as np, scipy.special as sp,sys
from scipy.linalg import solve_triangular
def rad(n,k,s):
 l=n-2*k
 arr=np.arange(k+1)[:,None]
 a=s**(l/2)
 R=sp.eval_jacobi(arr,0,l,2*s-1)
 P=R*a
 T=(arr+l+1)*sp.eval_jacobi(arr-1,1,l+1,2*s-1)
 T[0]=0
 D=a*T+l/2*R*s.clip(1.e-15)**(l/2-1)
 Y=(arr+l+1)*(arr+l+2)*sp.eval_jacobi(arr-2,2,l+2,2*s-1)
 Y[:2]=0
 DD=Y*a+T*l*s.clip(1.e-15)**(l/2-1)+R*(l/2)*(l/2-1)*s.clip(1.e-15)**(l/2-2)
 return P,D,DD
def evaluate(n,w,s):
 h=slice(int(n%2==0),-1)
 m=n//2
 A,B,C=0.,0.,0.
 H=np.zeros((n-1,n-1))
 for k in range(m+1):
  P,D,DD=rad(n,k,s)
  L=np.linalg.cholesky((P*w)@P.T)
  c=solve_triangular(L.T,np.eye(k+1)[-1]*L[-1,-1],lower=False)
  q=c@P
  d=c@D
  f=1 if 2*k==n else 2
  A+=f*q*q
  B+=2*f*q*d
  C+=2*f*(d*d+q*(c@DD))
  R=P*q
  S=(P*d+D*q)*w
  M=np.hstack((R[:,:-1]-R[:,[-1]],S[:,h]))
  Z=solve_triangular(L[:-1,:-1],M[:-1],lower=True)
  H-=2*f*Z.T@Z
 v=w@A
 grad=np.r_[A[:-1]-A[-1],(w*B)[h]]
 H[m:,m:]+=np.diag((w*C)[h])
 ii=np.arange(m,n-1)
 jj=ii-m+int(n%2==0)
 H[ii,jj]+=B[h];H[jj,ii]+=B[h]
 return v,grad,H
def opt(n,init=None):
 m=n//2
 h=slice(int(n%2==0),-1)
 if init is None:
  s=np.r_[[0.]*(n%2==0),(sp.roots_jacobi((n-1)//2,.54,.65*(n%2==0))[0]+1)/2,1.]
  w=(s+1./n**2)**.5/(1-s+1./n**2)**.5
  w[:-1]/=w[:-1].sum()*2
  w[-1]=.5
 else:w,s=init
 for j in range(28):
  v,g,H=evaluate(n,w,s)
  if abs(g).max()<2.e-10:break
  scale=np.r_[w[:-1],np.sqrt(w[h])*(s[h]*(1.-s[h]))**.5/n]
  H=H*scale*scale[:,None]
  eig=np.linalg.eigvalsh(H)
  delta=np.linalg.solve(H-np.eye(n-1)*max(0.,eig[-1]*1.5+1.e-16),-g*scale)*scale
  dw=np.r_[delta[:m],-sum(delta[:m])]
  step=1
  while (n%2 and s[0]+step*delta[m]<=0) or min(w+dw*step)<=0 or min(np.diff(s+step*np.r_[[0.]*(n%2==0),delta[m:],0.]))<=0:step/=2
  while step>1.e-7:
   st=s.copy()
   st[h]+=step*delta[m:]
   if evaluate(n,w+step*dw,st)[0]>=v-2.e-13:break
   step/=2
  w+=step*dw
  s[h]+=step*delta[m:]
  if step<1.e-6:break
 return w,s

def make(n):
 need(2<=n<=200)
 if n==2:
  s,w=[0,S],[S//4,3*S//4]
 else:
  weights,nodes=opt(n)
  s=[round(x*S) for x in nodes]
  w=[round(x*S) for x in weights]
  w[-1]=S-sum(w[:-1])
 a,b=compute(n,s,w)
 record=dict(n=n,w=w,s=s,lo=int(float(a)*1.e10)-1,hi=int(float(b)*1.e10)+2)
 verify(record)
 return record

if __name__=='__main__':
 print(json.dumps([make(int(n)) for n in sys.argv[1:]],indent=1))
