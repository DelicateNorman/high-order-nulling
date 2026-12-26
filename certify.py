"""Rigorous moment lower bounds and polynomial upper bounds with Arb."""
import json,sys
from math import comb
from pathlib import Path
from flint import arb as A, arb_mat as Mat, arb_poly as Poly, ctx
S=10**17

def need(ok):
    if not ok:
        raise ValueError("certificate failed")

def read(row):
    need(type(row) is dict and set(row)=={'n','s','w','lo','hi'})
    n=row['n']
    need(type(n) is int and 2<=n<=200)
    for key in ('s','w'):
        need(type(row[key]) is list and len(row[key])==n//2+1)
        need(all(type(t) is int for t in row[key]))
    s,w=row['s'],row['w']
    need(s[-1]==S and 0<=s[0] and (s[0]==0)==(n%2==0))
    need(all(a<b for a,b in zip(s,s[1:])))
    need(min(w)>0 and sum(w)==S)
    need(type(row['lo']) is int and type(row['hi']) is int)
    need(0<row['hi']-row['lo']<=100)
    return n,s,w

def compute(n,s,w):
    ctx.prec=13*n+240
    nodes=[A(v)/S for v in s]
    weights=[A(v)/S for v in w]
    moments=[]
    for _ in range(n+1):
        moments.append(sum(weights))
        weights=[p*x for p,x in zip(weights,nodes)]
    R=Poly([])
    lower=A(0)
    for k in range(n//2+1):
        l=n-2*k
        c=comb(n,k)
        if k:
            M=Mat(k,k,[moments[l+i+j] for i in range(k) for j in range(k)])
            rhs=Mat(k,1,[-moments[l+k+i] for i in range(k)])
            z=M.solve(rhs,algorithm='lu')
            p=[z[i,0] for i in range(k)]+[A(1)]
        else:p=[A(1)]
        b=(1 if l==0 else 2)*c*c
        lower+=b*sum(v*moments[l+k+j] for j,v in enumerate(p))
        R+=b*Poly([0]*l+[1])*Poly(p)**2
    # Add a nonnegative polynomial cancelling the highest power.
    gap=comb(2*n,n)*Poly([1,-1])
    for i,r in enumerate(nodes[:-1]):
        gap*=Poly([-r,1])**(1 if i==0 and n%2==0 else 2)
    q=R+gap
    # Powers of (1+cos theta)/2 in the cosine basis.
    terms=[q[j]/(4**j) for j in range(n+1)]
    a=[sum(terms[j]*comb(2*j,j-i) for j in range(i,n+1)) for i in range(n+1)]
    upper=a[0]+2*sum(abs(t) for t in a[1:])
    return lower,upper

def verify(row):
    n,s,w=read(row)
    a,b=compute(n,s,w)
    need(a*10**10>row['lo'] and b*10**10<row['hi'])
    return n,row['lo'],row['hi']

if __name__=='__main__':
    rows=json.loads(Path(sys.argv[1] if len(sys.argv)>1 else 'designs.json').read_text())
    need(type(rows) is list and len(rows)>0)
    print('order, lower and upper bounds in units of 1e-10')
    for row in rows:
        print(*verify(row),flush=True)
