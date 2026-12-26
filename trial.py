"""Independent exact verification of the quadrature formula by moment determinants."""
from fractions import Fraction as F
from math import comb, isqrt
from flint import fmpq, fmpq_mat
from certify import need

def rational(r):
    return fmpq(r.numerator,r.denominator)

def test(n):
    H=[F(0)]
    for i in range(1,n+1):
        H.append(H[-1]+F(1,i))
    m=n//2
    E=F(1,n*comb(n-1,(n-1)//2)**2)
    t=F(1,2*isqrt(n)+2)
    need(t*(H[m]+H[n-1-m])<1)
    moment=[rational(1-t*h) for h in H]
    moment[n]+=rational(t*E)
    v=F(0)
    for k in range(m+1):
        l=n-2*k
        def det(a):
            if not a:return fmpq(1)
            return fmpq_mat([[moment[l+i+j] for i in range(a)] for j in range(a)]).det()
        rat=comb(n,k)**2*det(k+1)/det(k)
        if k:
            d=F(1,k)+F(1,n-k)
            val=t*d-t*t*d*d/(1-t*(H[k-1]+H[n-k-1]))
        else:
            val=1-t*H[n]
        val+=comb(n,k)**2*t*E
        need(rational(val)==rat)
        v+=(1 if l==0 else 2)*val
    loss=sum((F(1,k)+F(1,n-k))**2/(1-t*(H[k-1]+H[n-k-1])) for k in range(1,n))
    need(v==2+t*(comb(2*n,n)*E-F(2,n))-t*t*loss)
    return m+1

if __name__=='__main__':
    print('rational mode checks through order 40',sum(map(test,range(2,41))))
