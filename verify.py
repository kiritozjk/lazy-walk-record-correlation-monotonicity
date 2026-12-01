from fractions import Fraction as F
from math import comb, factorial, log, pi, sqrt
from itertools import product
import sys
def c(k):return F(comb(2*k,k),4**k)
def d(k,s):
    if k==0:return F(1)
    return (1-s)*sum(comb(k-1,h)*(1-s)**h*s**(k-1-h)*c(h+1) for h in range(k))
def eleven():
    S=[F(i,8) for i in range(9)]
    Q=[[d(k,s) for k in range(17)] for s in S]
    # generating function coefficient and beta-integral independently
    for s,q in zip(S,Q):
        h=F(1);a=[h]
        for k in range(1,17):
            h=h*(F(1,2)-(k-1))*(-s)/k;a.append(h)
        for j in range(17):
            assert q[j]==sum(a[k]*c(j-k) for k in range(j+1))
            if j:
                moment=sum(comb(j-1,k)*s**(j-1-k)*(1-s)**(k+1)*c(k+1) for k in range(j))
                assert moment==q[j]
    nc=ng=0
    for q,r in zip(Q,Q[1:]):
        for n in range(2,17):
            for m in range(1,n):
                assert q[m]*(q[n-m]-q[n])>r[m]*(r[n-m]-r[n])>=0;nc+=1
                if r[n]:
                    assert q[n-m]/q[n]>r[n-m]/r[n]>1;ng+=1
    for s in S:
        for b in [F(i,8) for i in range(9)]:
            a=[F(0),F(1,2),(3-b*b)/8,(5-b*b)/16]
            qq=[F(1)]+[(1-s)*sum(comb(j-1,k)*(1-s)**k*s**(j-1-k)*a[1+k] for k in range(j)) for j in range(1,4)]
            assert qq[1]*(qq[2]-qq[3])==(1-s)**3*((1-b*b)+(1+3*b*b)*s)/32
    print('Astra 11: 153 generating function/moment checks; covariance',nc,'; relative',ng,'; 81 mixed-lattice formula checks PASS')

eleven()
