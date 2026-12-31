"""Exact and 86-bit interval certificates for order five in every dimension.

Run with Python 3.12 and python-flint 0.9.0. Optional arguments are
angular degrees 0,...,19 to test separately.
"""
import sys
from flint import fmpq_mpoly_ctx as C, fmpq as Q
from math import comb, prod
if not __debug__:
    raise RuntimeError("Enable Python assertions.")
poly_context=C.get(('u','v','w'))
u,v,w=poly_context.gens()
def Kf(x,dx,y,dy,b,db):
 # x=X/dx,y=Y/dy,b=B/db
 j=0
 t=dx*db
 c=4*t*t*dy
 den=lambda j:(x*db+dx*(b-db*j))**2*dy+t*t*y
 F=0;D=1;h=1
 for j in range(4):
    if j>0:D*=den(j)
    A=((x*db-dx*(b+db*j))**2-4*t*db*(x-dx*j))*dy+t*t*y
    for i in range(j+1,4):A*=den(i)
    F+=(-1)**j*comb(3,j)*A*h
    h*=Q(1,4)*(2*x-2*j*dx)*(2*x-(2*j+1)*dx)*db*db*dy
 return F,D

def positive(label,p):
    assert p[(0,0,0)]>0 and min(p.coeffs())>0
    powers={}
    for (i,j,k),val in p.terms():
        powers.setdefault((i,j),set()).add(k)
    missing=[(i,j)for (i,j),s in powers.items() if s!=set(range(9))]
    print(label, len(p), "missing", missing, flush=True)
    assert not missing

def tail():
    X=10+u
    b=Q(1,2)+Q(2,3)*w
    db=1+w
    Y=3*X*v
    dy=1+v
    A,D=Kf(X,1,Y,dy,b,db)
    positive('low', (3*X**2*dy-Y)*D*dy*db**2+Q(3,2)*(X**2*dy+Y)*A)
    A,D=Kf(X,1,3*X+v,1,b,db)
    positive('middle', A)
    A,D=Kf(X,1,3*X**2+v,1,b,db)
    positive('high', A-Q(1,2)*(3*X**2+v)*db**2*D)
    A,D=Kf(10*u,1+u,576+v,1,b,db)
    positive('high at small x', A-Q(1,2)*(576+v)*db**2*(1+u)**2*D)

tail()
from flint import arb as R, acb, fmpq as Q, ctx
from functools import lru_cache
from math import prod,comb
from time import time
ctx.prec=86
@lru_cache(maxsize=160000)
def val(w,t):
    if t == 0:
        return R(w).lgamma(), R(w).digamma()
    a = acb(R(w),R(t)).lgamma()
    return a.real,a.imag / R(t)
def interval(l,r):
    return R(l).union(R(r))
def check(k,lo,hi,L,U,branch):
    x=Q(k,2)
    a=interval(lo,hi); t=interval(L,U); y=interval(L*L,U*U)
    z=x+(a-1)/2
    q2=z*z+y
    b=(3+a)/6
    p=(3*z+6)*z+2-y
    W=0
    for j in range(min(3,k//2)+1):
        D=prod(((x+b-i)**2+y for i in range(1,j+1)))
        W+=Q((-1)**j*comb(3,j)*prod(k-i for i in range(2*j)),4**j)*((x-j-b)**2-4*(x-j)+y)/D
    m=(lo+hi)/2; r=(hi-lo)/2
    Gm=(R(3+m)).lgamma()
    def ratio(w,v):
        return (val(w,L)[0]-val(v,L)[0]).union(val(w,U)[0]-val(v,U)[0])
    q=x+(m+1)/2
    d=Q(1,8) if branch==0 else Q(1,2)
    V=d*(2*(2*b+3))*(Gm-R(5+m/3).lgamma()+2*ratio(x+(3+m)/6,q)+R(0,R(r*12).upper())).exp()
    P=p+V*q2*W
    if branch: return P>0
    c=Q(9,10)
    w=x+Q(-12,25)+m/2
    W1=z+Q(1,50)
    wr=W1*W1+y
    A=x+Q(3,2)
    B=x+Q(12,25)
    C=w+1
    eA=val(A,L)[1].union(val(A,U)[1])
    eB=val(B,L)[1].union(val(B,U)[1])
    eC=val(C-r/2,L)[1].union(val(C+r/2,U)[1])
    J=eA-eB; K=eA-eC; M=eB-eC
    hA=ratio(A,q);hB=ratio(B,q);hC=ratio(C,q)
    def factor(f,g,d):
        return (Gm+f+g-R(d).lgamma()+R(0,R(r*12).upper())).exp()
    T1=factor(hA,hB,Q(99,50))*J*(t*J).sinc()
    T2=factor(hA,hC,1+Q(1,50)+m/2)*((t*K).cos()+W1*K*(t*K).sinc())
    T3=factor(hB,hC,1+m/2)*((t*M).cos()+W1*M*(t*M).sinc())*(a/2)
    P+=c*q2*(T1+(T3-T2)/wr)
    return P>0
def rec(k,lo,hi,L,U,b,depth=0):
    if check(k,lo,hi,L,U,b):return 1
    if depth>36:raise RuntimeError((k,lo,hi,L,U,b))
    if (hi-lo)*(max(Q(k,2),U,1)*16)>U-L:
        m=(lo+hi)/2
        return rec(k,lo,m,L,U,b,depth+1)+rec(k,m,hi,L,U,b,depth+1)
    m=(L+U)/2
    return rec(k,lo,hi,L,m,b,depth+1)+rec(k,lo,hi,m,U,b,depth+1)

def go():
    ks=list(map(int,sys.argv[1:])) if sys.argv[1:] else list(range(20))
    assert set(ks)<=set(range(20))
    total=[0,0]
    for k in ks:
        for b,lo,hi in [(0,Q(0),Q(7,10)),(1,Q(3,5),Q(1))]:
            size=rec(k,lo,hi,Q(0),Q(24),b)
            print(k,b,size,flush=True)
            total[b]+=size
    print('totals', *total, flush=True)
    if ks==list(range(20)):assert total==[65860,36167]
go()

