# Exact check for Erdos #420: F(n) = tau((n+k)!)/tau(n!), k = floor(log n), with tau(m!) from Legendre, Fractions.
import sys, math
from fractions import Fraction
X=int(sys.argv[1]); M=X+64
sv=bytearray([1])*(M+1); sv[0]=sv[1]=0
for i in range(2,int(M**.5)+1):
    if sv[i]: sv[i*i::i]=bytearray(len(sv[i*i::i]))
P=[i for i in range(M+1) if sv[i]]
def leg(n,p):
    s=0
    while n: n//=p; s+=n
    return s
def tau_fact(m):
    r=1
    for p in P:
        if p>m: break
        r*=leg(m,p)+1
    return r
def k_of(n):
    k=int(math.log(n))
    while math.exp(k+1)<=n: k+=1
    while math.exp(k)>n: k-=1
    return k
bands={}
for n in range(3,X+1):
    k=k_of(n); F=Fraction(tau_fact(n+k),tau_fact(n))
    b=bands.setdefault(k,[0,0,0,None,None,None,None])
    b[0]+=1; b[1]+= F>=2; b[2]+= F<Fraction(3,2)
    if b[3] is None or F<b[3]: b[3],b[4]=F,n
    if b[5] is None or F>b[5]: b[5],b[6]=F,n
for k in sorted(bands):
    c,g2,l15,mn,nmn,mx,nmx=bands[k]; print(k,c,g2,l15,"%.9f"%float(mn),nmn,"%.9f"%float(mx),nmx)
