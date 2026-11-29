"""Independent numerical check (written separately from the proof note).
Part 1: Theorem 1 and all twelve Bala combinations, exact arithmetic.
Part 2: the note's table, identity (1) and Lemma 1.
Run: python3 independent_check.py   (standard library only)"""
import sys, time
from fractions import Fraction as F

from fractions import Fraction
def apery_pair(n):
    # A(n)=sum C(n,k)^2 C(n+k,k)^2 ; B(n)=sum C(n,k)^2 C(n+k,k)
    A=B=0; c1=1; c2=1  # c1=C(n,k), c2=C(n+k,k)
    for k in range(n+1):
        t=c1*c1*c2; B+=t; A+=t*c2
        c1=c1*(n-k)//(k+1); c2=c2*(n+k+1)//(k+1)
    return A,B
memo={}
def V(n):
    if n not in memo:
        a,b=apery_pair(n); a1,b1=apery_pair(n-1); memo[n]=(a,a1,b,b1)
    return memo[n]
def inv(x,m): return pow(x,-1,m)
def combos(v,m):
    a,a1,b,b1=[x%m for x in v]
    bi=inv(b,m)
    return [ (a+7*a1)%m, pow(a,5,m)*pow(a1,7,m)%m, (b+b1)%m, pow(b,3,m)*b1%m,
             (5*a-14*b)%m, pow(a,25,m)*pow(bi,42,m)%m, (5*a1-2*b1)%m, (pow(a1,5,m)-pow(b1,2,m))%m,
             (5*a+14*b1)%m, pow(a,25,m)*pow(b1,14,m)%m, (5*a1+2*b)%m, pow(a1,5,m)*pow(b,6,m)%m ]
cases=[(5,2),(5,3),(5,4),(7,2),(7,3),(11,2),(11,3),(13,2),(13,3),(17,2),(19,2),(23,2)]
# prime level
bad=[]
for p in [5,7,11,13,17,19,23,29,31,37,41,43]:
    m=p**5
    if combos(V(p),m)!=combos(V(1),m): bad.append(("prime",p,[i for i,(x,y) in enumerate(zip(combos(V(p),m),combos(V(1),m))) if x!=y]))
print("prime-level failures:",bad)
for p,r in cases:
    t0=time.time(); N=p**r; Q=N//p; M=p**(3*r+3)
    vN,vQ=V(N),V(Q)
    ok_combo = combos(vN,M)==combos(vQ,M)
    U2=sum(pow(k,-2,M) for k in range(1,N) if k%p)%M
    i2=inv(2,M); w=[-7,1,-5*i2,5*i2]
    pred=[N*N*U2*wi % M for wi in w]
    diff=[(x-y)%M for x,y in zip(vN,vQ)]
    # also check 3r (Straub) and whether 3r+4 would hold (sharpness)
    M4=p**(3*r+4)
    sharper = combos(vN,M4)==combos(vQ,M4)
    print(f"p={p} r={r}: 12 combos mod p^(3r+3): {ok_combo}; Theorem1 vector: {diff==pred}; also mod p^(3r+4)? {sharper}  ({time.time()-t0:.1f}s)",flush=True)

# ---------------- Part 2 ----------------
from fractions import Fraction as F
def vp(x,p):
    x=F(x)
    if x==0: return 10**9
    v=0; a,b=x.numerator,x.denominator
    while a%p==0: a//=p; v+=1
    while b%p==0: b//=p; v-=1
    return v
specs={'A':(2,lambda x:(1+x)**2,0),'A1':(2,lambda x:(1-x)**2,0),'B':(1,lambda x:1+x,0),'B1':(1,lambda x:-3+2*x,1)}
def W(n,s,Z):
    f=lambda x:(1-x)**2*(1+x)**s; tot=F(0); pre=F(1)
    for i in range(1,n+1):
        x=F(n,i); tot+=x*x*Z(x)*pre; pre*=f(x)
    return tot
# table check
for n in range(1,12):
    a,b=apery_pair(n); a1,b1=apery_pair(n-1)
    for key,val in (('A',a),('A1',a1),('B',b),('B1',b1)):
        s,Z,extra=specs[key]
        assert 1+extra+W(n,s,Z)==val,(key,n)
print("table: A,A(n-1),B,B(n-1) = const + W(n) OK for n<12")
# identity (1)
def ident(p,r,s,Z):
    N=p**r;Q=N//p
    f=lambda x:(1-x)**2*(1+x)**s; g=lambda x:x*x*Z(x)
    lhs=W(N,s,Z)-W(Q,s,Z)
    a,b=F(1),F(0); rhs=F(0); P=F(1)
    for i in range(1,N):
        if i%p==0:
            j=i//p; x=F(Q,j)
            rhs+=P*((a-1)*g(x)-(f(x)-1)*b)
            P*=f(x)
        y=F(N,i)
        if i%p: a,b=a*f(y), a*g(y)+b   # F(J)=prod D in increasing order: [[a,b],[0,1]]*[[f,g],[0,1]]
    j=Q; x=F(1); rhs+=P*((a-1)*g(x)-(f(x)-1)*b)
    return lhs==rhs
for p,r in [(5,2),(7,2),(5,3)]:
    print("identity (1)",p,r,[ident(p,r,*specs[k][:2]) for k in specs])
# Lemma 1
for p,r in [(5,2),(5,3),(7,2),(7,3),(11,2),(13,2)]:
    N=p**r; hm=lambda m: sum(F(1,k**m) for k in range(1,p))
    U=lambda m,J: sum(F(1,k**m) for k in range(1,J) if k%p)
    c=U(2,N)/N; d=hm(4)/p; bad=[]
    for J in range(p,N+1,p):
        t=vp(J,p)
        if vp(U(2,J)-(c*J+d*J**3),p) < t+3: bad.append(('U2',J))
        if vp(U(1,J)-(-c*J*J/2-d*J**4/4),p) < 2*t+3: bad.append(('U1',J))
        if vp(U(3,J),p) < (2*t if p>=7 else 2*t-1): bad.append(('U3',J))
    print("Lemma1",p,r,"failures:",bad[:5])
