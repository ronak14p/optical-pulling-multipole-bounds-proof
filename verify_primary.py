"""Exact VSH differentiation, Gaussian moments, continuants and Sylvester determinants."""
import json, math, itertools, copy
from fractions import Fraction as F
from pathlib import Path
if not __debug__: raise RuntimeError("assertions required")
data=json.loads((Path(__file__).parent/'certificates/data.json').read_text())
def add(*ps):
 return [sum(a) for a in itertools.zip_longest(*ps,fillvalue=0)]
def mul(a,b):
 z=[0]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b): z[i+j]+=u*v
 return z
def scale(a,c):return [u*c for u in a]
def diff(a):return [i*v for i,v in enumerate(a) if i]
def ev(a,x):
 y=0
 for v in reversed(a): y=y*x+v
 return y
def leg(n):
 a,b=[0],[1]
 for j in range(1,n+1):a,b=b,scale(add([0]+scale(b,2*j-1),scale(a,1-j)),F(1,j))
 return b
def b2(l,m):return F((l*l-m*m)*(l*l-1),l*l*(4*l*l-1))
def quadrature(n,k):
 assert 2*n-1 >= k >= 2*6+1  # k also counts Fourier nodes
 # GL node polynomial. Reduce products modulo P_n before applying interpolatory weights.
 p=leg(n)
 def integ(a):
  a=a[:]
  while len(a)>n:
   i=len(a)-1-n
   a=add(a,[0]*i+scale(p,-a[-1]/p[-1]))[:-1]
  return sum(v*F(2,i+1) for i,v in enumerate(a) if not i%2)
 for i in range(k+1):assert integ([0]*i+[1])==(0 if i%2 else F(2,i+1))
 modes={}
 for m in range(-6,7):
  r=abs(m)
  for s in (-1,1):
   for l in range(max(1,r),7):
    a=leg(l)
    for _ in range(r):a=diff(a)
    z=add(mul([s*m,r],a),mul([-1,0,1],diff(a))) if r else diff(a)
    if z[-1]<0:z=scale(z,-1)
    modes[m,s,l]=z
 entries={};count=0
 for (m,s,l),a in modes.items():
  for (j,h,d),b in modes.items():
   count+=1
   if h!=s:continue # pointwise circular vectors
   if m!=j:
    assert (m-j)%k # exact roots-of-unity sum
    continue
   w=[1]
   for _ in range(abs(m)-1 if m else 1):w=mul(w,[1,0,-1])
   def ip(a,b,i=0):return integ([0]*i+mul(w,mul(a,b)))
   A,B=ip(a,a),ip(b,b)
   assert A>0 and B>0 and ip(a,b)==(A if l==d else 0)
   z=ip(a,b,1)
   if s==1 and l<=d<=2:entries[m,l,d]=z/A if l==d else z*z/(A*B)
   if l==d:assert z==A*F(m*s,l*(l+1))
   elif abs(l-d)==1:assert z>0 and z*z==A*B*b2(max(l,d),m)
   else:assert z==0
 return entries,count
def roots(R):
 assert len(R)==6
 a,b=[0],[1]
 for n in range(1,7):
  a,b=b,add(mul([-F(1,n*(n+1)),1],b),scale(a,-b2(n,1)))
  p,v=R[str(n)]
  assert p[0]>0 and math.gcd(*p)==1 and p[::-1]==scale(b,p[0])
  x=F(v,10**15)
  assert ev(b,x)<=0<ev(b,x+F(1,10**15))
  z=diff(b)
  while z:
   assert ev(z,x)>0
   z=diff(z)
def det(rows):
 if len(rows)==1:return rows[0][0]
 return sum((-1)**i*u*det([r[:i]+r[i+1:] for r in rows[1:]]) for i,u in enumerate(rows[0]) if u)
def pol(q):
 N=[-5*q*q+8*q-3,10*q*q-10*q+4]
 D=[-1,-10,15]
 W=scale(add(mul(add(scale(N,2),mul([-q,1],diff(N))),D),scale(mul(mul([-q,1],N),diff(D)),-1)),F(1,2))
 return N,D,W
def curves(c):
 # At t=1/2, C=7/4+5q/2-15q²/4>=1. At t=1, C=2(5q²-1)<=0.
 # C(0)>0 and its leading coefficient <= -10q for 0<=5q²<=1.
 # Thus 1/2<tc<=1. S+C below is positive there for q>0.
 assert 5*F(3,5)-3==0  # S(0,T), T²=3/5
 for q in range(17):
  N,D,W=pol(q)
  C=[3-5*q*q,10*q-10*q*q,25*q*q-10*q-5]
  assert ev(C,F(1,2))==F(7,4)+F(5,2)*q-F(15,4)*q*q
  assert ev(C,1)==2*(5*q*q-1)
  R=[2*q,5*q*q+1];K=[-1,0,5]
  lhs=add(mul(add(scale(R,2),mul([-q,1],diff(R))),K),
          scale(mul(mul([-q,1],R),diff(K)),-1))
  S=[5*q*q-3,0,25*q*q+5]
  assert lhs==mul([q,1],S)
  assert add(S,C)==[0,10*q*(1-q),10*q*(5*q-1)]
  for t in range(4):assert ev(S,t)+ev(C,t)==10*q*t*((1-t)+q*(5*t-1))
  rows=[[0]*i+P+[0]*(5-i-len(P)) for P in (C,W) for i in range(6-len(P))]
  a,b,d,e=c['res']
  assert det(rows)==a*(q-1)**b*(5*q*q-1)**d*(15*q*q-10*q-1)**e
  assert ev(W,1)==2*(3*q-1)*ev(c['switch'][::-1],q)
  for t in range(2,10):
   u=ev(D,t);v=5*t*t-1;f=5*q*t-q-t+1
   assert ev(C,t)==sum(x*y for x,y in zip(c['cross'],[q*q*t*t,q*q*t,q*q,q*t*t,q*t,t*t,1]))
   assert (1+q)*ev(N,t)*v-(1-q)*(5*q*q*t+2*q+t)*u==f*ev(C,t)
   assert 2*ev(N,t)*(3*t-1)-(1-q*q)*u==f*(15*q*t-9*q-9*t+7)
   z=F(7-9*q,9-15*q)
   assert ev(C,z)*(9-15*q)**2==-2*(15*q*q-10*q-1)**2
   # resolvent from tridiagonal matrix
   for m in [-1,0,1]:
    w=F(3,4)*(1+q*m)**2 if m else F(3,2)*(1-q*q)
    A=t-F(m,2);B=t-F(m,6);r=q-F(m,2);b=b2(2,m)
    h=w*(B+2*r+A*r*r/b)/(A*B-b)
    if m==1:assert h==F(15,2)*(1+q)**2*ev(N,t)/u
    elif m==0:assert h==F(15,2)*(1-q*q)*(5*q*q*t+2*q+t)/v
    else:assert h==F(15,2)*(1-q)**2*(10*q*q*t+5*q*q+10*q*t+8*q+4*t+3)/(15*t*t+10*t-1)
def sample(c):
 a,b,u,v=c['sample'];q=F(a,b);M=10**12
 N,D,W=pol(q);x=F(u,M);y=x+F(1,M)
 assert F(4,5)<x<y<1 and ev(W,x)<0<ev(W,y)
 # Convex tangent at x below minimum on bracket
 h=lambda t:F(15,4)*(1+q)**2*(t-q)**2*ev(N,t)/ev(D,t)
 slope=F(15,2)*(1+q)**2*(x-q)*ev(W,x)/ev(D,x)**2
 assert F(v,M)<h(x)+slope/M<h(x)<F(v+1,M)
def gap():
 # Sum of factor shifts is A*u²+B*u: match its first difference in i.
 shift=add(mul([F(3,2),1],[F(3,2),1]),scale(mul([F(1,2),1],[F(1,2),1]),-1))
 A=shift[1]/F(2);B=shift[0]-A
 assert shift==[A+B,2*A,0] and A==B==1
 # At a simple J0 zero, D²J0=0, DJ0=zJ0'/2. Taylor in z
 # cancels -(A D²+B D)J0, then x=1-z²/(2N²) reverses the sign.
 dz=B/2
 return -dz

def basic(c):
 a,b,d,e,u,v=c['counter']
 assert u+v==1 and F(a,b)*u+F(d,e)*v==-F(1,8)
 assert F(1,2)<F(a,b)<F(d,e)<1
 assert F(*c['asym'])==gap()
 for i in range(5):
  q=F(i,10);t=1-q
  assert F(*c['dip'])*(1-2*q)*(1+q)**2==F(3,8)*(1+q)**2*(t-q)**2/(t-F(1,2))
 roots(c['roots']);sample(c);curves(c)
 E,count=quadrature(*c['grid'])
 assert sorted(c['branches'])==sorted(m for m,l,d in E if l==d==2)
 a,b,d,e=c['diag']
 assert (F(a,b),F(d,e))==(E[1,1,1],E[1,2,2])
 a,b,d,e=c['off']
 assert (F(a,b),F(d,e))==(E[1,1,2],E[0,1,2])
 return count
if __name__=='__main__':
 print('GL x Fourier: exact entries',basic(data))
 print('PASS continuants, roots, cap counterexample, cone identities/resultant, tangent bound')
 for key in data:
  bad=copy.deepcopy(data)
  if key=='roots':bad[key]['6'][1]+=1
  elif key=='grid':bad[key][0]=bad[key][1]//2
  elif key=='counter':bad[key]=[1,2,33,56,8,-7]
  else:bad[key][0]+=1
  try:basic(bad)
  except AssertionError:continue
  raise RuntimeError('accepted '+key)
 print('REJECT first entry +1 (roots L6 lower +1, grid underorder, counter p=1/2):',*data)

# Exact witness at the grazing endpoint, in scaled coordinates (1,sqrt(b)).
# d=-(t-G)^(-1)t a, t^2=3/5, a=(1,0), b=1/5.
b=F(1,5);tt=F(3,5);d1=-tt/(tt-b);d2=-1/(tt-b) # actual second entry sqrt(b)*t*d2
assert d1*d1+b*tt*d2**2==-2*d1
assert d1-b*d2==-1 and tt*d2==d1
assert 2*b*d1*d2*F(3,4)==F(9,8)
# I-2P is unitary for P=d d*/||d||^2, hence full passive extension.
for q in (F(0),F(1,5),F(2,5)):
 t=1-q
 assert (t-q)**2/(t-F(1,2))==4*(F(1,2)-q)
 assert (1+q)**2/(t-F(1,2))>=2*(1-q*q)/t
# moments of a cap and nonzero residual outside the retained channel
for q in (F(0),F(1,2),F(99,100)):
 moments=[sum(F(3*c,8)*(1-q**(i+j+1))/(i+j+1) for j,c in enumerate([1,2,1])) for i in range(3)]
 A,B,C=moments
 assert A*C>B*B
 # scalar branch stationarity t^2-t=(C-B)/A
 assert A+4*(C-B)>0
print('PASS grazing primal/dual and passivity, dipole branches, finite cap moment tests')
# Q(T), T^2=3/5. Check both grazing Mie ratios by multiplying by tI-G.
def prod(a,b):
 return (a[0]*b[0]+tt*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
for m in (-1,1):
 R=(3,F(5*m,2));S=(0,-F(3*m,2))
 X=prod((-F(m,2),1),R);Y=prod((-F(m,6),1),S)
 assert tuple(X[i]+F(m,2)*S[i] for i in (0,1))==(0,1)
 assert tuple(Y[i]+F(3*m,10)*R[i] for i in (0,1))==(0,1)
# Asymptotic coefficient from successive hypergeometric factors
for n in range(21):
 assert sum((F(3,2)+i)**2-(F(1,2)+i)**2 for i in range(n))==n*(n+1)
print('PASS exact parity obstruction ratios and hypergeometric shift')
# Mixed branch witness q=1/5. Compute rational coordinates with second component
# divided by sqrt(v). Clear all denominators and reduce modulo 15t²-4t-7.
def reduce2(p):
 p=p[:]
 while len(p)>2:
  k=p.pop()
  p[-1]+=k*F(4,15);p[-2]+=k*F(7,15)
 return p+[0]*(2-len(p))
q=F(1,5)
values=[]
for m in [0,1]:
 v=b2(2,m);r=q-F(m,2);A=[-F(m,2),1];B=[-F(m,6),1]
 den=add(mul(A,B),[-v]);U=mul([q,-1],add(B,[r]));V=mul([q,-1],add([1],scale(A,r/v)))
 dot=add(U,scale(V,r))
 debt=add(mul(U,U),scale(mul(V,V),v),scale(mul(dot,den),2))
 # D times den², positive at j=1 and negative at j=0
 p=reduce2(debt)
 for t in [F(82,100),F(84,100)]:assert (2*m-1)*ev(p,t)>0
 value=scale(mul([q,-1],dot),F(3,8)*(1+q)**2 if m else F(3,4)*(1-q*q))
 values.append((value,den))
(x,y),(u,v)=values
assert reduce2(add(mul(x,v),scale(mul(u,y),-1)))==[0,0]
assert ev([-7,-4,15],F(82,100))<0<ev([-7,-4,15],F(84,100))
print('PASS mixed cone q=1/5, equal dual values and opposite primal deficits')
