"""Bernstein Jacobi series, Gaussian generating function, inertia and quotient algebra."""
from fractions import Fraction as Q
from math import comb,gcd
import json,copy
from pathlib import Path
if not __debug__:raise SystemExit("enable asserts")
cert=json.loads(Path(__file__).with_name("certificates").joinpath("data.json").read_text())
def jac(n,a,b):
 # coefficients of (x-1)^(n-i)(x+1)^i, common power of two omitted
 return [comb(n+a,i)*comb(n+b,n-i) for i in range(n+1)]
def mon(j):
 n=len(j)-1
 return [sum(c*comb(i,r)*comb(n-i,k-r)*(-1)**(n-i-k+r)
             for i,c in enumerate(j) for r in range(max(0,k-n+i),min(i,k)+1))
         for k in range(n+1)]
def gaussian(n):
 # series of integral [(P(z)-P(x))/(z-x)] dx / P(z) at infinity
 p=mon(jac(n,0,0));M=[]
 for k in range(2*n):
  numerator=sum(Q(2*p[j],j-n+k+1) for j in range(max(0,n-k),n+1) if (j-n+k)%2==0)
  M.append((numerator-sum(p[n-i]*M[k-i] for i in range(1,min(k,n)+1)))/p[n])
 return M
def check_grid(z):
 n,k=z['grid']
 assert 2*n-1>=k>=13  # x times two degree-six modes, k Fourier nodes
 M=gaussian(n)
 assert all(v==(0 if i%2 else Q(2,i+1)) for i,v in enumerate(M))
 def measure(a,b,h):
  return sum(comb(a,i)*comb(b,j)*(-1)**i*M[i+j+h] for i in range(a+1) for j in range(b+1))
 table={(a,b,h):measure(a,b,h) for a in range(13) for b in range(13-a) for h in (0,1)}
 modes=[(s,m,l) for l in range(1,7) for m in range(-l,l+1) for s in (1,-1)]
 def gram(s,m,l,r,h):
  a,b=abs(m-s),abs(m+s);p=jac(l-max(1,abs(m)),a,b);z=jac(r-max(1,abs(m)),a,b)
  return sum(u*v*(-1)**(len(p)+len(z)-2-i-j)*table[a+len(p)+len(z)-2-i-j,b+i+j,h]
     for i,u in enumerate(p) for j,v in enumerate(z))
 assert sorted(z['branches'])==sorted({s*m for s,m,l in modes if l==2})
 for s,m,l in modes:
  for t,j,r in modes:
   if s!=t:assert 1+s*t==0
   elif j!=m:assert gcd(abs(j-m),k)<k
   else:
    u=gram(s,m,l,l,0);v=gram(s,m,r,r,0)
    assert min(u,v)>0 and gram(s,m,l,r,0)==(u if r==l else 0)
    x=gram(s,m,l,r,1);d=max(l,r)
    if s==1 and r==l and m==1 and l<=2:
     assert Q(*z['diag'][2*l-2:2*l])*u==x
    if s==1 and l==1 and r==2 and m in (1,0):
     assert Q(*z['off'][2-2*m:4-2*m])*u*v==x*x
    if r==l:assert x*l*(l+1)==s*m*u
    elif abs(r-l)==1:assert x>0 and x*x*d*d*(4*d*d-1)==u*v*(d*d-1)*(d*d-m*m)
    else:assert not x
 return len(modes)**2
def check_roots(R):
 assert sorted(R)==list("123456")
 for i in range(1,7):
  v=mon(jac(i,0,2));p,num=R[str(i)]
  assert [x//gcd(*v) for x in v[::-1]]==p
  for step in (0,1):
   x=Q(num+step,10**15)
   for j in range(-i,i+1):
    y=None
    for l in range(max(1,abs(j)),i+1):
     y=x-Q(j,l*(l+1))-(Q((l*l-1)*(l*l-j*j),l*l*(4*l*l-1))/y if y is not None else 0)
     if l==i and j==1 and not step:assert y<=0
     else:assert y>0
def val(p,x):return sum(c*x**i for i,c in enumerate(p))
def cubic(q):
 return [30*q**3-40*q*q+9*q+3,-75*q**3+130*q*q-70*q+9,
         75*q**3-175*q*q+130*q-40,75*q*q-75*q+30]
def algebra(z):
 # C(0)>0>A on 0<=q²<=1/5 (q>=0). The identities below give
 # C(1/2)>=1 and C(1)<=0, hence 1/2<tc<=1. At C=0 both terms
 # in S+C are nonnegative and q*(5t-1)>0 for q>0.
 def sign(q2,t2):return 25*q2*t2+5*q2+5*t2-3
 assert sign(0,Q(3,5))==0
 for i in range(1,19):
  q=Q(i,23)
  a,b,c,d,e,f,g=z['cross']
  A=a*q*q+d*q+f;B=b*q*q+e*q;C=c*q*q+g
  assert A/4+B/2+C==1+Q(3,4)*(1-5*q*q)+5*q/2
  assert A+B+C==2*(5*q*q-1)
  w,x,y,h=cubic(q)
  # W modulo A t^2+B t+C
  l=x-y*B/A+h*(B*B-A*C)/A**2
  r=w-y*C/A+h*B*C/A**2
  k,i1,i2,i3=z['res']
  assert A**3*(r*r-l*r*B/A+l*l*C/A)==k*(1-q)**i1*(5*q*q-1)**i2*(15*q*q-10*q-1)**i3
  assert w+x+y+h==2*(3*q-1)*val(z['switch'][::-1],q)
  for j in range(1,9):
   t=1+Q(j,13);D=15*t*t-10*t-1;K=5*t*t-1
   # Bidegree <= (3,3), tested on 18 x 8 distinct rationals.
   R=(5*q*q+1)*t+2*q
   S=sign(q*q,t*t)
   assert (2*R+(t-q)*(5*q*q+1))*K-10*t*(t-q)*R==(t+q)*S
   assert S+A*t*t+B*t+C==10*q*t*((1-t)+q*(5*t-1))
   def calc(m):
    if abs(m)==2:return 5*(1-q*q)*(1+m*q/2)**2/4/(t-Q(m,6))
    a=t-Q(m,2);b=t-Q(m,6);u=q-Q(m,2);v=Q(4-m*m,20)
    weight=3*(1-q*q)/2 if not m else 3*(1+m*q)**2/4
    # components in basis with second coordinate scaled by sqrt(v)
    Y=(a*u+v)/(a*b-v);X=(1+Y)/a
    return weight*(X+Y*u/v),weight*(X*X+Y*Y/v)
   H,J=calc(1);F=5*q*t-q-t+1
   assert 2*H-(t-q)*J==15*(1+q)**2*val(cubic(q),t)/D**2
   assert H-calc(0)[0]==15*(q+1)*F*(A*t*t+B*t+C)/(2*K*D)
   assert H-calc(2)==15*(q+1)**2*F*(15*q*t-9*q-9*t+7)/(4*(3*t-1)*D)
   assert calc(0)[0]-calc(-1)[0]==15*(1-q)*(5*q*t+q+t+1)*(A*t*t+B*t+C+20*q*t*(q+t))/(2*K*(D+20*t))
def witness(z):
 a,b,u,v=z['sample'];q=Q(a,b)
 lo,hi=Q(4,5),Q(1)
 for _ in range(80):
  t=(lo+hi)/2
  if val(cubic(q),t)>0:hi=t
  else:lo=t
 assert int(lo*10**12)==u==int(hi*10**12)
 # positive Schur complement terms, interval endpoint evaluation
 def H(t):
  return 3*(1+q)**2/8*(1/(t-Q(1,2))+(q-Q(1,2)+Q(3,20)/(t-Q(1,2)))**2/(Q(3,20)*(t-Q(1,6)-Q(3,20)/(t-Q(1,2)))))
 assert int((lo-q)**2*H(hi)*10**12)==v==int((hi-q)**2*H(lo)*10**12)
def verify(z):
 check_roots(z['roots'])
 a,b,c,d,u,v=z['counter']
 assert -8*(a*u*d+c*v*b)==b*d and u+v==1
 assert Q(1,2)<Q(a,b)<Q(c,d)<1
 # Sum of the squared-shift differences is cubic at most, zero at u=0.
 # Recover the D² and D coefficients from u=1,2 and verify by interpolation.
 def total(u):return sum(Q((2*i+3)**2-(2*i+1)**2,4) for i in range(u))
 quadratic=(total(2)-2*total(1))/2
 linear=total(1)-quadratic
 assert all(total(u)==quadratic*u*u+linear*u for u in range(5))
 # D²J0 vanishes at the root. Linear Taylor cancellation requires
 # 2*delta_z/j = linear in units N^-2. x=1-z²/(2N²) negates delta_z/j.
 assert 2*Q(*z['asym'])+linear==0
 for i in range(10):
  q=Q(i,20);w=3*(1+q)**2/8
  assert Q(*z['dip'])*(1-2*q)*(1+q)**2==4*w*(Q(1,2)-q)
  assert (1-2*q)*(1-q*q)*Q(3,4)/(1-q)<=2*w
 witness(z);algebra(z)
 return check_grid(z)
if __name__=='__main__':
 print("PASS Padé GL and Fourier pairs",verify(cert))
 print('PASS Jacobi primitive polynomials, LDL inertia all blocks, rational cone identities, norm resultant, Schur enclosure')
 for key in cert:
  z=copy.deepcopy(cert)
  if key=='roots':z[key]['3'][0][-1]-=1
  elif key=='grid':z[key][1]=2*z[key][0]
  elif key=='counter':z[key]=[55,64,1,1,8,-7]
  else:z[key][-1]-=1
  try:verify(z)
  except AssertionError:continue
  raise ValueError('accepted '+key)
 print('REJECT last entry -1 (roots L3 constant -1, grid degree 2n, counter r=1):',*cert)

# Grazing reflection. Coordinates in Q(sqrt(3)), second component stored divided by sqrt(3).
a,b=Q(-1,2),Q(-1,2)
assert a*a+3*b*b==1
assert a*b-b*a==0
assert 2*(a-1)*b*Q(3,4)==Q(9,8)
# equality at the switch, and derivative of H0 there positive, in q^2=1/5
assert 25*Q(1,5)+5*Q(1,5)+5-3>0
# Simpson on two subintervals with Richardson correction, exact through degree five
for q in (Q(0),Q(1,2),Q(99,100)):
 def moment(i):
  return (1-q)*sum(Q(w,90)*Q(3,8)*(1+x)**2*x**i for j,w in enumerate([7,32,12,32,7]) for x in [q+(1-q)*j/4])
 A,B,C=map(moment,range(3))
 assert A*C>B*B and C-B+A/4>0
print('PASS grazing reflection, dipole and finite cap tests')
# Inverse matrix ratios at q=0, using coefficient pairs in sqrt(15).
for m in (-1,1):
 # denominator t²-2mt/3-1/15
 D,E=Q(8,15),-Q(2*m,15)
 for (a,b),c in [((3,Q(m,2)),Q(2*m,3)),((0,-Q(3*m,10)),Q(4*m,5))]:
  assert a*D+15*b*E==Q(3,5) and a*E+b*D==-c/5
assert Q(3,20)!=Q(27,120)
for i in range(22):
 assert (2*i+3)**2-(2*i+1)**2==4*((i+1)*(i+2)-i*(i+1))
print('PASS Cramer ratios at grazing, incompatible powers, shift differences')
# q=1/5 independent mixed check via t=(2+sqrt(109))/15 and derivative formulas.
# Compare h0 and h1 by cross multiplication in Q(sqrt(109)).
def tensor(a,b):return a[0]*b[0]+109*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def linear(a,b,c):
 return (a*Q(113,225)+b*Q(2,15)+c,a*Q(4,225)+b*Q(1,15))
q=Q(1,5)
assert linear(-6,Q(8,5),Q(14,5))==(0,0)
assert tensor(linear(0,(1+q)*(10*q*q-10*q+4),(1+q)*(-5*q*q+8*q-3)),linear(5,0,-1))==tensor(linear(0,(1-q)*(5*q*q+1),2*q*(1-q)),linear(15,-10,-1))
w,x,y,h=cubic(q)
s,b=linear(y+h*Q(4,15),x+h*Q(7,15),w)
for j in [10,11]:
 assert s+b*j<0
assert (25*q*q+5)*Q(4,5)**2+5*q*q-3>0
print('PASS mixed cone radical equality and active slope signs')
