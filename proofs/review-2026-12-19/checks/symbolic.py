"""Symbolic local second variation, Mobius multiplier, thresholds and calibration.
No path coefficients or measured Hessians enter. All identities are exact.
"""
import sympy as s
from sympy import Rational as Q
import json
passed=[]
def zero(tag,expr):
    y=s.factor(s.simplify(expr))
    if y!=0:
        raise ArithmeticError((tag,str(y)))
    passed.append(tag)
e,u,up,upp,wp,wpp,d,r,rp=s.symbols("e u u1 u2 w1 w2 d rho rhop",real=True)
a,R,A,K,l=s.symbols("a R A K lambda",positive=True)
m=s.symbols("m",real=True)
# Components of Y' and Y'' in the rotating radial basis. Gamma=R*Y.
v=s.Matrix([e*up,1+e*u,e*wp])
v2=s.Matrix([e*upp-1-e*u,2*e*up,e*wpp])
J=s.sqrt(v.dot(v))
omega=(v[0]*v2[1]-v[1]*v2[0])*v[2]/((v[0]**2+v[1]**2)*J)
def taylor(g,j):
    return s.diff(g,e,j).subs(e,0)/s.factorial(j)
zero('connection first',taylor(omega,1)-wp)
zero('connection second',taylor(omega,2)+(u+upp)*wp)
# Use R times the density. Stationarity eliminates tension and then a^2-1.
T=(K+A*m*m*a*a)/R**2-l*(a*a-1)**2/4
Z=a+e*r
density=R**2*J*(T+l*(Z**2-1)**2/4)+K*(v2.dot(v2)/J**3-v.dot(v2)**2/J**5)
density+=A*((e*rp)**2+Z**2*(m+e*d+omega)**2)/J
stationary=l*R**2*(a**2-1)+2*A*m**2
zero('first variation modulo periodic derivatives',
     taylor(density,1)-(-2*K*upp+2*A*m*a*a*(d+wp))-stationary*a*r)
expected=K*((upp+u)**2+wpp**2-wp**2)-2*A*m*a**2*(u+upp)*wp
expected+=A*(a**2*(d+wp-m*u+2*m*r/a)**2+rp**2)+(l*R**2-6*A*m**2)*r**2
zero('quadratic density up to derivative of 2 K u up',
     taylor(density,2)-expected-2*K*(up**2+u*upp)-stationary*(a*u*r+3*r**2/2))
# Mode multiplier by elementary finite sums.
n,j=s.symbols("n j",integer=True,positive=True)
zero('Fourier sum',2*s.summation((n-j)*j,(j,1,n-1))-n*(n*n-1)/3)
h,b=s.symbols('h b',positive=True)
matrix=s.Matrix([[K*(n*n-1)+n*h,n*b],[n*b,K*n*n+n*h]])
zero('paired determinant',matrix.det()/n**2-((K*(n-1/n)+h)*(K*n+h)-b*b))
p,x,c=s.symbols('p x c',positive=True)
lam=p**2/(5*p-24)
zero('lambda lower',lam.subs(p,Q(23,2))-Q(529,134))
zero('lambda upper',lam.subs(p,16+8*s.sqrt(3))-4*(11+7*s.sqrt(3))/13)
zero('radius identity',5-24/p-(6*(1-4/p)-1))
margin=(Q(3,4)+c*s.sqrt(6*x-1))*(1+c*s.sqrt(6*x-1))-x**2
zero('concavity',s.diff(margin,x,2)+2+63*c/(4*(6*x-1)**Q(3,2)))
crit=3*(s.sqrt(65)-7)/(8*s.pi*s.sqrt(5))
zero('critical weight',margin.subs({x:1,c:s.pi*crit/3}))
# Identity for all r >= 0 and q >= 0. Use dq/ds=-3 sqrt(10)/4.
q=s.symbols('q',real=True)
W=s.sqrt(10)*s.tanh(q)*(r-r**3/3-Q(2,3))
Ws=-3*s.sqrt(10)*s.diff(W,q)/4
zero('calibration remainder',5*(1-r**2)**2-Ws-s.diff(W,r)**2/2
     -Q(5,2)*(1-s.tanh(q)**2)*r*(2*r+3)*(r-1)**2)
# Taking the coefficient any higher loses the r=0 inequality.
if (5-Q(101,100)*Ws.subs({r:0,q:0}))>=0:
    raise ArithmeticError('sharper false calibration was accepted')
print(json.dumps(dict(status='PASS',sympy=s.__version__,identities=passed,
                      control='1% larger calibration rate fails at r=q=0'),indent=2))
