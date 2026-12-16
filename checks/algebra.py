"""Symbolic spot checks of the derivations in the paper. Requires SymPy."""
from sympy import (Matrix, Rational as R, cancel, cos, diff, integrate, pi,
                   simplify, sin, sqrt, symbols, tan)


def equal(lhs, rhs):
    assert cancel(lhs-rhs)==0, (lhs,rhs)


a,b,c,r,z = symbols("a b c r z", positive=True)
# Lemma 6. The cubic term in the expansion at 1/2.
assert simplify(diff(z*cos(pi*z)/sin(pi*z),z,3).subs(z,R(1,2)) + pi**3) == 0

S = a+b+c
D = 4*(a*b+b*c+c*a)-S**2
moment = S/3-D**2/(48*a*b*c)
corner = (S**4-sum((S-2*u)**4 for u in [a,b,c]))/(96*a*b*c)
equal(corner, moment)
def term(x,y,z):
    u = (y**2+z**2-x**2)/(2*y*z)
    return 12*x-((u-4)*(y**2+z**2)+6*y*z)/x
equal(48*moment, term(a,b,c)+term(b,c,a)+term(c,a,b))
print("Absolute moment and cyclic decomposition verified.")

p0 = R(13,48)
equal(moment.subs({a:(1-r)/3,b:(2+r)/6,c:(2+r)/6})-p0,
      r*r*(5+4*r)/(16*(2+r)**2))
short = (2-r)/6
long = (1+r)/3
equal(moment.subs({a:short,b:short,c:long})-p0,
      r*r*(5-4*r)/(16*(2-r)**2))
equal(long/2+short**2/(3*long)-p0,(28*r*r-7*r+1)/(144*(1+r)))
Q = symbols('Q')
equal(diff(z*(z*z-z+Q),z).subs(Q,a*b+(a+b)*z).subs(b,1-a-z),
      (z-a)*(z-(1-a-z)))
print("Triangle envelopes and product derivative verified.")

x,j,C = symbols('x j C')
for e in (0,1):
    N = j-e
    H = a*C+e*x
    lhs = 12*N*a-(4*(x-1)*N+(x-1)*(x-3)*H)/a
    rhs = 12*j*a+4*j*(1-x)/a-C*(x-1)*(x-3)-e*(16-x)*a
    equal((a*(lhs-rhs)).expand().subs(a*a,1-x*x),0)
print("Odd and even angle sums verified.")

for q, expected in [(3,p0),(4,R(1,4)),(5,(37*sqrt(5)-55)/160),
                    (6,R(167,864)),(8,(35-13*sqrt(2))/96)]:
    d = pi/q
    B = R(1,12*q)-R(7,192)
    offset = (1/(8*cos(d))+B/cos(d)**2 if q%2
              else R(1,8)+B*(1-tan(d)**2)+R(4,3*q*q))
    def ratio(j):
        return (cos(2*(j-1)*d)-cos(2*(j+1)*d))/(2*(1+cos(2*d))*(1-cos(2*j*d)))
    p = offset + sum(j*ratio(j) for j in range(1,(q+1)//2))/(6*q)
    assert simplify(p-expected)==0
print("Exact values for q = 3, 4, 5, 6, 8 verified.")

# Disk contacts. In each point's radial and tangential frame the
# derivative columns correspond to the centre, radius and contact angles.
pair = Matrix([[1,0,1,0], [0,1,0,r], [1,0,-1,0], [0,1,0,-r]])
equal(pair.det(), 4*r)
U = Matrix(3,2,symbols("u:6"))
triple = Matrix.zeros(6)
for i in range(3):
    ux, uy = U[i,:]
    triple[i,0:3] = Matrix([[ux,uy,1]])
    triple[i+3,0:2] = Matrix([[-uy,ux]])
    triple[i+3,i+3] = r
equal(triple.det(), r**3*U.row_join(Matrix.ones(3,1)).det())

# Integrate the full acute region in two angular gaps, followed by
# the centre and radius factors for an arbitrary integer n >= 2.
alpha,beta = symbols("alpha beta", real=True)
weight = sin(alpha)+sin(beta)-sin(alpha+beta)
angular = 4*pi*integrate(weight,(beta,pi-alpha,pi),(alpha,0,pi))
equal(angular, 12*pi**2)
n = symbols("n", positive=True, integer=True)
radial = 1/(2*n-2)-2/(2*n-1)+1/(2*n)
equal(8*n*(n-1)/2*radial, 2/(2*n-1))
equal(angular/pi**2*n*(n-1)*(n-2)/6*radial, (n-2)/(2*n-1))
print("Disk contact Jacobians, acute angular integral and disk law verified.")

A,B = 1/sqrt(z),sqrt(z)
V = z*(3-z**2)/8
W = (A*z-B*z*z/2)/2
Z = (B*z-A*z*z/2)/2
J = (A*A+B*B)/6
p = V*J + A*B**4*(W+A*V)/6+B*A**4*(Z+B*V)/6
equal(p, R(1,4)-(1-z*z)**2/12)
equal(p.subs(z,R(1,2)),R(13,64))
print("Rectangle formula verified.")
