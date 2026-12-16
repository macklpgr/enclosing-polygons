"""Exact small-order intervals, prism cross-check and data for Figure 1. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import cos, factorial, fsum, log, pi, prod, sin, tan
from pathlib import Path
from sys import argv


def arctan_partial(x, n):
    return sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(n+1))


# Machin's identity and alternating series bounds.
PLO = Q('3.14159265358979')
PHI = Q('3.14159265358980')
assert PLO < 16*arctan_partial(Q(1,5), 13) - 4*arctan_partial(Q(1,239), 4)
assert PHI > 16*arctan_partial(Q(1,5), 12) - 4*arctan_partial(Q(1,239), 5)


def series(x, degree):
    return sum((-1)**(j//2)*x**j/factorial(j) for j in range(degree % 2, degree+1, 2))


def quadrant(q, k):
    # sin and cos bounds for pi*k/q. All operands lie in the first quadrant.
    assert 0 < 2*k < q
    x, y = k*PLO/q, k*PHI/q
    sl, sh = series(x,19), series(y,21)
    cl, ch = series(y,18), series(x,20)
    assert 0 < sl < sh and 0 < cl < ch
    return sl, sh, cl, ch


def enclosure(q):
    sl, sh, cl, ch = quadrant(q, 1)
    tl, th = sl/ch, sh/cl
    A = Q(1,12*q) - Q(7,192)
    assert A < 0
    if q%2:
        lo, hi = 1/(8*ch)+A/cl**2, 1/(8*cl)+A/ch**2
    else:
        B = Q(1,8)+Q(4,3*q*q)
        lo, hi = B+A*(1-tl**2), B+A*(1-th**2)
    for k in range(1,(q+1)//2):
        sl, sh, cl, ch = quadrant(q, k)
        lo += k*tl*cl/(6*q*sh)
        hi += k*th*ch/(6*q*sl)
    return lo, hi


def remainder_constants():
    """Rational checks for the endpoint and comparison bounds on page 7."""
    _, sh, cl, _ = quadrant(6, 1)
    d0 = PLO/6
    tan_hi = sh/cl
    T, Y = tan_hi/d0, 1/cl
    assert T < Q('1.11')
    assert T-1 < Q('.4')*d0**2
    assert T-1-d0**2/3 < Q('.16')*d0**4
    assert Y-1 < Q('.57')*d0**2
    assert Y-1-d0**2/2 < Q('.24')*d0**4
    assert tan_hi**2-d0**2 < Q('.8')*d0**4
    assert max(7*Q('.8'),10*Q('.24'),7*Q('.57')**2)/192 < Q('.030')

    # log(2)=2 atanh(1/3), with a geometric bound for the tail.
    v = Q(1,3)
    log_lo = sum(2*v**(2*j+1)/(2*j+1) for j in range(6))
    log_hi = log_lo+2*v**13/(13*(1-v*v))
    total = (Q('.030')+Q('.96')/72+Q('.16')*log_hi/12
             +Q('.8')/288+Q('1.11')/1080)
    assert total < Q('.058') < 6/PHI**4
    a_lo = PLO**2*(Q(17,192)+log_lo/12)/3
    a_hi = PHI**2*(Q(17,192)+log_hi/12)/3
    assert Q('.48') < a_lo < a_hi < Q('.49')
    assert a_lo+Q(4,3) > Q('1.8') and PHI**2/18 < Q('.55')
    assert Q(4*9*10,11**2) > Q('2.9')
    assert Q('2.9')*9*Q('.48') > 12
    assert Q('2.9')*9*Q('1.8') > Q('6.6')+12
    assert Q('1.8')*Q('.9')**2-Q('.49')-Q('1.65')/9-Q(12,9**2) > 0


def formula(q):
    x = pi/q
    A = 1/(12*q)-7/192
    B = 1/(8*cos(x))+A/cos(x)**2 if q%2 else 1/8+A*(1-tan(x)**2)+4/(3*q*q)
    return B+tan(x)/(6*q)*fsum(k/tan(k*x) for k in range(1,(q+1)//2))


def conditional(x, y, z):
    """E[U sign(xU+yV+zW)] via the antiderivative in Jandhyala, section 7."""
    def phi(t):
        return t*t/2-t**4/12 if abs(t)<=1 else 2*abs(t)/3-1/4
    return x*x*(phi((y+z)/x)-phi((y-z)/x))/(4*y*z)


def prism(q):
    """Enumerate all four directions with multiplicities. No averaging out a fourth."""
    s = [0. if 2*k == q else sin(2*pi*k/q) for k in range(q)]
    def det(i, j, k):
        return s[(j-i)%q]+s[(k-j)%q]+s[(i-k)%q]

    def contribution(v):
        if 2*max(b-a for a,b in zip(v, v[1:]+(v[0]+q,))) >= q:
            return 0.
        d = [(-1)**i * det(*(v[:i]+v[i+1:])) for i in range(4)]
        vals = []
        for i,j in combinations(range(4), 2):
            if 2*(v[j]-v[i]) == q:
                vals.append(abs(d[i]+d[j])/3)
        for I in combinations(range(4), 3):
            a,b,c = (v[i] for i in I)
            w = [s[c-b], s[(a-c)%q], s[b-a]]
            if min(w) <= 0:
                continue
            omitted = 6-sum(I)
            deriv = [conditional(*w[i:],*w[:i]) for i in range(3)]
            dot = sum(d[i]*g for i,g in zip(I,deriv))
            vals.append(-dot if d[omitted] > 0 else dot)
        assert len(vals)==2, (v,vals)
        return sum(vals)/12

    total = fsum(contribution(v)*24/prod(factorial(r) for r in Counter(v).values())
                 for v in combinations_with_replacement(range(q),4))
    return tan(pi/q)*total/q**3 + (0 if q%2 else 8/(3*q*q))


L = 17/192 + log(2)/12


def figure():
    lines = ['% Generated with python3 checks/verify.py --figure']
    for panel in [0,1]:
        for odd in [1,0]:
            qs = range(3 if odd else 4,21,2)
            def y(q):
                return (formula(q)-L)*q*q if panel else formula(q)
            xs = ' '.join(f'({q},{y(q):.9f})' for q in qs)
            cmd = ('raw' if not panel else 'scaled')+('odd' if odd else 'even')
            lines.append(r'\newcommand{'+chr(92)+cmd+'}{'+xs+'}')
    return '\n'.join(lines)+'\n'


def check():
    table = [27083,25000,17334,19329,15844,17308,15323,16359]
    intervals = {}
    for q,d in enumerate(table,3):
        lo,hi = intervals[q] = enclosure(q)
        assert Q(d-1,100000)<lo<hi<Q(d+1,100000)
        assert hi-lo < Q(1,10**12)
        print(f'q={q:2}   {float(lo):.10f}   certified width < 1e-12')
    for q in range(3,9):
        assert intervals[q][0] > intervals[q+2][1]
    for q in (5,7):
        assert intervals[q][1] < intervals[q+1][0]
    remainder_constants()
    print('Taylor endpoint bounds and parity comparison constants verified exactly.')
    for q in range(3,21):
        assert abs(prism(q)-formula(q)) < 1e-11, q
    print('Four-direction prism integral agrees to 1e-11 for orders 3 to 20.')
    for q in range(6,1001):
        e = int(q%2==0)
        r = (formula(q)-L)*q*q-(pi*pi*L+4*e)/3-pi*pi*(1-3*e)/(18*q)
        assert abs(r*q*q) < 6
    print('Fourth-order remainder checked numerically for orders 6 to 1000.')
    where = Path(__file__).resolve().parents[1]/'paper'/'data.tex'
    if '--figure' in argv:
        where.write_text(figure())
    assert where.read_text() == figure()
    print('Figure data reproduced.')


if __name__=='__main__':
    check()
