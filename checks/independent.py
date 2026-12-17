"""Independent checks of Jandhyala Corollaries 2 & 3 against the claimed results.

No imports from either release. Run python3 -B independent.py with NumPy,
mpmath and SymPy installed. The prism test and quadrature use floating point.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import cos, factorial, fsum, gcd, pi, prod, sin, tan

import mpmath as mp
import numpy as np
import sympy as sp


def clipped_parabola(a, b, c):
    # Directly integrate (1-(w/a)^2)_+ where w=bU+cV. Its density is
    # constant through b-c and decreases linearly until b+c.
    b, c = max(b, c), min(b, c)
    u, v = min(a, b - c), min(a, b + c)
    def flat(t):
        return Q(t) - Q(t**3, 3*a*a)
    def tilted(t):
        return (b+c)*flat(t) - Q(t*t, 2) + Q(t**4, 4*a*a)
    return flat(u)/b + (tilted(v)-tilted(u))/(2*b*c)


def corollary2(x, y, z):
    return sum(a*clipped_parabola(a, b, c) for a, b, c in
               [(x,y,z), (y,z,x), (z,x,y)])/(2*(x+y+z))


def triangles():
    minimum, supremum = Q(13,48), Q(25,72)
    arcs = defaultdict(list)
    cases = 0
    for s in range(3, 129):
        for x in range(1, s//3+1):
            for y in range(x, (s-x)//2 + 1):
                z = s-x-y
                # Strict triangle inequality in square roots, primitive triples only.
                if (z-x-y)**2 >= 4*x*y or gcd(x, y, z) != 1:
                    continue
                p = corollary2(x, y, z)
                cases += 1
                assert minimum <= p < supremum and ((p == minimum) == (x == y == z))
                q = x*y+y*z+z*x
                arcs[Q(q,s*s)].append((Q(z,s),p))
                # The claimed F, normalised by total squared side length.
                f = (Q(s,3) - Q((4*q-s*s)**2,48*x*y*z) if z <= x+y
                     else Q(z,2) + Q(x*x+y*y,6*z))
                assert p == f/s
    comparisons = 0
    for arc in arcs.values():
        arc.sort()
        for (z,p),(zz,pp) in zip(arc,arc[1:]):
            assert z < zz and p < pp
            comparisons += 1
    print(f"Triangles: {cases} primitive integer triples, {comparisons} within-circle comparisons, exact.")
    for scale in (10**6, 10**12, 10**24, 10**48):
        assert 0 < supremum-corollary2(scale,scale,4*scale-1) < Q(1,scale)
        assert 0 < Q(1,3)-corollary2(1,scale,scale) < Q(1,scale)
    print("Flat and needle limits: exact errors below 1/N up to N=10^48.")


# If H_i are the 4 heights, the signed three-row minors C_i(H) are linear
# forms. The desired event has all C_i positive or all negative. Cut the
# 4-cube by the four positive halfspaces, then integrate the linear sum on
# each simplex by the centroid rule. Reflection exchanges the two signs.
FOURS = np.array(list(combinations(range(12), 4)))
B = np.r_[np.ones(8), np.zeros(4)]


def prism_slice(v):
    # v is the 4 x 2 array of planar directions.
    cofactor = np.empty((4,4))
    for j in range(4):
        # Expand det[1, x, y, H] in the first column.
        test = np.column_stack((v,np.eye(4)[:,j]))
        cofactor[:,j] = [(-1)**i*np.linalg.det(np.delete(test,i,axis=0)) for i in range(4)]
    cofactor[np.abs(cofactor) < 1.e-13] = 0.
    if np.any(np.max(np.abs(cofactor),axis=1)==0):
        return 0.
    constraints = np.vstack((np.eye(4), -np.eye(4), -cofactor))
    idx = FOURS[np.abs(np.linalg.det(constraints[FOURS]))>1.e-11]
    vertices = np.linalg.solve(constraints[idx], B[idx][...,None])[...,0]
    vertices = vertices[(vertices@constraints.T <= B+1.e-10).all(axis=1)]
    # Identify equal vertices by their active constraints, then triangulate
    # using that face incidence data. This avoids Qhull's handling of nearly
    # coplanar points. Each face is coned from a vertex over its opposite facets.
    active = np.abs(vertices@constraints.T-B) < 1.e-9
    active, idx = np.unique(active, axis=0, return_index=True)
    vertices = vertices[idx]
    if len(vertices)<5 or np.linalg.matrix_rank(vertices-vertices[0],tol=1.e-9)<4:
        return 0.
    faces = {frozenset(np.nonzero(col)[0]) for col in active.T}
    full = frozenset(range(len(vertices)))
    def simplices(face, dim, pick):
        if len(face) == dim+1:
            yield list(face)
            return
        vertex = pick(face)
        cuts = {face & f for f in faces if vertex not in f and len(face & f) >= dim}
        for facet in cuts:
            if not any(facet < other for other in cuts):
                for tail in simplices(facet, dim-1, pick):
                    yield [vertex, *tail]
    def triangulate(pick):
        blocks = vertices[np.array(list(simplices(full,4,pick)))]
        vols = np.abs(np.linalg.det(blocks[:,1:]-blocks[:,:1]))/24
        return vols, blocks.mean(axis=1)
    vols, centroids = triangulate(min)
    alt, alt_centres = triangulate(max)
    assert np.max(np.abs(vols@centroids-alt@alt_centres)) < 1.e-9
    assert abs(vols.sum()-alt.sum()) < 1.e-9
    vals = centroids @ cofactor.T
    assert vals.min() > -1.e-9
    return 2*np.dot(vols,vals.sum(axis=1))/(16*6)


def corollary3(q):
    grid = np.array([(cos(2*pi*k/q),sin(2*pi*k/q)) for k in range(q)])
    # Exchangeability and rotation fix the first index and sort the last 3.
    def weighted_tail(t):
        count = 6//prod(factorial(n) for n in Counter(t).values())
        return count*prism_slice(grid[[0,*t]])
    mean = fsum(weighted_tail(t) for t in
                combinations_with_replacement(range(q),3))/q**3
    return q*tan(pi/q)*mean + (0 if q%2 else 8/(3*q*q))


def cotangent(q):
    d = pi/q
    t, u = tan(d), 1/cos(d)
    b = 1/(12*q)-7/192
    offset = u/8+b*u*u if q%2 else 1/8+b*(1-t*t)+4/(3*q*q)
    return offset+t/(6*q)*fsum(j/tan(d*j) for j in range(1,(q+1)//2))


def polygons():
    for q in [*range(3,13),17,18,23,24]:
        raw = corollary3(q)
        difference = abs(raw-cotangent(q))
        print(f"q={q:2d}   cube integral {raw:.12f}   |difference|={difference:.2g}")
        assert difference < 2.e-11


def continuous():
    # For the continuously distributed prism, sign symmetry reduces the
    # integral to one over two angular gaps. See limit.md for the angular calculation.
    r, z = sp.symbols("r z")
    p2 = 1-r**2
    expression = 4*p2*(z+r)-r*(z-r)*(2+r*(z-r))**2/(z+r)
    expansion = 8*r**3-7*r**5-r**3*z**2+4*p2**2*z+8*r**2*p2**2/(r+z)
    assert sp.cancel(expansion-expression)==0
    log = sp.log(2)
    integral_over_pi = sp.Rational(2,3)*(
        log/4 + sp.Rational(13,16) - sp.Rational(35,64)
        - sp.Rational(3,32) + sp.Rational(3,4) - (sp.Rational(1,4)-log)/2)
    assert sp.simplify(integral_over_pi/6-sp.Rational(17,192)-log/12)==0

    # Direct high-precision quadrature uses the original nonnegative
    # truncated-spline integral, before any angular integrations.
    mp.mp.dps=42
    def at_gap(x, t):
        a,b,c = mp.sin(x*(1+t)), mp.sin(x*(1-t)), mp.sin(2*x)
        total = a+b+c
        return x*(total**4-sum((total-2*s)**4 for s in [a,b,c]))/(96*a*b*c)
    def integrate(n):
        abscissae, weights = mp.gauss_quadrature(n,"legendre")
        unit = [((pt+1)/2,wt/2) for pt,wt in zip(abscissae,weights)]
        return mp.fsum(wx*wt*at_gap(mp.pi*xx/2,t)
                       for xx,wx in unit for t,wt in unit)/3
    exact=mp.mpf(17)/192+mp.log(2)/12
    for n in [32,64,128]:
        err = abs(integrate(n)-exact)
        print(f"Continuous prism, {n} x {n} quadrature, absolute error {mp.nstr(err,6)}")
    assert err < mp.mpf("1e-10")
    print("L =",mp.nstr(exact,36))


if __name__ == "__main__":
    triangles()
    polygons()
    continuous()
