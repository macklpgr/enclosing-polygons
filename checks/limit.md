# A second evaluation of the regular-polygon limit

This calculation starts from the prism integral in Section 3 of the [paper](../paper/main.pdf). It takes the sample limit first. It bypasses the finite cotangent sum.

Round four independent uniform directions to the nearest polygon directions, keeping the four independent uniform heights in $[-1,1]$. As the polygon order grows, the rounded vectors converge almost surely. The limiting tetrahedron almost surely has positive volume and the origin lies on none of its faces. Its volume is bounded, the even-order correction vanishes and $q\tan(\pi/q)\to\pi$. Bounded convergence therefore gives the limiting expression with continuous directions.

Write $g_i$ for the continuous slope vectors (two direction coordinates and one height). Their law is invariant under independent sign changes. Almost surely every three are independent. The four signed minors give their unique linear relation up to scale. Exactly two of the sixteen choices of signs make its coefficients all of one sign. For those two choices six times the volume is the sum of the four absolute minors. Averaging gives

$$
L=\frac{\pi}{12}\,\mathbb E|\det(g_1,g_2,g_3)|.
$$

The three unoriented directions are uniform modulo $\pi$. Starting at the first labelled direction, the three consecutive gaps $A,B,C$ have density $2/\pi^2$ on the simplex $A+B+C=\pi$ with respect to $dA\,dB$. Conditional on the gaps the determinant moment is $F(\sin A,\sin B,\sin C)$ in the notation of Section 2. The arguments are proportional to triangle sides by the sine rule.

Put $A=x+y$, $B=x-y$, $C=\pi-2x$, with $0<x<\pi/2$ and $|y|<x$. Write $p=\sin x$, $r=\cos x$, $z=\cos y$. Then $S=2p(z+r)$ and $D=4r(z-r)(2+r(z-r))$. Expanding gives

$$
6pF=8r^3-7r^5-r^3z^2+4p^4z+\frac{8r^2p^4}{r+z}.
$$

The half-angle substitution gives $\int_0^x (r+\cos y)^{-1}\,dy=-\log(r)/p$. Including the Jacobian and reflection in $y$, the simplex integral of $F$ becomes

$$
\frac23\int_0^{\pi/2}\left[x\left(\frac12\cot x+\frac{13}2pr-7p^3r\right)-\frac12r^4+4p^4-8r^2p^2\log r\right]dx
=\pi\left(\frac{17}{32}+\frac12\log 2\right).
$$

Integration by parts gives $(\pi/2)\log 2$, $\pi/8$ and $5\pi/64$ for the integrals of $x\cot x$, $xpr$ and $xp^3r$. Differentiating the beta integral gives $(\pi/16)(1/4-\log 2)$ for the integral of $r^2p^2\log r$. Dividing the simplex integral by $6\pi$ gives

$$
L=\frac{17}{192}+\frac{\log 2}{12}.
$$

[Independent checks](independent.py) verify the algebraic expansion and compare numerical integration of the original moment with this expression. The integral evaluation is a written argument.
