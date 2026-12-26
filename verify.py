#!/usr/bin/env python3
"""Exact finite checks for the spectral cluster and Riesz mean paper. Standard library only.

The checks concern finite-dimensional algebra, sample jets, and powers in the
estimates. They do not certify propagation, transversality, spectral asymptotics
or a conclusion for unbounded order or dimension.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction as Q
from math import comb, factorial

if not __debug__:
    raise SystemExit("Run without -O so that every assertion is checked.")

# Two-variable jets over the rationals. No terms above degree six are kept.
def add(*terms):
    z = {}
    for f in terms:
        for e, v in f.items():
            z[e] = z.get(e, 0) + v
    return {e: v for e, v in z.items() if v}

def scale(f, c):
    return {e: v*c for e, v in f.items() if v*c}

def mul(f, g):
    z = {}
    for (a,b), v in f.items():
        for (i,j), w in g.items():
            if a+b+i+j <= 6:
                e = a+i, b+j
                z[e] = z.get(e, 0) + v*w
    return {e: v for e, v in z.items() if v}

def power(f, j):
    z = {(0,0): Q(1)}
    for _ in range(j):
        z = mul(z, f)
    return z

def diff(f, i):
    return {(a-(i==0),b-(i==1)):v*(a,b)[i]
            for (a,b),v in f.items() if (a,b)[i]}

def subst(f, x, y):
    return add(*(scale(mul(power(x,a),power(y,b)),v)
                 for (a,b),v in f.items()))

def compose(F, G):
    return tuple(subst(f, *G) for f in F)

x = {(1,0): Q(1)}
p = {(0,1): Q(1)}
identity = x,p
c = Q(3,5)
linear = add(scale(x,c), p), add(scale(x,c*c-1), scale(p,c))

def collision(t4, t6):
    # In the chord length x,p denote the two wall coordinates, before
    # elimination. Afterwards they denote the initial position and momentum.
    def wall(y):
        return add(scale(power(y,2),(1-c)/2),
                   scale(power(y,4),t4),scale(power(y,6),t6))
    w = add(wall(x),wall(p))
    u = add(power(add(p,scale(x,-1)),2),scale(w,-2),power(w,2))
    # (1+u)^(1/2) through degree six, with the constant removed.
    S = add(scale(u,Q(1,2)),scale(power(u,2),Q(-1,8)),
            scale(power(u,3),Q(1,16)))
    assert add(scale(S,2),power(S,2)) == u
    R = {e:v for e,v in S.items() if sum(e)>2}
    y = linear[0]
    for _ in range(2):
        y = add(linear[0], subst(diff(R,0),x,y))
    assert scale(subst(diff(S,0),x,y),-1)==p
    yp = subst(diff(S,1),x,y)
    det = add(mul(diff(y,0),diff(yp,1)),scale(mul(diff(y,1),diff(yp,0)),-1))
    assert {e:v for e,v in det.items() if sum(e)<5}=={(0,0):1}
    return y,yp

def flow(H, sign):
    # Exponential of a Hamiltonian field of order >= 3 through degree five.
    V = scale(diff(H,1),sign), scale(diff(H,0),-sign)
    return tuple(add(u,v,scale(add(*(mul(diff(v,i),V[i])
                         for i in (0,1))),Q(1,2))) for u,v in zip(identity,V))

def normal_form(a,b,h4,h6):
    T = collision(a,b)
    for H in (h4,h6):
        T = compose(flow(H,-1),compose(T,flow(H,1)))
    return T

def solve_cols(columns, rhs):
    mat = [list(row)+[v] for row,v in zip(zip(*columns),rhs)]
    pivot = []
    for j in range(len(columns)):
        i = len(pivot)
        k = next((r for r in range(i,len(mat)) if mat[r][j]),None)
        if k is None:
            continue
        mat[i],mat[k] = mat[k],mat[i]
        c0 = mat[i][j]
        mat[i] = [a/c0 for a in mat[i]]
        for r in range(len(mat)):
            if r!=i and mat[r][j]:
                z = mat[r][j]
                mat[r] = [a-z*b for a,b in zip(mat[r],mat[i])]
        pivot.append(j)
    assert all(not any(row) for row in mat[len(pivot):])
    sol = [Q(0)]*len(columns)
    for i,j in enumerate(pivot):
        sol[j] = mat[i][-1]
    assert all(sum(a*b for a,b in zip(row,sol))==v
               for row,v in zip(zip(*columns),rhs))
    return sol, len(pivot)

def jets():
    # Solve for the two wall coefficients and two independent conjugacies.
    # A wall column has to supply the one dimension missing from coboundaries.
    a=b=Q(0)
    h4,h6={},{}
    for n in (4,6):
        mon = [{(i,n-i):Q(1)} for i in range(n+1)]
        def layer(t,H):
            F = normal_form(t,b,H,h6) if n==4 else normal_form(a,t,h4,H)
            return [f.get((i,n-1-i),Q(0)) for f in F for i in range(n)]
        base = layer(Q(0),{})
        columns = [[a0-b0 for a0,b0 in zip(v,base)]
                   for v in [layer(Q(1),{})]+[layer(Q(0),M) for M in mon]]
        sol, rank = solve_cols(columns,[-v for v in base])
        assert rank==n+1
        _, deficient = solve_cols(columns[1:],[Q(0)]*len(base))
        assert deficient==n
        H = add(*(scale(M,v) for M,v in zip(mon,sol[1:])))
        assert not any(layer(sol[0],H))
        if n==4:
            a,h4=sol[0],H
        else:
            b,h6=sol[0],H
    F = normal_form(a,b,h4,h6)
    assert (a,b)==(Q(-1,375),Q(-706,421875))
    assert F==linear
    assert compose(F,F)==compose(linear,linear)
    print("Euclidean symmetric mirrors: linear through degree 5.")
    print("Inward height quartic and sextic coefficients",a,b)

def geometry():
    # (sinh l,cosh l) = (3/4,5/4) at l=log(2).
    for S,C in [(Q(1),Q(1)),(Q(3,4),Q(5,4))]:
        for v in (Q(3,5),Q(-3,5),Q(-119,169)):
            kappa=(C-v)/S
            assert 0<kappa<(C+1)/S
            A=C/S-kappa
            B=-1/S
            assert -A/B==v and -1/B==S and (B*B-A*A)/B==-(1-v*v)/S
            assert v*v-S*(-(1-v*v)/S)==1
            assert v*v+(1-v*v)==1
    for b in range(1,9):
        assert sum(comb(b,j)**2 for j in range(b+1))==comb(2*b,b)
        assert Q(comb(2*b,b),4**b)>0
    # Test the reflection jump with nonzero tangent-normal cross terms.
    def dot(u,v):
        return sum(a*b for a,b in zip(u,v))
    def plus(*vs):
        return tuple(map(sum,zip(*vs)))
    def smul(a,v):
        return tuple(a*t for t in v)
    def reflect(v):
        return (v[0],v[1],-v[2])
    n = (0,0,1)
    for u,v in [(Q(3,5),Q(-4,5)),(Q(119,169),Q(-120,169))]:
        vel=(u,0,v)
        J=(v,2,-u)
        U=(2*v,-3,-2*u)
        dt=-dot(n,J)/v
        Y=plus(J,smul(dt,vel))
        assert Y[2]==dot(vel,J)==dot(vel,U)==0
        for k in [0,1,3]:
            S=(k*Y[0]+k*Y[1],k*Y[0]+(k+1)*Y[1],0)
            V1=reflect(vel)
            J1=reflect(J)
            U1=plus(reflect(U),smul(-2*dot(vel,S),n),smul(-2*v,S))
            assert plus(J1,smul(dt,V1))==Y and dot(V1,U1)==0
            assert dot(J1,U1)-dot(J,U)==-2*v*dot(Y,S)>=0
    print("Space-form Hessians, invariant coefficients, Jacobi jumps: OK.")

def rotations():
    # Sampled truncations of the factorial angle construction. Check the
    # first omitted decimal power exactly, without constructing large tables.
    for m in (1,2,4):
        for l in (3,4,5):
            q = 10**factorial(l)
            tails=[]
            for i in range(1,m+1):
                beta = Q(1,2)-sum((Q(1,10**factorial(r))
                         for r in range(3,l+2) if (r-i)%m==0),Q(0))
                tails.append((-q*beta)%1)
            assert sum(tails)==Q(1,q**l)
    # Determinant multiplier on the complex graph under two symplectic
    # linearized steps. Complex pairs are kept rational throughout.
    def product(a,b):
        return (a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1])
    def quotient(a,b):
        n=b[0]**2+b[1]**2
        return product(a,(b[0]/n,-b[1]/n))
    def action(M,z):
        a,b,c,d=M
        assert a*d-b*c==1
        E=(a+b*z[0],b*z[1])
        W=quotient((c+d*z[0],d*z[1]),E)
        assert W[1]*(E[0]**2+E[1]**2)==z[1]>0
        return E,W
    z=Q(1,7),Q(4,3)
    for M in [(Q(3,5),Q(1),Q(-16,25),Q(3,5)),
              (Q(1),Q(0),Q(-77,2),Q(1))]:
        a,b,c,d=M
        E,w=action(M,z)
        F,v=action((d,-b,-c,a),w)
        assert product(E,F)==(1,0) and v==z
    print("Angle truncations and complex graph multipliers: OK.")

def exponents():
    # Normalized heat coefficient transfers at integral p and order.
    for p0 in range(5):
        for g in range(1,5):
            beta=sum(Q((-1)**i*comb(g-1,i),p0+i+1) for i in range(g))
            assert beta*Q(g,factorial(p0))==Q(factorial(g),factorial(p0+g))
    for d in (2,3,4,7,12):
        m=d-1
        for eps in (Q(1),Q(1,3),Q(1,10),Q(1,1000)):
            for g in (Q(0),Q(1,5),Q(1,2),Q(99,100),Q(1)):
                loss=eps/(1+g)
                u=1-loss
                assert d-1+g-eps-g*u==d-2+u==d-1-loss
                K=int((2*m+1)/loss)+4*m+12
                B=2*K+1
                assert 1-Q(K,2)<-2*m-2 and K-B<-2*m-2
                assert K*d-2*m-(1+K)==K*m-2*m-1
                assert K*loss>2*m+1
                assert K*m-(2*m+3)<K*m-(2*m+1)
        for g in [Q(0),Q(1,2),Q(99,100)]:
            delta=(1-g)/(2*(1+g))
            theta=min(delta,Q(1,4))/(4*m)
            R=int(2/theta)+1
            assert theta*R>2 and 0<2*m*theta<min(delta,Q(1,4))
            assert (R-1)*theta>Q(1,2)
        J=4*d+60
        assert -Q(d,4)-10+min(J-1,J)>6
        # Dyadic L^2 charging bound on a finite range, including the tail.
        for j in (3,6,12):
            cap=2**j
            assert sum(Q(2**i,cap**2) for i in range(j)) < Q(1,cap)
    print("Beta factors, fractional differencing, cluster and time exponents: OK.")

def transverse_quartics():
    """Two transverse coordinates. Check the full degree-four equation.

    Evaluate on the 35 points of the homogeneous simplex grid. Its square
    evaluation matrix is tested for full rank below. Hyperbolic coordinates
    here use the hyperboloid model and axial distance as wall height.
    """
    grid = [(i, j, k, 4-i-j-k) for i in range(5)
            for j in range(5-i) for k in range(5-i-j)]

    def value(e, z):
        return z[0]**e[0]*z[1]**e[1]*z[2]**e[2]*z[3]**e[3]

    def inner(a, b):
        return sum(u*v for u, v in zip(a, b))

    def wall4(v):
        return v[0]**4, v[0]**2*v[1]**2, v[1]**4

    zero = [Q(0)]*35
    evaluations = [[Q(value(e, z)) for z in grid] for e in grid]
    assert len(grid) == solve_cols(evaluations, zero)[1] == 35
    cosines = Q(3, 5), Q(5, 13)
    models = [
        (Q(1), Q(1), (Q(-1, 375), Q(8, 65), Q(16, 2197))),
        (Q(3, 4), Q(5, 4), (Q(-11531, 40500), Q(-23, 130), Q(-2755, 8788))),
    ]
    for S, C, reference in models:
        def sample(z):
            x, p = z[:2], z[2:]
            y = tuple(c*u+S*v for c, u, v in zip(cosines, x, p))
            r = tuple((c*c-1)*u/S+c*v for c, u, v in zip(cosines, x, p))
            X, Y = inner(x, x), inner(y, y)
            Q2 = sum((C-c)*(u*u+v*v)/(2*S)
                     for c, u, v in zip(cosines, x, y))
            L2 = (C*(X+Y)/2-inner(x, y))/S-Q2
            # Before quartic wall corrections. For the hyperbolic case
            # expand cosh(distance) = sqrt(1+X) sqrt(1+Y) cosh(ell-Q2) - x.y.
            L4 = C*(Q2**2-L2**2)/(2*S)
            if C != 1:
                L4 -= C*(X-Y)**2/(8*S)+Q2*(X+Y)/2
            coboundaries = [value(e, z)-value(e, y+r) for e in grid]
            walls = [a+b for a, b in zip(wall4(x), wall4(y))]
            return coboundaries+walls, L4

        rows, rhs = zip(*(sample(z) for z in grid))
        columns = list(zip(*rows))
        assert solve_cols(columns[:-3], zero)[1] == 32
        solution, rank = solve_cols(columns, rhs)
        assert rank == 35 and tuple(solution[-3:]) == reference
        for z in ((1, -2, 5, 7), (Q(1, 8), 0, 4, Q(-1, 7))):
            row, expected = sample(z)
            assert inner(row, solution) == expected
    print("Two transverse coordinates: quartic ranks 32 and 35 in both models.")


def cutoff_exponents():
    """Sample the positive losses in the paired boundary estimate."""
    for d in (2, 3, 4, 7, 12, 31):
        J = 4*d + 60
        assert 6*J + 30 - 2*J - 5 >= 3*J
        for H in (1, 7, 10**3, 10**9):
            # Majorize each loss exponent by H, as in the proof. These
            # are arithmetic tests, not estimates of any geometric constant.
            eta = Q(1, 1000*H)
            loss = H*eta
            a = Q(1, 8)
            radius = Q(1, 3)
            enlarged = radius - eta
            lower = 2*radius + loss
            assert radius > 2*eta and enlarged > eta
            assert radius > eta + 2*loss
            assert lower < 1 and 3*enlarged - loss > lower
            assert 3*J*enlarged - loss > lower
            assert min(J-1, 3*J*enlarged) - Q(d, 4) - 10 - loss > 6
            assert eta < a/4 and a > loss and a*(d-1) > loss
            assert (3*d+30)*(1-radius) - Q(d, 2) - 1 - loss > 4
            assert 1 - eta/4 > Q(1, 2)
            for j in (1, 2):
                assert (2-Q(j, 4))*eta > 0
                for n in (3, 6, 12, 24):
                    # Early stops, dyadic bins and the cap, normalized
                    # by the respective reciprocal-time target.
                    L = 2**n
                    cost = Q(1, L**3) + Q(1, L**j)
                    cost += sum(Q(2**((3-j)*i), L**3) for i in range(n))
                    assert cost * L**j < 3
    print("Cutoff, transfer, residual and reciprocal moment exponents: OK.")


def edge_models():
    """Exact reflected quadratic traces with intentionally different cutoffs.

    We use the physical normal coordinate on one side and four times
    that coordinate on the other. The physical phase is unchanged.
    This tests trace identities and support geometry, not propagation.
    """
    for n in (4, 8, 13, 23):
        s = Q(1, 2**n)
        alpha, v = 2*s/(1+s*s), (1-s*s)/(1+s*s)
        assert alpha*alpha + v*v == 1
        b = alpha/5
        radius = b**4
        assert alpha > 4*b and 2*radius < b*b
        # The observer is just before a future hit or just after a past hit.
        # tau is the signed time from that hit, evaluated at the endpoint.
        for sign in (1, -1):
            for z in (Q(1, 8), Q(3, 8), Q(3, 4), Q(3, 2)):
                tau = sign*z*radius/alpha
                x = v*tau
                assert abs(tau) < b and abs(x)+abs(tau) < radius/b
                for ci, cr in ((1, 4), (4, 1)):
                    wi, wr = ci*alpha*tau, -cr*alpha*tau
                    assert min(abs(wi), abs(wr)) <= 2*radius
                    assert abs(wi)+abs(wr) <= 2*radius/b
                    # Imaginary phase is |w|^2/2 in physical coordinates.
                    phii, phir = Q(1, 2)*(wi/ci)**2, Q(1, 2)*(wr/cr)**2
                    assert phii == phir
                    # Opposite real and imaginary normal derivatives.
                    incident = (-alpha, wi/ci)
                    reflected = (alpha, wr/cr)
                    assert incident == tuple(-u for u in reflected)
                    if z == Q(3, 4):
                        assert min(abs(wi), abs(wr)) < radius
                        assert max(abs(wi), abs(wr)) > 2*radius
                    if max(abs(wi), abs(wr)) >= radius:
                        assert min(phii, phir) >= radius**2/32
                        error = (radius/b)**(3*(4*2+60))
                        assert phii - error >= radius**2/64
                    else:
                        assert z == Q(1, 8)
    print("Two-sided cutoff and endpoint models: OK.")


def first_mean():
    """Polynomial reproduction and the elementary spectral-edge bound."""
    # A signed centered rule reproducing the first two moments of delta.
    weights = {0: Q(1, 2), -1: Q(1, 3), 1: Q(1, 3),
               -2: -Q(1, 12), 2: -Q(1, 12)}
    for n in range(3):
        assert sum(c*x**n for x, c in weights.items()) == int(n == 0)
    for k in (Q(2), Q(7), Q(101)):
        def poly(x):
            return 1-(x/k)**2
        def weight(x):
            return max(Q(0), poly(x))
        for s in (-k-1, -k, -k+Q(1, 4), Q(0), k-Q(1, 3), k, k+2):
            assert sum(c*poly(s-z) for z, c in weights.items()) == poly(s)
            for z in weights:
                x = s-z
                base = poly(x) if abs(s) <= k else 0
                error = abs(weight(x)-base)
                if error:
                    assert abs(z) >= abs(abs(s)-k)
                    assert error <= 2*abs(z)/k + (z/k)**2
            # Exact primitive of 2u times the symmetric window, including 0.
            assert weight(s) == (k*k-min(k, abs(s))**2)/k**2
    print("First-mean polynomial reproduction and edge bounds: OK.")


def differences_and_orders():
    """Finite energy differences, including endpoints and overlapping clusters."""
    def diff_at(fun, X, u, order):
        return sum((-1)**(order-i)*comb(order, i)*fun(X+i*u)
                   for i in range(order+1))

    def truncated(e, n, X):
        if n == 0:
            return Q(int(X >= e))
        return max(Q(0), X-e)**n / factorial(n)

    for n in range(8):
        for u in (Q(1, 3), Q(7, 5)):
            # Integrate the extra difference via F_{n+1}.
            def mass(e, a, b):
                def primitive(x):
                    return truncated(e, n+1, x)
                return (diff_at(primitive, b, u, n+1)
                        - diff_at(primitive, a, u, n+1))/u**n
            for e in (Q(0), Q(2, 3), Q(11)):
                a, b = e-(n+1)*u, e
                assert mass(e, a, b) == u
                assert mass(e, a-u, a) == mass(e, b, b+u) == 0
                for i in range(-2, 3*n+6):
                    X = e-i*u/3
                    def F(x):
                        return truncated(e, n, x)
                    row = diff_at(F, X, u, n+1)/u**n
                    assert 0 <= row <= 1
                    if n == 0:
                        assert row == int(X < e <= X+u)
                    else:
                        left = diff_at(F, X-n*u, u, n)/u**n
                        right = diff_at(F, X, u, n)/u**n
                        assert left <= int(X >= e) <= right
            atoms = [Q(12), Q(12), Q(12)+u/5, Q(12)+u/2]
            a, b = min(atoms)-(n+1)*u, max(atoms)
            assert sum(mass(e, a, b) for e in atoms) == len(atoms)*u
        # With negative integral p the nth derivative kills the term.
        for p0 in range(-n, 6):
            product = 1
            for i in range(1, n+1):
                product *= p0+i
            if p0 < 0:
                assert product == 0
            else:
                assert product == Q(factorial(n+p0), factorial(p0))
        # Vanishing of the first n boundary jets of (1-x^2)^n at 1.
        for power in range(n):
            total = sum((-1)**i*comb(n, i)*factorial(2*i)//factorial(2*i-power)
                        for i in range(n+1) if 2*i >= power)
            assert total == 0
    print("Energy differences, atoms, integrated masses and edge zeros: OK.")


def all_order_scales():
    """Rational exponent balances, not uniform analytic estimates."""
    for J0 in (1, 2, 5, 11, 29):
        P = J0+2
        theta = Q(1, P+1)
        for j in range(1, P):
            assert 2-j*theta > 1
            for nu in (2, 5, 10):
                L = 2**nu
                bins = sum(Q(2**((P-j)*i), L**P) for i in range(nu))
                assert bins*L**j < 1
    for d in (2, 3, 7, 23):
        m = d-1
        for g in map(Q, ('0', '1/20', '99/100', '1', '9/8', '2', '7/2',
                         '11', '113/7', '39')):
            n = -(-g.numerator//g.denominator)
            r = n+1
            alpha = n-g
            assert 0 <= alpha < 1 and Q(d-r, 2)+g >= 0
            assert alpha-n == -g and alpha-1-(n+1) == -2-g
            assert d-r-1+2*g+2 <= d+g
            if alpha:
                beta = 1-alpha
                assert Q(d-r, 2)+n-1 >= 0
                assert d+n-2+beta == d+n-1+beta-1 == d-1+g
                assert n+beta == n+1+(beta-1) == 1+g
            for eps in (Q(1), Q(1,17)):
                a = 2*m+(2*m+2)*(1+g)
                K = int(a/eps)+4*m+12
                u = K-(2*m+2)   # exponent of q in the energy increment
                assert K*eps > a and K > 2*m
                assert u+K*d-2*m > u+K*(d-2)+K+1+u
                assert u+K*d-2*m > u+K*(d-1-g)
                assert (1+g)*u+K*d-2*m == K*(d+1+g)-a > K*(d+g)
                scale = 1-eps/(1+g)
                assert d-1+g-eps-g*scale == d-2+scale
                margin = (n+1)*Q(1, 2**(K+2*m+2))
                assert Q(9,8)**2 - margin > Q(11,10)**2
                assert Q(11,10)**2 - Q(21,20)**2 > 2*margin
                assert Q(19,10)**2 + margin < Q(39,20)**2
    print("Higher moments, interpolation and dyadic mass exponents: OK.")


def sphere_samples():
    """Pointwise change of angular variable and a few strip scales."""
    for a in (Q(1, 13), Q(3, 4), Q(2), Q(17)):
        # a = tan R, v = sin s, x = tan r = a v. Check the square
        # after removing the common metric factor in the angular integral.
        c_squared = 1/(1+a*a)
        for v in (Q(0), Q(3, 5), Q(5, 13), Q(99, 100)):
            x = a*v
            sec_squared = 1+x*x
            dr_ds_squared = a*a*(1-v*v)/sec_squared**2
            assert (c_squared*sec_squared**2*dr_ds_squared
                    == 1-c_squared*sec_squared > 0)
    for d in (2, 3, 9):
        m = d-1
        for i in (4*(2*m+3)+1, 8*(2*m+3)):
            # lambda_i >= q_i^i and q_i=2^i, for the sampled exponents.
            assert 2 <= 2*m and Q(i, 4) > 2*m+3
            assert sum(Q(1, 2**l) for l in range(i+1, i+51)) < Q(1, 2**i)
    print("Sphere angular substitution and sample strip exponents: OK.")


if __name__ == "__main__":
    jets()
    transverse_quartics()
    geometry()
    rotations()
    exponents()
    cutoff_exponents()
    edge_models()
    first_mean()
    differences_and_orders()
    all_order_scales()
    sphere_samples()
    print("Finite arithmetic checks only. No numerical spectrum or PDE solve.")
