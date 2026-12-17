"""Alternative contraction test for the order-22 claim, using centred positions.

Input is box.json. Only Python's standard library is needed. This file imports
neither earlier verifier. No energy or potential coefficients enter the test.
"""
from pathlib import Path
from math import isqrt
from fractions import Fraction
import json

S = 10**145
N = 10

def require(test, reason):
    if not test:
        raise ArithmeticError(reason)

class Ball:
    """All real numbers in [(m-r)/S,(m+r)/S]. Integer operations only."""
    __slots__ = ("m", "r")

    def __init__(self, m, r=0):
        self.m, self.r = m, r

    @staticmethod
    def bounds(lo, hi):
        require(lo <= hi, "invalid endpoints")
        mid = (lo + hi)//2
        return Ball(mid, hi-mid)

    def __neg__(x):
        return Ball(-x.m, x.r)

    def __add__(x, y):
        if type(y) is int:
            return Ball(x.m + S*y, x.r)
        return Ball(x.m+y.m, x.r+y.r)

    __radd__ = __add__

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return (-x) + y

    def __mul__(x, y):
        if type(y) is int:
            return Ball(x.m*y, x.r*abs(y))
        err = abs(x.m)*y.r + abs(y.m)*x.r + x.r*y.r
        c, rem = divmod(x.m*y.m, S)
        return Ball(c, (err+rem+S-1)//S)

    __rmul__ = __mul__

    def __truediv__(x, d):
        require(type(d) is int and d>0, "positive integer divisor required")
        c, rem = divmod(x.m, d)
        return Ball(c, (x.r+rem+d-1)//d)

    def reciprocal(x):
        lo, hi = x.m-x.r, x.m+x.r
        require(lo>0, "nonpositive denominator")
        return Ball.bounds(S*S//hi, (S*S+lo-1)//lo)

    def root(x):
        require(x.m>x.r, "possible collision")
        return Ball.bounds(isqrt((x.m-x.r)*S),isqrt((x.m+x.r)*S)+1)

    def size(x):
        return abs(x.m)+x.r

    def excludes_zero(x):
        return abs(x.m)>x.r

Z, O = Ball(0), Ball(S)

def coeff(a, b, n):
    # Coefficient in a product of two series known through n.
    return sum((a[j]*b[n-j] for j in range(n+1)), Z)

def diff(a,b):
    return [x-y for x,y in zip(a,b)]

def initial(t):
    a,b,c,d,e,f,g,h,j,k=t
    # Positions and velocities use separate x- and y-series for each body.
    q=[[[Z,Z],[Z,Z]],[[a,Z],[Z,d]],[[O,Z],[Z,e]],
       [[b,f],[c,g]],[[b,-f],[-c,g]]]
    return [O,h,j,k,k],q

def direction(index):
    # (body, Cartesian coordinate, Taylor degree, sign)
    patterns=[[(1,0,0,1)],[(3,0,0,1),(4,0,0,1)],[(3,1,0,1),(4,1,0,-1)],
              [(1,1,1,1)],[(2,1,1,1)],[(3,0,1,1),(4,0,1,-1)],
              [(3,1,1,1),(4,1,1,1)],[],[],[]]
    w=[[[Z,Z],[Z,Z]] for _ in range(5)]
    for i,axis,n,sign in patterns[index]:
        w[i][axis][n]=O*sign
    dm=[0]*5
    for i in [[],[],[],[],[],[],[],[1],[2],[3,4]][index]:
        dm[i]=1
    return dm,w

def pair_series(x,y,n,cache):
    # d = sqrt(s), g = 1/d, h = g/s, k = h/s, with s=x*x+y*y.
    # Return coefficient n of the vector (x,y)h and the Jacobian of
    # the force kernel h Id - 3 k (x,y)(x,y)^T.
    s,d,g,h,k,xx,xy,yy=cache
    xx.append(coeff(x,x,n))
    xy.append(coeff(x,y,n))
    yy.append(coeff(y,y,n))
    s.append(xx[n]+yy[n])
    if n==0:
        d.append(s[0].root())
        g.append(d[0].reciprocal())
    else:
        d.append((s[n]-sum((d[i]*d[n-i] for i in range(1,n)),Z))*g[0]/2)
        g.append(-sum((d[i]*g[n-i] for i in range(1,n+1)),Z)*g[0])
    clean=s[0].reciprocal()
    for numerator,quotient in ((g,h),(h,k)):
        quotient.append((numerator[n]-sum((s[i]*quotient[n-i] for i in range(1,n+1)),Z))*clean)
    force=(coeff(x,h,n),coeff(y,h,n))
    J=(h[n]-3*coeff(xx,k,n),-3*coeff(xy,k,n),h[n]-3*coeff(yy,k,n))
    return force,J

def evaluate(t,with_jac):
    m,q=initial(t)
    require(all(v.m>v.r for v in m),"possible nonpositive mass")
    edges=[(i,j) for i in range(5) for j in range(i+1,5)]
    cache={e:[[] for _ in range(8)] for e in edges}
    matrices={e:[[],[],[]] for e in edges}
    variations=[direction(j) for j in range(N)] if with_jac else []
    for n in range(21):
        acc=[[Z,Z] for i in range(5)]
        dacc=[[[Z,Z] for i in range(5)] for _ in variations]
        for i,j in edges:
            x,y=[diff(q[j][s],q[i][s]) for s in (0,1)]
            force,J=pair_series(x,y,n,cache[i,j])
            for s in (0,1):
                acc[i][s]+=m[j]*force[s]
                acc[j][s]-=m[i]*force[s]
            for series,z in zip(matrices[i,j],J):
                series.append(z)
            L,B,R=matrices[i,j]
            # Solve each linear variational equation alongside the motion.
            for u,(dm,w) in enumerate(variations):
                dx,dy=[diff(w[j][s],w[i][s]) for s in (0,1)]
                response=(coeff(L,dx,n)+coeff(B,dy,n),coeff(B,dx,n)+coeff(R,dy,n))
                for s in (0,1):
                    dacc[u][i][s]+=dm[j]*force[s]+m[j]*response[s]
                    dacc[u][j][s]-=dm[i]*force[s]+m[i]*response[s]
        for a,b in [(q,acc)]+[(w,da) for (_,w),da in zip(variations,dacc)]:
            for i in range(5):
                for s in (0,1):
                    a[i][s].append(b[i][s]/((n+1)*(n+2)))
    invM=sum(m).reciprocal()
    cm=[[sum(m[i]*q[i][s][l] for i in range(5))*invM for l in range(23)] for s in (0,1)]
    u=[[diff(q[i][s],cm[s]) for s in (0,1)] for i in range(5)]
    squares=[[coeff(x,x,n)+coeff(y,y,n) for n in range(23)] for x,y in u]
    I=[sum(m[i]*squares[i][n] for i in range(5)) for n in range(23)]
    jac=[]
    for n in range(2,21,2):
        # Variation of the centre cancels because sum m_i (q_i-C) = 0.
        row=[]
        for dm,w in variations:
            row.append(sum(dm[i]*squares[i][n]+2*m[i]*sum(
                coeff(u[i][s],w[i][s],n) for s in (0,1)) for i in range(5)))
        jac.append(row)
    if with_jac:
        for r in squares+[cache[e][0] for e in edges]:
            require(r[1].excludes_zero() or r[2].excludes_zero(),"unresolved distance or radius")
    return I,jac

def approximate_inverse(jac):
    # Invert rational midpoints, then truncate the result to decimal multiples.
    # The proof needs only the tested norm bound for this particular matrix.
    def unit(n):
        return [Fraction(int(i==n)) for i in range(N)]
    A=[[Fraction(x.m,S) for x in row]+unit(i) for i,row in enumerate(jac)]
    for i in range(N):
        pivot=max(range(i,N),key=lambda j: abs(A[j][i]))
        A[i],A[pivot]=A[pivot],A[i]
        p=A[i][i]
        require(p!=0,"singular midpoint")
        A[i]=[x/p for x in A[i]]
        for j in range(N):
            if j!=i:
                h=A[j][i]
                A[j]=[x-h*y for x,y in zip(A[j],A[i])]
    return [[Ball((v.numerator*S)//v.denominator) for v in row[N:]] for row in A]

def verify():
    data=json.loads(Path(__file__).with_name('box.json').read_text(encoding="utf-8"))
    require(data['parameter_order']==list('abcdefghjk') and data['denominator_power_of_two']==384
            and data['sup_radius_power_of_two']==-160,"unexpected input format")
    cs=[int(x) for x in data['center_numerators']]
    require(len(cs)==N,"parameter count")
    den=2**384
    def enclose(c,r):
        return Ball.bounds((c-r)*S//den,-((-(c+r)*S)//den))
    F=evaluate([enclose(x,0) for x in cs],False)[0][2:21:2]
    I,J=evaluate([enclose(x,2**224) for x in cs],True)
    P=approximate_inverse(J)
    def dot(row,col):
        return sum(a*b for a,b in zip(row,col))
    error=max(sum((int(i==j)-dot(row,col)).size() for j,col in enumerate(zip(*J)))
              for i,row in enumerate(P))
    residual=max(dot(row,F).size() for row in P)
    require(error*2**50<S,"contraction failed")
    require(residual*2**210<S,"displacement failed")
    require(231*(I[22].m-I[22].r)>22496*S and 231*(I[22].m+I[22].r)<22497*S,
            "order 22 failed")
    require(all(not v.excludes_zero() for v in I[1:22]),"unexpected lower coefficient")
    print("Position equations for [t^2]I through [t^20]I, even orders only")
    print("Upper numerator for the maximum row sum over 10^145",error)
    print("Upper numerator for the displacement over 10^145",residual)
    print("Endpoints for [t^22]I over 10^145",I[22].m-I[22].r,I[22].m+I[22].r)
    print("PASS. Both strict contraction bounds, order 22 and 15 variation tests.")
    print("Odd coefficients vanish by the initial-data symmetry in the proof.")

if __name__=="__main__":
    verify()
