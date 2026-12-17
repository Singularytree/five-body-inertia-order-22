"""Rigorous five-body Taylor and contraction certificate. Standard Python 3.10+."""
from math import isqrt
from fractions import Fraction

BITS = 384
S = 1 << BITS
N = 10

# Units of 2**(-BITS). Every non-exact operation rounds outwards.
class Box:
    __slots__ = ("l", "h")
    def __init__(self,l,h):
        if l > h:
            raise ValueError("inverted interval")
        self.l,self.h=l,h
    def __neg__(a):
        return Box(-a.h,-a.l)
    def __add__(a,b):
        if type(b) is int:
            return Box(a.l+S*b,a.h+S*b)
        if type(b) is not Box:
            return NotImplemented
        return Box(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __sub__(a,b):
        return a+(-b)
    def __rsub__(a,b):
        return (-a)+b
    def __mul__(a,b):
        if type(b) is int:
            return Box(a.l*b,a.h*b) if b>=0 else Box(a.h*b,a.l*b)
        if type(b) is not Box:
            return NotImplemented
        v=(a.l*b.l,a.h*b.l,a.l*b.h,a.h*b.h)
        return Box(min(v)>>BITS,-((-max(v))>>BITS))
    __rmul__=__mul__
    def inv(a):
        if a.l<=0<=a.h:
            raise ZeroDivisionError("denominator contains zero")
        return Box((S*S)//a.h,-((-S*S)//a.l))
    def __truediv__(a,b):
        if type(b) is int and b>0:
            return Box(a.l//b,-((-a.h)//b))
        return a*b.inv()
    def sqrt(a):
        if a.l<=0:
            raise ValueError("nonpositive squared distance")
        return Box(isqrt(a.l*S),isqrt(a.h*S)+1)
    def mag(a):
        return max(abs(a.l),abs(a.h))
    def nonzero(a):
        return a.l>0 or a.h<0
    def mid(a):
        return Fraction(a.l+a.h,2*S)
    def __repr__(a):
        return f"[{a.l/S:.14g},{a.h/S:.14g}]"

ZERO=Box(0,0)
ONE=Box(S,S)

class Dual:
    """Interval forward derivatives with respect to the ten input parameters."""
    __slots__=("v","g")
    def __init__(self,v,g):
        self.v,self.g=v,g
    def __neg__(a):
        return Dual(-a.v,[-x for x in a.g])
    def __add__(a,b):
        if type(b) is not Dual:
            return Dual(a.v+b,a.g)
        return Dual(a.v+b.v,[x+y for x,y in zip(a.g,b.g)])
    __radd__=__add__
    def __sub__(a,b):
        return a+(-b)
    def __rsub__(a,b):
        return (-a)+b
    def __mul__(a,b):
        if type(b) is not Dual:
            return Dual(a.v*b,[x*b for x in a.g])
        return Dual(a.v*b.v,[x*b.v+a.v*y for x,y in zip(a.g,b.g)])
    __rmul__=__mul__
    def inv(a):
        v=a.v.inv()
        return Dual(v,[-(v*v)*x for x in a.g])
    def __truediv__(a,b):
        if type(b) is int:
            return Dual(a.v/b,[x/b for x in a.g])
        return a*b.inv()
    def sqrt(a):
        r=a.v.sqrt()
        w=(r*2).inv()
        return Dual(r,[x*w for x in a.g])

def parameters(x):
    a,b,c,d,e,f,g,h,j,k=x
    return [ONE,h,j,k,k], [(ZERO,ZERO),(a,ZERO),(ONE,ZERO),(b,c),(b,-c)], [
        (ZERO,ZERO),(ZERO,d),(ZERO,e),(f,g),(-f,g)]

def equations(x,check_motion=False):
    """Output 2T-U and the coefficients U[2],...,U[20]."""
    m,q,v=parameters(x)
    M=sum(m)
    pairs=[(i,j) for i in range(5) for j in range(i)]
    Q=[[list(qi) for qi in q],[list(vi) for vi in v]]
    R={p:[] for p in pairs}
    H={p:[] for p in pairs}
    T2=sum(m[i]*m[j]*sum((v[i][d]-v[j][d])*(v[i][d]-v[j][d])
                        for d in range(2)) for i,j in pairs)/M
    U=[]
    for n in range(21):
        u=ZERO
        acc=[[ZERO,ZERO] for i in range(5)]
        for i,j in pairs:
            delta=[[Q[l][i][d]-Q[l][j][d] for l in range(n+1)] for d in range(2)]
            r=R[i,j]
            h=H[i,j]
            r.append(sum(z[l]*z[n-l] for z in delta for l in range(n+1)))
            if n==0:
                h.append((r[0]*r[0].sqrt()).inv())
            else:
                h.append(-sum((2*n+l)*r[l]*h[n-l] for l in range(1,n+1))/(2*n*r[0]))
            if n%2==0:
                u+=m[i]*m[j]*sum(r[l]*h[n-l] for l in range(n+1))
            if n<20:
                for d,z in enumerate(delta):
                    val=sum(z[l]*h[n-l] for l in range(n+1))
                    acc[i][d]-=m[j]*val
                    acc[j][d]+=m[i]*val
        if n<20:
            Q.append([[v/((n+1)*(n+2)) for v in ai] for ai in acc])
        if n%2==0:
            U.append(u)
    if check_motion:
        # Some distances are even by reflection. Test order one or two for each.
        demand(all(t[1].v.nonzero() or t[2].v.nonzero() for t in R.values()),
               "a mutual distance may be stationary to order two")
        for i in range(5):
            # M |q_i-CM|^2 = sum_j m_j R_ij - I, with R squared.
            delta=[sum(m[j]*R[max(i,j),min(i,j)][n] for j in range(5) if i!=j)
                   for n in (1,2)]
            demand(any(z.v.nonzero() for z in delta),"radius test inconclusive")
    return [T2-U[0]]+U[1:]

def invert(A):
    B=[row[:]+[Fraction(i==j) for j in range(N)] for i,row in enumerate(A)]
    for i in range(N):
        p=next(k for k in range(i,N) if B[k][i])
        B[i],B[p]=B[p],B[i]
        B[i]=[z/B[i][i] for z in B[i]]
        for j in range(N):
            if i!=j:
                B[j]=[x-B[j][i]*y for x,y in zip(B[j],B[i])]
    return [row[N:] for row in B]

def dual_at(center,radius,checks=False):
    data=[Dual(Box(t-radius,t+radius),[ONE if j==i else ZERO for j in range(N)])
          for i,t in enumerate(center)]
    return equations(data,checks)

def demand(ok,msg):
    if not ok:
        raise ArithmeticError(msg)

CENTER = [
    18292188208565082645717731747100225930174331115432844612585684394030777997631235325451220401728280027693128505104343,
    7721873732662300827269939604860882430786834147126426592717062788775061086803684839402001669084139422567439491329842,
    27770443134102516235523024747069889886641292779330783081410339812381827401537053383705248744000131079555460059789724,
    103490825319217313396165219237155128006516708314581388056872035576895911281250725615126123076189873669819307508843752,
    150801321586931665405546590460960735648414996181211125157104033152054645376600668340836656432122261418925625070106311,
    -77925109804752079620882050976694251215947844723749530565948073307583248086218109994912254570024185475620771712516658,
    47026446968955339749022309358681917484809266533049839162806266129413473685429865969579881159946654394829926650230406,
    83099499597687405802648445493171317260739316760858207941201115357516456767142283688548049009043977652226170948154959,
    5465372002029263350896608614318869603970627379606776017812219960937778737777333649867919932456950716424607802739757,
    6346175522605009072736287562257570811662501296496761590777695886224973910346805855506267366004746309234482515789274,
]
RADIUS=1<<(BITS-160)

def contain(a):
    t=(a*S).__floor__()
    return Box(t,t+1)

def verify():
    demand(len(CENTER)==N,"parameter count")
    demand(all(t>RADIUS for t in CENTER[7:]),"nonpositive mass")
    vals=equations([Box(t,t) for t in CENTER])[:N]
    results=dual_at(CENTER,RADIUS,True)
    J=[r.g for r in results[:N]]
    # Invert the exact rational midpoint matrix. A contains its entries.
    A=[[contain(a) for a in row] for row in invert([[x.mid() for x in row] for row in J])]
    drift=max(sum(a*f for a,f in zip(row,vals)).mag() for row in A)
    norm=max(sum((int(i==j)-sum(row[k]*J[k][j] for k in range(N))).mag()
                 for j in range(N)) for i,row in enumerate(A))
    demand(norm*(1<<50)<S,"failed derivative bound")
    demand(drift*(1<<50)<RADIUS,"failed centre displacement bound")
    u20=results[N].v
    demand(u20.l>22496*S and u20.h<22497*S,"tail not in (22496,22497)")
    print("PASS. Five positive masses. All initial separations are nonzero.")
    print("PASS. On the radius 2^-160 box, the contraction norm is below 2^-50.")
    print("PASS. The centre moves by less than 2^-50 times the box radius.")
    print("PASS. All ten distances and all five centred radii vary at the certified root.")
    print("PASS. 22496 < [t^20]U < 22497.")
    print("With reflection, time reversal and Lagrange-Jacobi, I first changes at order 22.")

if __name__=="__main__":
    verify()
