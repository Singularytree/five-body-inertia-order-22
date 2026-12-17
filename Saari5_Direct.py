"""Cross-check the inertia coefficients directly, without energy or virial identities.
Shares the integer interval class and input box with Saari5_Check.py.
This verifies consistency, not existence of an exact zero. Run Saari5_Check.py too.
"""
from Saari5_Check import (Box, ZERO, ONE, RADIUS, CENTER, S, demand)

def main():
    a,b,c,d,e,f,g,h,j,k = (Box(x-RADIUS,x+RADIUS) for x in CENTER)
    m=[ONE,h,j,k,k]
    q=[[(ZERO,ZERO),(a,ZERO),(ONE,ZERO),(b,c),(b,-c)],
       [(ZERO,ZERO),(ZERO,d),(ZERO,e),(f,g),(-f,g)]]
    pairs=[(i,j) for i in range(5) for j in range(i+1,5)]
    # For every edge expand the distance, its cube, and the reciprocal cube.
    D={p:[] for p in pairs}
    B={p:[] for p in pairs}
    W={p:[] for p in pairs}
    coeff=[]
    for n in range(23):
        mass_inertia=ZERO
        acc=[[ZERO,ZERO] for i in m]
        for i,j in pairs:
            dp=[(x[i][0]-x[j][0],x[i][1]-x[j][1]) for x in q[:n+1]]
            r=sum(dp[p][s]*dp[n-p][s] for s in (0,1) for p in range(n+1))
            mass_inertia += m[i]*m[j]*r
            if n>20:
                continue
            distance=D[i,j]
            squares=B[i,j]
            invcube=W[i,j]
            squares.append(r)
            if n==0:
                distance.append(r.sqrt())
            else:
                distance.append((r-sum(distance[l]*distance[n-l] for l in range(1,n)))
                                /(2*distance[0]))
            # distance**3 * invcube = 1
            right=ONE if n==0 else ZERO
            for l in range(1,n+1):
                right-=sum(squares[s]*distance[l-s] for s in range(l+1))*invcube[n-l]
            invcube.append(right/(squares[0]*distance[0]))
            for s in (0,1):
                force=sum(dp[l][s]*invcube[n-l] for l in range(n+1))
                acc[i][s]-=m[j]*force
                acc[j][s]+=m[i]*force
        coeff.append(mass_inertia/sum(m))
        if n<=20:
            q.append([[f/((n+1)*(n+2)) for f in ai] for ai in acc])
    demand(all(not a.nonzero() for a in coeff[1:22]),"unexpected lower coefficient")
    demand(max(a.mag() for a in coeff[1:22])*10**20<S,"interval too wide")
    demand(231*coeff[22].l>22496*S and 231*coeff[22].h<22497*S,"tail mismatch")
    print("Direct inertia expansion on the input box passed.")
    print("Intervals for orders 1 through 21 contain zero and lie in (-1e-20,1e-20).")
    print("The coefficient at order 22 is strictly between 22496/231 and 22497/231.")

if __name__=="__main__":
    main()
