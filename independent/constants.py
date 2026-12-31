"""Independant : Gragg-Bulirsch-Stoer (extrapolation) en mpmath/gmpy2, 45 chiffres. Aucun import des scripts relus."""
import gmpy2, sys
from gmpy2 import mpfr
gmpy2.get_context().precision=220
def F(v,u,s): return s*(v*v/25+5*v+41-u), s*((2*v-u)/5)
KM=14; NS=[2*(j+1) for j in range(KM)]
def midp(v,u,H,n,s):
    h=H/n; a,b=F(v,u,s); v0,u0=v,u; v1,u1=v+h*a,u+h*b
    for _ in range(n-1):
        a,b=F(v1,u1,s); v0,u0,v1,u1=v1,u1,v0+2*h*a,u0+2*h*b
    a,b=F(v1,u1,s); return (v0+v1+h*a)/2,(u0+u1+h*b)/2
def gbs(v,u,H,s,tol):
    """un pas; renvoie (v,u,err)"""
    T=[]
    for j,n in enumerate(NS):
        r=[midp(v,u,H,n,s)]
        for k in range(1,j+1):
            q=mpfr(NS[j]**2)/NS[j-k]**2
            r.append(tuple(r[k-1][i]+(r[k-1][i]-T[j-1][k-1][i])/(q-1) for i in (0,1)))
        T.append(r)
        if j>3:
            e=max(abs(r[j][0]-r[j-1][0]),abs(r[j][1]-r[j-1][1]))
            if e<tol: return r[j][0],r[j][1],e,j
    return r[-1][0],r[-1][1],e,99
TOL=mpfr(10)**-45
def integ(v,u,s,level,ncross,stop=None,tmax=3000):
    """traverse v=level : liste des u aux passages"""
    H=mpfr('0.05'); t=mpfr(0); out=[]
    while len(out)<ncross and t<tmax:
        a,b,e,j=gbs(v,u,H,s,TOL)
        if j==99: H/=2; continue
        if (a-level)*(v-level)<0:
            # secante/bissection sur la fraction du pas
            lo_,hi_=mpfr(0),H; g0=v-level; x=H/2; fl,fh=v-level,a-level
            for it in range(200):
                x=lo_-(fl)*(hi_-lo_)/(fh-fl)
                if it%3==2 or not(lo_<x<hi_): x=(lo_+hi_)/2
                p=gbs(v,u,x,s,TOL)
                g=p[0]-level
                # Newton
                y=x-g/F(p[0],p[1],s)[0]
                if abs(y-x)<mpfr(10)**-44: 
                    q=gbs(v,u,y,s,TOL); out.append(q[1]); break
                if g*g0>0: lo_,fl=x,g
                else: hi_,fh=x,g
                if lo_<y<hi_:
                    q=gbs(v,u,y,s,TOL); gg=q[0]-level
                    if gg*g0>0: lo_,fl=y,gg
                    else: hi_,fh=y,gg
        v,u=a,b; t+=H
        if stop and stop(v,u): break
        if j<9: H*=mpfr('1.3')
        elif j>11: H/=mpfr('1.3')
    return out,t
S61=gmpy2.sqrt(mpfr(9)-mpfr(656)/100); vS=(-3+S61)*25/2; vF=(-3-S61)*25/2
JS=2*vS/25+5; D=gmpy2.sqrt((JS+mpfr(1)/5)**2-mpfr(8)/5); lu=(JS-mpfr(1)/5+D)/2; ls=(JS-mpfr(1)/5-D)/2
def Psi(x): return integ(mpfr(-56),mpfr(x),1,30,1)[0][0]
# correction quadratique de la variete : (n lam - J)p2 = (1/25,0)
def start(lam,e):
    m=2*lam; det=(m-JS)*(m+mpfr(1)/5)+mpfr(2)/5
    return vS+e+e*e*(m+mpfr(1)/5)/det/25, 2*vS+e*(JS-lam)+e*e*mpfr(2)/5/det/25
def consts():
    e=mpfr(10)**-15
    L=integ(*start(lu,e),1,30,1)[0][0]; l=integ(*start(lu,-e),1,30,1)[0][0]
    c,t=integ(*start(ls,-e),-1,-56,99,stop=lambda v,u:(v-vF)**2+(u-2*vF)**2<mpfr('0.02'))
    return c,L,l,Psi(mpfr(-2839)/25)
if __name__=='__main__':
    c,L,l,K=consts()
    print('passages retrogrades:',[format(x,'.36f') for x in c]); print('L',format(L,'.36f')); print('l',format(l,'.36f')); print('K',format(K,'.36f'))
    print('d_b',format(c[1]-l,'.36f'), 'alpha=|ls|/lu',float(-ls/lu))
