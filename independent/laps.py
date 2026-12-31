"""Comptage direct des laps de Phi_d^n : 1 + somme_{k<n} #{antecedents d'ordre k des ruptures d1,d2,uc,d3 dans int J}.
Antecedents = passages en v=-56 de l'orbite REMONTEE depuis (30,y) (scipy DOP853), inverse interpolee (Chebyshev)."""
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import BarycentricInterpolator
d1,d2,d3=-115.471170142352755,-114.012341132017903,-112.928973372654037
L,l,K,uc=-31.7560422262064936,-103.745767038680249,-98.8836188672714475,-113.56
f=lambda t,z:[-(z[0]**2/25+5*z[0]+41-z[1]),-0.2*(2*z[0]-z[1])]
def anc(y,tm=60):
    ev=lambda t,z:z[0]**2/25+5*z[0]+41-z[1]
    far=lambda t,z:z[1]+400; far.terminal=True
    lo=lambda t,z:z[0]+400; lo.terminal=True
    s=solve_ivp(f,(0,tm),[30,y],method='DOP853',rtol=1e-13,atol=1e-13,events=[ev,far,lo],dense_output=True)
    T=[0]+list(s.t_events[0])+[s.t[-1]]; r=[]
    g=lambda t:s.sol(t)[0]+56
    for a,b in zip(T,T[1:]):
        if g(a)*g(b)<0: r.append(s.sol(brentq(g,a,b,xtol=1e-15,rtol=1e-15))[1])
    return r
def br(x): return 'A' if x<d1 else 'B' if x<d2 else 'C' if x<uc else 'c' if x<d3 else 'D'
def fw(x):
    e=lambda t,z:z[0]-30
    e.terminal=True
    return solve_ivp(lambda t,z:[z[0]**2/25+5*z[0]+41-z[1],.2*(2*z[0]-z[1])],(0,3000),[-56,x],events=e,method='DOP853',rtol=1e-13,atol=1e-13).y_events[0][0][1]
GAPS=[L-fw(d1-1e-10),fw(d1+1e-10)-l,L-fw(d2-1e-10),fw(d2+1e-10)-l,fw(d3-1e-10)-l,L-fw(d3+1e-10)]; print('ecart a L/l a 1e-10 des d_i',GAPS)
GL=min(GAPS[0],GAPS[2],GAPS[5]); Gl=min(GAPS[1],GAPS[3],GAPS[4])
# table des inverses
def cheb(a,b,n): return (a+b)/2+(b-a)/2*np.cos(np.pi*(np.arange(n)+.5)/n)
R={'A':(-128,L,110),'B':(l,L,5)}
YI=fw(60)-1e-7; YM=fw(-31.)
INV={}
for b,(p,q,n) in R.items():
    ys=cheb(p,q,n); xs=[]
    for y in ys:
        c=[x for x in anc(y) if br(x)==b]
        if not c:
            assert (abs(y-L)<GL or abs(y-l)<Gl),(b,y)
            c=[{'A':d1,'B':d2 if y>-80 else d1,'D':d3}[b]]
        xs.append(c[0])
    INV[b]=BarycentricInterpolator(ys,xs)
tb=cheb(np.log(.02),np.log(L-l+.02),240); xs=[]
for t in tb:
    y=l-.02+np.exp(t); c=[x for x in anc(y) if br(x)=='B']
    if not c: assert L-y<GL or y-l<Gl; c=[d2 if y>-80 else d1]
    c=[max(c) if y>-80 else min(c)]
    if y>-60 and c[0]<d2-1e-9: c=[d2]
    if y<l+.07: c=[d1]
    xs.append(c[0])
_B=BarycentricInterpolator(tb,xs)
ts=cheb(np.log(YM-YI),np.log(L-YI),160); xs=[]
for t in ts:
    y=YI+np.exp(t); c=[x for x in anc(y) if br(x)=='D']
    if not c: assert L-y<GL,y; c=[d3]
    xs.append(c[0])
_D=BarycentricInterpolator(ts,xs); INV['B']=lambda y:_B(np.log(y-l+.02)); INV['D']=lambda y:_D(np.log(y-YI))
sm=np.sqrt(K-l); ss=cheb(-sm,sm,71)   # C et C' ensemble : x(s), s=signe*sqrt(K-y)
xs=[]
for s in ss:
    if abs(s)<1e-9: xs.append(uc); continue
    b='C' if s<0 else 'c'; c=[x for x in anc(K-s*s) if br(x)==b]
    if not c:
        assert abs(K-s*s-l)<Gl,s
        c=[d2 if b=='C' else d3]
    xs.append(c[0])
INV['Cc']=BarycentricInterpolator(ss,xs)
if __name__=='__main__':
    # controle
    print('m(d):',{d:float(fw(L+d)+d) for d in (-20,-16,-12,-11.43,-11,-10.28,-10.264,-10,-9.1832,0)})
    for y in (-100.123,-60.2,-110.3,-103):
        for x in anc(y): print('ctl',y,br(x),x,fw(x)-y)
    err={}
    rng=np.random.default_rng(1)
    for y in rng.uniform(l+.01,K-.01,20):
        for x in anc(y):
            b=br(x); z=INV[b](y) if b in INV else INV['Cc']((-1 if b=='C' else 1)*np.sqrt(K-y)); err[b]=max(err.get(b,(0,0)),(abs(z-x),y))
    print('erreur interpolation inverse',err)
def laps(d,nmax,cap=3e6):
    m=min(l+d,fw(L+d)+d); M=L+d
    pts=np.array([x for x in (d1,d2,uc,d3) if m<x<M]); N=[1]; tot=1
    for n in range(1,nmax+1):
        tot+=len(pts); N.append(tot)
        if tot>cap or len(pts)==0:
            if len(pts)==0: N+= [tot]*(nmax-n); 
            break
        y=pts-d; new=[]
        for b in 'ABD':
            p={'A':-128,'B':l,'D':YM}[b]
            z=y[(y<L)&(y>p)]; new.append(INV[b](z)) if len(z) else None
        z=y[(y>l)&(y<K)]
        if len(z): s=np.sqrt(K-z); new+=[INV['Cc'](s),INV['Cc'](-s)]
        pts=np.concatenate(new) if new else np.array([])
        # filtre : branche correcte garantie; garder l'interieur de J
        pts=pts[(pts>m)&(pts<M)]
    return m,N

if __name__=='__main__':
    for d,n in ((-16,30),(-13,30),(-11.72,30),(-11.5,30),(-11,30),(-10.4,30),(-10.27,40),(-10.265,40),(-10,40),(-9.3,40),(-9.1833,40),(-9.1832,60),(-9.17,60)):
        m,N=laps(d,n); r=[N[i+1]/N[i] for i in range(len(N)-1)]
        a=r[-3:]; ait=a[2]-(a[2]-a[1])**2/((a[2]-a[1])-(a[1]-a[0])) if abs((a[2]-a[1])-(a[1]-a[0]))>1e-13 else a[2]
        print('d=%g m=%.5f n=%d N=%s'%(d,m,len(N)-1,N[-4:]),'ln(r)=%.8f %.8f aitken %.8f'%(np.log(r[-2]),np.log(r[-1]),np.log(ait) if ait>0 else np.nan),flush=True)
    print('ln phi',np.log((1+5**.5)/2),'ln(1+sqrt3)',np.log(1+3**.5))
