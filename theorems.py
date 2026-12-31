"""Threshold of topological chaos and exact values of the entropy as a function of d (I=-99)."""
from intervals import *
from manifolds import structure
import sys
cr, L, l = structure()
d1, d3, d2 = cr
uc = pt(Q(-2839,25)); UC = Q(-2839,25)     # -113.56 : v'=0 on the reset line
assert len(cr) == 3 and d1 < d2 and d2 < UC and UC < d3
print('radii of d1,d2,d3,L,l:', [float(x.rad()) for x in (d1, d2, d3, L, l)])
K = flow_to_spike(VR, UC)[0]
print('K=', K.str(25))
# --- signs: which limits at the discontinuities (Psi is monotone on each branch)
e = Q(1, 10**11); P = lambda x: Psi(mid(x))
assert P(d1-e) > l and P(d2-e) > l and P(d3+e) > l and P(d1+e) < L and P(d2+e) < L and P(d3-e) < L
assert l < K and K < L
db = d3-l
print('d_b = d3-l =', db.str(30))
D = lambda x: arb(x)
def mrange(p, q):
    """encloses Psi(L+d)+d for d in [p,q]; L+d lies in branch D"""
    a, b = lo(L+p), hi(L+q); assert a > d3
    return Psi(b)+p, Psi(a)+q
ETA = [arb(10)**(-k) for k in (19, 17, 15, 12, 10, 8, 7, 6)]+[Q(x, 10**6) for x in (3,10,30,100,300,600,1000,2000,4000,7000,10000,14000,20000,30000,50000,80000,120000,200000,300000,450000,600000,800000,1000000,1300000,1600000,2000000,2500000,3000000)]
def trap(p, q, need_low, need_high, wide=False):
    """finds x1<x2 in D with Phi_d([x1,x2]) in the interior of [x1,x2] for all d in [p,q],
       x1<=need_low, x2>=need_high"""
    for et in (ETA if wide else reversed(ETA)):
        x1 = pt(d3+et)
        if not (x1 > d3 and x1 < need_low): continue
        x2 = pt(Psi(x1)+q+Q(1, 1000))
        if not x2 > need_high: x2 = pt(need_high+Q(1,1000))
        if Psi(x1)+q < x2 and Psi(x2)+p > x1: return x1, x2
    return None
def mn(*a):
    r = lo(a[0])
    for x in a[1:]:
        x = lo(x)
        if x < r: r = x
    return r
def mx(*a):
    r = hi(a[0])
    for x in a[1:]:
        x = hi(x)
        if x > r: r = x
    return r
def golden(p, q, lower_only=False):
    """h = ln((1+sqrt5)/2) for all d in [p,q] (lower_only: h >= only)"""
    m0, m1 = mrange(p, q)
    if not (l+q < d3 and m1 < d3): return None
    z = mx(l+q, m1, UC); 
    if not z < d3: return None
    phz = (K if not z > UC else Psi(z))+p           # min of sup Phi(P)
    if lower_only: return trap(p, q, mn(phz), arb(-120))
    m0 = mn(m0, l+p)                                 # J=[m,L+d], m=min(l+d, Phi(L+d))
    if not m0 > d2: return None
    low = [phz, K+p]
    if not m0 > UC: 
        if not lo(m0) < UC: return None
        low.append(Psi(lo(m0))+p)                   # Phi(m), m in C (increasing)
    return trap(p, q, mn(*low), K+q)
def sqrt3(p, q):
    """h = ln(1+sqrt3)"""
    m0, m1 = mrange(p, q)
    m0 = mn(m0, l+p)
    if not (l+q < d2 and m0 > d1 and m1 < d2): return None
    z = mx(m1, l+q)
    if not z < d2: return None
    return trap(p, q, mn(Psi(lo(m0))+p, K+p), mx(Psi(z)+q, K+q))
def two(p, q):
    """h >= ln 2: B and D cover each other"""
    m0, m1 = mrange(p, q)
    return True if (l+q < d1 and m1 < d1) else None
def inv(p, q):
    """J_d=[m,L+d] invariant: m>d1, or Phi_d(m)>m (Psi increasing on A)"""
    if not L+p > d3: return None
    m0, m1 = mrange(p, q); m0 = mn(m0, l+p); 
    if m0 > d1: return True
    return True if Psi(lo(m0))+p > mx(l+q) else None
def cover(fn, p, q, wmin):
    """covers [p,q] by bisection; returns the number of pieces, or a failure"""
    st = [(p, q)]; n = 0; w = None
    while st:
        a, b = st.pop()
        try: r = fn(a, b)
        except (ValueError, AssertionError): r = None
        if r: n += 1; continue
        if (b-a) < wmin: return None, a, b
        c = pt((a+b)/2); st += [(c, b), (a, c)]
    return n, None, None
def main(part='ABCDEFG'):
    eps = arb(10)**(-20)
    g = lambda p, q: golden(p, q, True)
    def go(name, txt, fn, p, q, w=arb(10)**(-4)):
        r = cover(fn, p, q, w); assert r[0], (name, r)
        print(name, ':', txt, '[certified,', r[0], 'pieces]', flush=True)
    if 'A' in part:
        # h=0 for d in [db+eps, 0]
        assert Psi(L.upper()) + db > UC and L+db > d3        # m>u_c, L+d in D
        da = hi(d3-Psi(L.upper()))                            # if m<=d3 then d<=da
        u0 = pt(Q(-52)); assert Psi(u0) > l
        assert Psi(pt(d3+eps/2))+da < u0                      # y=Phi(l+d)<u0 so Phi(y)>l+d
        smax = hi(l+da); assert smax > d3 and Psi(smax) > K and K+db > smax
        print('A : h = 0 on [d_b+1e-20, 0] [certified]')
    if 'B' in part: go('B', 'h = ln((1+sqrt5)/2) on [-10.264, d_b-1e-20]', golden, lo(Q(-10264,1000)), hi(db-eps))
    if 'C' in part: go('C', 'h = ln(1+sqrt3) on [-11.5, -10.28]', sqrt3, lo(Q(-115,10)), hi(Q(-1028,100)))
    if 'E' in part:
        go('E1', 'h >= ln((1+sqrt5)/2) on [-11.73, -11.5]', g, lo(Q(-1173,100)), hi(Q(-115,10)))
        go('E2', 'h >= ln((1+sqrt5)/2) on [-10.28, -10.264]', g, lo(Q(-1028,100)), hi(Q(-10264,1000)))
    if 'D' in part: go('D', 'h >= ln 2 on [-17.96, -11.727]', two, lo(Q(-1796,100)), hi(Q(-11727,1000)))
    if 'G' in part: go('G', 'J_d invariant on [-17.96, 0]', inv, lo(Q(-1796,100)), arb(0))
    if 'F' in part:
        # attracting regular firing: I0 -> small interval X, |Phi'|<1 on X, Phi(X) inside X
        for num, r1, r2 in ((-10, Q(-1129), Q(-955)), (-11, Q(-1126), Q(-1035))):
            if len(sys.argv) > 2 and int(sys.argv[2]) != num: continue
            d = Q(num); x1, x2 = lo(r1/10), hi(r2/10); assert x1 > d3
            a, b = lo(Psi(x2)+d), hi(Psi(x1)+d); assert a > r1/10 and b < r2/10; j = 1
            while not (b-a) < Q(1, 10**9):
                a, b = lo(Psi(b)+d), hi(Psi(a)+d); j += 1; assert j < 2000 and a < b
            D_ = dPsi(iv(a, b)); assert abs(D_) < 1
            assert lo(Psi(b)+d) >= a and hi(Psi(a)+d) <= b
            print("F : d=%d, I0=[%s, %s] -> attracting fixed point u*=%s, Phi'=%s, after %d spikes |error|<1e-9 [certified]"%(num, (r1/10).str(6, radius=False), (r2/10).str(6, radius=False), a.str(9, radius=False), D_.str(4, radius=True), j))
if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'ABCDEFG')
