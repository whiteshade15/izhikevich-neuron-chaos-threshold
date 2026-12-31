"""Equilibria, invariant manifolds of the saddle S (validated series), discontinuities d1,d2,d3, limits L, l."""
from intervals import *
s61 = (Q(9)-Q(656,100)).sqrt()
vS, vF = (-3+s61)*Q(25,2), (-3-s61)*Q(25,2)          # roots of v^2/25+3v+41=0
JS = Q(2,25)*vS+5
disc = ((JS+A)**2-4*A*B).sqrt()
lu, ls = ((JS-A)+disc)/2, ((JS-A)-disc)/2
assert lu > 0 and ls < 0 and vS < -17 and vF < -57 and vF > -58
M = 400
def series(lam):
    """P(th)=S+sum p_n th^n, lam*th*P'=f(P). p_1=(1, JS-lam). (n lam - J)p_n=(KA*q_n,0)
       |v_n|<=C r^n/(n+1)^2 for all n (induction, see NOTE.md); r is chosen, C adjusted."""
    v, u = [arb(0), arb(1)], [arb(0), JS-lam]
    for n in range(2, M+1):
        q = KA*sum((v[i]*v[n-i] for i in range(1, n)), arb(0))
        m = n*lam                                  # [[m-JS, 1],[-AB, m+A]] (x,y)=(q,0)
        det = (m-JS)*(m+A)+A*B
        assert not det.contains(0)
        v.append(q*(m+A)/det); u.append(q*A*B/det)
    return v, u
def tail(v, lam, th):
    """bound for sum_{n>M} |p_n||th|^n; returns (bound for v, bound for u)"""
    r = max(float(abs(v[n]).upper()*(n+1)**2)**(1.0/n) for n in range(M//2, M+1))*1.15
    r = arb(r)
    C = arb(0)
    for n in range(1, M+1):
        x = hi(abs(v[n])*(n+1)**2/r**n)
        if x > C: C = x
    # sum_{i=1}^{n-1} 1/((i+1)^2(n-i+1)^2) <= 8*(pi^2/6-1)/(n+2)^2 < 5.16/(n+1)^2
    # |m+A|/|det| <= g for n>M : det/(m+A) = m-JS+AB/(m+A)
    m = abs((M+1)*lam); g = 1/(m-abs(JS)-A*B/(m-A)); assert m > 1 and g > 0
    ok = KA*C*Q(516,100)*g
    assert ok <= 1, ok
    x = r*th; assert x < 1
    T = C*x**(M+1)/(1-x)/(M+2)**2
    gu = 1/(m-abs(JS)); 
    return hi(T), hi(T)          # |u_n| = |v_n| AB/|n lam+A| <= |v_n|
def point(ser, lam, th):
    v, u = ser; th = arb(th); tv, tu = tail(v, lam, abs(th))
    V, U = horner(v, th), horner(u, th)
    return vS+V+arb(0,1)*tv, 2*vS+U+arb(0,1)*tu
# --- repelling disc around F : |w|<R  ->  d|w|^2/dt>0
JF = Q(2,25)*vF+5; tr, dt = JF-A, -JF*A+A*B
assert tr > 0 and dt > 0 and tr*tr < 4*dt
# quadratic form E = x^T P x with J^T P + P J = tr*P
# J0=J-tr/2 I=[[al,-1],[AB,-al]], al=(JF+A)/2 ; P=[[AB,-al],[-al,1]] : J0^T P + P J0 = 0
al = (JF+A)/2; P11, P12, P22 = A*B, -al, arb(1); dP = P11*P22-P12*P12
assert P11 > 0 and dP > 0
# E' = tr*E + 2*KA*x1^2*(P11 x1+P12 x2) ; |P11x1+P12x2|<=sqrt(P11 E), x1^2<=E*P22/dP
# => E' >= E*(tr-2 KA (P22/dP) sqrt(P11 E)) >0 if sqrt(E)<R0
R0 = tr*dP/(2*KA*P22*P11.sqrt()); 
# do not touch v=-56 : |x1|<=sqrt(E P22/dP) < -56-vF
R1 = (VR-vF)*(dP/P22).sqrt()
Emax = (lo(R0) if R0 < R1 else lo(R1))**2*Q(98,100)
def inF(v, u):
    x, y = v-vF, u-2*vF
    return P11*x*x+2*P12*x*y+P22*y*y < Emax
def crossings(v, u, tmax=400):
    """backward in time from (v,u) to the disc of F; list of the crossings of v=-56 (enclosures of u)"""
    out = []; t = 0.0
    while not inF(v, u):
        st = step(v, u, -1); h = arb(st[0]); nv, nu = at(st, h); X = st[5]
        if not (X[0]+0 > VR or X[0] < VR):
            s0, s1 = v > VR, nv > VR
            assert (s0 or v < VR) and (s1 or nv < VR)
            fd = f(X[0], X[1], -1)[0]
            if s0 == s1:
                # check that there is no crossing, by subdivision
                k = 64
                for i in range(k):
                    y = at(st, iv(h*i/k, h*(i+1)/k))[0]
                    assert (y > VR) if s0 else (y < VR)
            else:
                # v' has constant sign on the step -> single crossing
                k = 64; T0 = []
                for i in range(k):
                    I = iv(h*i/k, h*(i+1)/k); y = at(st, I)
                    if not (y[0] > VR or y[0] < VR): T0.append(i); assert not f(y[0], y[1], -1)[0].contains(0)
                assert T0 == list(range(T0[0], T0[-1]+1))   # contiguous substeps: single crossing
                a_, b_ = h*T0[0]/k, h*(T0[-1]+1)/k
                for _ in range(ctx.prec):
                    m = mid((a_+b_)/2); y = at(st, m)[0]
                    if y > VR: sg = True
                    elif y < VR: sg = False
                    else: break
                    if sg == s0: a_ = m
                    else: b_ = m
                y = at(st, iv(a_, b_)); out.append(y[1])
        v, u = nv, nu; t += st[0]
        assert v > -150 and v < 0 and u.rad() < 1 and t < tmax
    return out, t
def structure(th_s=Q(-2), th_u=Q(1), verbose=True):
    SS, SU = series(ls), series(lu)
    # right branch of W^s: slope > slope of the nullcline => inside G={v>vS, u>p(v)}, backward invariant
    assert JS-ls > JS
    # the local segment (th from 0 to th_s) stays to the right of v=-56 (|v-vS| is small)
    ps = point(SS, ls, th_s)
    tv = tail(SS[0], ls, abs(th_s))[0]
    assert sum((abs(x)*abs(th_s)**i for i, x in enumerate(SS[0])), arb(0))+tv < 30
    assert ps[0] < vS
    cr, t = crossings(*ps)
    up, um = point(SU, lu, th_u), point(SU, lu, -th_u)
    assert up[0] > vS and um[0] < vS
    for th in (th_u,): assert sum((abs(x)*abs(th)**i for i, x in enumerate(SU[0])), arb(0))+tail(SU[0], lu, th)[0] < 40
    L, tL = flow_to_spike(*up); l, tl = flow_to_spike(*um)
    if verbose:
        print('S: v=%s  lu=%s  ls=%s'%(vS.str(12), lu.str(12), ls.str(12))); print('F: v=%s trace=%s'%(vF.str(12), tr.str(8)))
        print('crossings of W^s (backward time):', [x.str(30) for x in cr]); print('L=', L.str(30)); print('l=', l.str(30))
    return cr, L, l
if __name__ == '__main__': structure()
