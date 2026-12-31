"""Interval arithmetic (Arb) for the Izhikevich neuron
   v' = v^2/25 + 5v + 140 - u + I,  u' = a(bv-u),  a=1/5 b=2 I=-99, reset v=30 -> v=-56.
   Psi(u0) = value of u at the first passage v=30, starting from (-56,u0) ; Phi_d = Psi + d."""
from flint import arb, fmpq, ctx, arb_mat
ctx.prec = 420
N = 80
Q = lambda p, q=1: arb(fmpq(p, q))
KA, A, B, CST, VR = Q(1,25), Q(1,5), Q(2), Q(41), Q(-56)
def iv(a, b):                       # hull of two balls
    return arb(a).union(arb(b))
def mid(x): return arb(x.mid())
def pt(x): return arb(x).mid()      # exact dyadic number
def lo(x): return arb(x.lower())
def hi(x): return arb(x.upper())
SH = Q(125,2)                      # v = w-125/2 : v^2/25+5v+41 = w^2/25-461/4 (avoids overestimation)
C2 = Q(-461,4)
def f(v, u, s=1):
    w = v+SH; return s*(KA*w**2+C2-u), s*(A*(B*v-u))
def coeffs(v, u, n, s=1):
    V, U = [v+SH], [u]
    for k in range(n):
        h = k//2
        if k % 2: q = 2*sum((V[i]*V[k-i] for i in range(h+1)), arb(0))
        else:     q = 2*sum((V[i]*V[k-i] for i in range(h)), arb(0)) + V[h]*V[h]
        r = KA*q - U[k]
        if k == 0: r += C2
        V.append(s*r/(k+1)); U.append(s*A*(B*(V[k]-(SH if k == 0 else 0))-U[k])/(k+1))
    V[0] = arb(v)
    return V, U
def horner(c, h):
    r = arb(0)
    for x in reversed(c): r = r*h + x
    return r
def step(v, u, s=1):
    """returns (h, polynomials, remainders, a priori box): the solution is enclosed on [0,h]"""
    V, U = coeffs(v, u, N, s)
    m = max(float(abs(mid(V[N])).upper())**(1.0/N), float(abs(mid(V[N-1])).upper())**(1.0/(N-1)), 1e-3)
    h = min(0.03/m, 0.5)
    while True:
        H = arb(h); T = iv(0, H)
        # a priori box by Picard iteration
        fv, fu = f(v, u, s)
        W = (v+T*fv, u+T*fu); ok = False
        for _ in range(12):
            e1 = arb(0, 1e-3+0.1*float(abs(W[0]-v).upper())); e2 = arb(0, 1e-3+0.1*float(abs(W[1]-u).upper()))
            X = (W[0]+e1, W[1]+e2)
            fv, fu = f(X[0], X[1], s)
            Y = (v+T*fv, u+T*fu)
            if X[0].contains_interior(Y[0]) and X[1].contains_interior(Y[1]): ok = True; break
            W = (iv(Y[0], X[0]), iv(Y[1], X[1]))
        if ok:
            RV, RU = coeffs(X[0], X[1], N+1, s)
            return h, V, U, RV[N+1], RU[N+1], X
        h /= 2
def at(st, t):
    h, V, U, rv, ru, X = st
    p = t**(N+1)
    return horner(V, t)+rv*p, horner(U, t)+ru*p
def flow_to_spike(v, u, tmax=400, stats=None):
    """first passage at v=30: returns (u, t). Requires u<227 (v'>0 on v=30)."""
    assert u < 227
    t = arb(0); n = 0
    while True:
        st = step(v, u); h = arb(st[0]); nv, nu = at(st, h); n += 1
        if nv > 30:
            # Newton (approximate), then sign check
            x = 0.5*st[0]; x = arb(x)
            a_, b_ = arb(0), h
            for _ in range(60):
                y = mid(at(st, x)[0])-30
                if y > 0: b_ = x
                else: a_ = x
                dv = mid(horner([k*c for k, c in enumerate(st[1])][1:], x))
                z = mid(x-y/dv)
                if not (z > a_ and z < b_): z = mid((a_+b_)/2)
                if abs(z-x) < arb(2)**(-ctx.prec+40): x = z; break
                x = z
            w = 4*arb(at(st, x)[0].rad())+arb(2)**(-ctx.prec+60)
            for _ in range(200):
                l, r = x-w, x+w
                if l > 0 and at(st, mid(l))[0] < 30 and at(st, mid(r))[0] > 30: break
                w *= 2
            else: raise ValueError('crossing not isolated')
            assert mid(l) >= 0 and mid(r) <= h           # the Taylor remainder is valid on [0,h] only
            I = iv(mid(l), mid(r))
            return at(st, I)[1], t+I
        if not (nv < 30): raise ValueError('ambiguous')
        v, u = nv, nu; t += h
        if t > tmax: raise ValueError('no spike')
        if v.rad() > 1: raise ValueError('box too wide')
def dPsi(X):
    """encloses Psi' on the interval X: exp(int div) v'(start)/v'(end), div = 2v/25+24/5"""
    v, u = VR, arb(X); f0 = f(v, u)[0]; S = arb(0)
    while True:
        st = step(v, u); h, V, U, rv, ru, _ = st; nv, nu = at(st, arb(h))
        def integ(t): return horner([arb(0)]+[c/(k+1) for k, c in enumerate(V)], t)+rv*t**(N+2)/(N+2)
        if nv > 30:
            a, b = arb(0), arb(h)                    # arrival time in [a,b]
            for _ in range(60):
                m = mid((a+b)/2); y = at(st, m)[0]
                if y < 30: a = m
                else: break
            for _ in range(60):
                m = mid((a+b)/2); y = at(st, m)[0]
                if y > 30: b = m
                else: break
            T = iv(a, b); S += Q(2,25)*integ(T)+Q(24,5)*T
            return S.exp()*f0/(227-at(st, T)[1])
        assert nv < 30
        S += Q(2,25)*integ(arb(h))+Q(24,5)*h; v, u = nv, nu
_c = {}
def Psi(u0):
    """exact dyadic u0 -> enclosure of Psi(u0)"""
    u0 = pt(arb(u0)); k = u0.str(200)
    if k not in _c: _c[k] = flow_to_spike(VR, u0)[0]
    return _c[k]
