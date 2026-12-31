"""Rigorous enclosure of the entropy h(d) for fixed d, by a truncated Hofbauer tower.
   Usage: python3 entropy.py depth d d ..."""
from intervals import *
from theorems import d1, d2, d3, UC, K, L, l
from fractions import Fraction
import sys
MARK = [d1, d2, UC, d3]
def img(X): return iv(Psi(X.lower()), Psi(X.upper()))   # Psi is monotone on a branch
def entropy(d, n):
    base = {'L': L+d, 'l': l+d, 'K': K+d}
    orb = {s: [x] for s, x in base.items()}
    def val(p):
        s, i = p; o = orb[s]
        while len(o) <= i:
            X = o[-1]; assert all(X < m or X > m for m in MARK), ('point on a mark', s, len(o))
            assert X.rad() < arb(10)**(-6), 'precision'
            o.append(img(X)+d)
        return o[i]
    assert val(('L', 0)) > d3 and val(('l', 0)) < d3 and val(('L', 1)) < d3
    assert val(('L', 1)) < val(('l', 0)) or val(('L', 1)) > val(('l', 0))
    mm = ('L', 1) if val(('L', 1)) < val(('l', 0)) else ('l', 0)
    assert val(mm) < val(('l', 0)) or mm == ('l', 0)
    # J=[m,L+d] invariant: automatic if m>d1, otherwise Phi(m)>m is enough (Psi increasing on A)
    assert val(mm) > d1 or val((mm[0], mm[1]+1)) > val(mm)
    J = (mm, ('L', 0))
    # limits of Phi at the ends of the branches: (left end, right end), direction
    laps = [(None, 0, None, 'L', 1), (0, 1, 'l', 'L', 1), (1, 2, 'l', 'K', 1), (2, 3, 'K', 'l', -1), (3, None, 'L', None, -1)]
    def succ(node):
        a, b = node; A_, B_ = val(a), val(b); assert A_ < B_, (a, b)
        r = []
        for lm, rm, vl, vr, sg in laps:
            # branch ]lm,rm[; intersection with ]A_,B_[
            if rm is not None:
                if A_ > MARK[rm]: continue
                assert A_ < MARK[rm]
            if lm is not None:
                if B_ < MARK[lm]: continue
                assert B_ > MARK[lm]
            left = (vl, 0) if (lm is not None and A_ < MARK[lm]) else (a[0], a[1]+1)
            right = (vr, 0) if (rm is not None and B_ > MARK[rm]) else (b[0], b[1]+1)
            r.append((left, right) if sg > 0 else (right, left))
        return r
    ids, todo, E, over = {J: 0}, [J], [], []
    while todo:
        x = todo.pop(0); r = []; ov = 0
        for y in succ(x):
            if max(y[0][1], y[1][1]) > n: ov += 1; continue
            if y not in ids: ids[y] = len(ids); todo.append(y)
            r.append(ids[y])
        E.append(r); over.append(ov)
    N_ = len(E); low = E; up = [r+[0]*o for r, o in zip(E, over)]
    def cw(rows, lowb):
        x = [1.0]*N_
        for _ in range(1500):
            y = [sum(x[j] for j in r)+x[i] for i, r in enumerate(rows)]; s = max(y); x = [t/s for t in y]
        if lowb:
            X = [int(t*2**100) if t > 1e-12 else 0 for t in x]
            return min(Fraction(sum(X[j] for j in r), X[i]) for i, r in enumerate(rows) if X[i])
        X = [int(t*2**100)+1 for t in x]
        return max(Fraction(sum(X[j] for j in r), X[i]) for i, r in enumerate(rows))
    return cw(low, True), cw(up, False), N_
def lg(q): return arb(fmpq(q.numerator, q.denominator)).log()
if __name__ == '__main__':
    n = int(sys.argv[1])
    for s in sys.argv[2:]:
        F = Fraction(s); a, b, N_ = entropy(Q(F.numerator, F.denominator), n)
        print('d=%s depth=%d states=%d : h in [%.12f, %.12f]'%(s, n, N_, float(lg(a).lower())-1e-12, float(lg(b).upper())+1e-12), flush=True)
