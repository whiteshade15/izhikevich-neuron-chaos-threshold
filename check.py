"""Preliminary test: Psi in intervals against scipy DOP853 (an independent method)."""
from scipy.integrate import solve_ivp
from intervals import Psi, Q
f = lambda t, y: [0.04*y[0]**2+5*y[0]+41-y[1], 0.2*(2*y[0]-y[1])]
ev = lambda t, y: y[0]-30
ev.terminal = True; ev.direction = 1
for p in (-119, -116, -113, -105, -50):
    s = solve_ivp(f, (0, 3000), [-56, p], events=ev, rtol=1e-12, atol=1e-12, method='DOP853')
    a, b = Psi(Q(p)), s.y_events[0][0][1]
    print(p, a.str(14, radius=False), b); assert abs(float(a)-b) < 1e-7
print('CHECK OK')
