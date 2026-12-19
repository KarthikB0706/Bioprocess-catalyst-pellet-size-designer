# Independent check of the film model with SciPy's collocation BVP solver.
# u = S/Km, x = r/L, L = sqrt(Km*De/Vmax), Bi = kc*L/De, beta_B = Sb/Km.
#   u'' + (2/x) u' = u/(1+u),  u'(0) = 0,  u'(X) = Bi*(beta_B - u(X))
#   eta = 3*(1+u_s)*u'(X)/(X*u_s)
import numpy as np
from scipy.integrate import solve_bvp

def film_case(Vmax, Km, Sb, De, kc, D_mm, centre_guess):
    betaB = Sb / Km
    L = np.sqrt(Km * De / Vmax)
    Bi = kc * L / De
    X = (D_mm / 1e3) / (2 * L)
    S = np.array([[0.0, 0.0], [0.0, -2.0]])
    f = lambda x, y: np.vstack([y[1], y[0] / (1 + y[0])])
    bc = lambda ya, yb: np.array([ya[1], yb[1] - Bi * (betaB - yb[0])])
    x = np.linspace(0, X, 400)
    us = betaB * 0.8
    u0 = us + (centre_guess - us) * (1 - (x / X) ** 2)
    y0 = np.vstack([u0, np.gradient(u0, x)])
    sol = solve_bvp(f, bc, x, y0, S=S, tol=1e-9, max_nodes=200000)
    us = sol.sol(X)[0]
    eta = 3 * (1 + us) * sol.sol(X)[1] / (X * us)
    centre = sol.sol(0.0)[0] / us
    return sol.success, Bi, us / betaB, eta, 100 * centre

ok, Bi, surf, eta, centre_pct = film_case(0.1, 20, 20, 6e-10, 1e-5, 1.178, 12.0)
print(f"converged={ok}  Bi={Bi:.4f} (app 5.77)  surface/bulk={surf:.4f}  "
      f"eta BVP={eta:.6f} (app 0.950000)  centre/surface BVP={centre_pct:.2f}% (app 77.5%)")
