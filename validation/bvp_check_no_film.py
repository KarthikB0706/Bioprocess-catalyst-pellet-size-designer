# Independent check of the app's results with SciPy's collocation BVP solver
# (different method from the app's shooting): u'' + (2/x)u' = u/(1+u),
# u'(0) = 0, u(X) = beta, with u = S/Km, x = r/L, L = sqrt(Km*De/Vmax).
import numpy as np
from scipy.integrate import solve_bvp

def check(name, Vmax, Km, Ss, De, D_mm, eta_app, centre_pct_app):
    beta = Ss / Km
    L = np.sqrt(Km * De / Vmax)          # m (mM == mol/m^3, mM/s == mol/m^3/s)
    X = (D_mm / 1e3) / (2 * L)
    S = np.array([[0.0, 0.0], [0.0, -2.0]])          # spherical 2/x term
    f = lambda x, y: np.vstack([y[1], y[0] / (1 + y[0])])
    bc = lambda ya, yb: np.array([ya[1], yb[0] - beta])
    x = np.linspace(0, X, 400)
    q = centre_pct_app / 100
    u0 = beta * (q + (1 - q) * (x / X) ** 2)
    y0 = np.vstack([u0, 2 * beta * (1 - q) * x / X ** 2])
    sol = solve_bvp(f, bc, x, y0, S=S, tol=1e-9, max_nodes=200000)
    eta = 3 * (1 + beta) * sol.sol(X)[1] / (X * beta)
    centre = 100 * sol.sol(0.0)[0] / beta
    Dzero = 2e3 * np.sqrt(6 * De * Ss / Vmax)
    print(f"{name:20s} converged={sol.success}  eta: BVP {eta:.6f} vs app {eta_app:.6f}  "
          f"centre %: BVP {centre:.4f} vs app {centre_pct_app:.4f}  zero-order D {Dzero:.4f} mm")
    return abs(eta - eta_app), abs(centre - centre_pct_app)

rows = [
    ("Example A (S >> Km)", 0.10, 2, 100, 6e-10, 3.734030802, 0.9815334658, 10.0),
    ("Example B (S ~ Km)", 0.10, 20, 20, 6e-10, 1.203287348, 0.9499999997, 77.09827597),
    ("Example C (S << Km)", 0.10, 100, 2, 6e-10, 1.418933195, 0.9499999995, 87.48274908),
]
errs = [check(*r) for r in rows]
print("max |eta diff| = %.1e, max |centre %% diff| = %.1e" % (max(e[0] for e in errs), max(e[1] for e in errs)))
