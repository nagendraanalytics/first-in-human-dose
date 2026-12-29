"""Reference numbers from a differential-equation solver and numpy. Needs numpy and scipy."""
import json, math, numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize_scalar
out = {"pk": [], "fit": [], "mabel": []}
def sim(cl, v, route, ka, f, hours, dose, tau, n, ts):
    gut, c, t0, res = 0.0, 0.0, 0.0, []
    grid = sorted(set([i * tau for i in range(n)] + ([i * tau + hours for i in range(n)] if route == "infusion" else []) + list(ts) + [max(ts)]))
    for a, b in zip(grid, grid[1:] + [grid[-1]]):
        if any(abs(a - i * tau) < 1e-9 for i in range(n)):
            if a in ts and route == "bolus": pass
            if route == "oral": gut += dose * f
            if route == "bolus": c += dose / v
        if a in ts: res.append(c)
        if b <= a: continue
        on = route == "infusion" and any(i * tau - 1e-9 <= (a + b) / 2 < i * tau + hours for i in range(n)); rate = dose / hours if on else 0
        s = solve_ivp(lambda t, y: [-ka * y[0], (ka * y[0] + rate) / v - cl / v * y[1]], (a, b), [gut, c], method="LSODA", rtol=1e-11, atol=1e-14); gut, c = s.y[:, -1]
    return res
for case in [(7, 70, "oral", 1.0, .5, 1, 30, 24, 5), (7, 70, "bolus", 1, 1, 1, 30, 12, 4), (3, 40, "infusion", 1, 1, 2, 100, 8, 6), (20, 30, "oral", .3, .9, 1, 50, 12, 4), (10, 10, "oral", 1.0, 1, 1, 10, 24, 2)]:
    ts = [0.3, 1.1, 2.5, 7.7, 13.3, 25.1, 30.9]; out["pk"].append([case, ts, sim(*case, ts)])
W = [.02, .15, 3, 10]; Y = [.03, .11, 1.0, 3.1]; b, a = np.polyfit(np.log(W), np.log(Y), 1); out["fit"] = [list(zip(W, Y)), math.exp(a), b, math.exp(a) * 60 ** b]
cl, v, ka, f = 7, 70, 1.0, .5; k = cl / v; c1 = lambda t: f * ka / v / (ka - k) * (math.exp(-k * t) - math.exp(-ka * t))
pk = -minimize_scalar(lambda t: -c1(t), bounds=(0, 24), method="bounded", options={"xatol": 1e-10}).fun
free = 15 * .2 / .8; out["mabel"] = [free, free / .1 * 450e-6, free / .1 * 450e-6 / pk]; out["auc"] = quad(c1, 0, 400, limit=500)[0] * 30
Path(__file__).with_name("reference.json").write_text(json.dumps(out)); print(out["fit"], out["mabel"], out["auc"])
