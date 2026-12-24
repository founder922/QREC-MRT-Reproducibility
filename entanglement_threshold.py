"""Smallest thermally corrected cooperativity C_q at which transient source-target entanglement appears
(peak logarithmic negativity > 0.01), for linewidth ratios kappa/gamma from 0.01 to 100 and n_th = 0, 0.1, 1.
Writes output/entanglement_threshold.json. Used by Corollary 2.1 (conservative minimum over all ratios)."""
import json, pathlib
import numpy as np, qutip as qt
HERE = pathlib.Path(__file__).parent
def logneg(rho):
    return float(np.log2(np.sum(np.abs(np.linalg.eigvalsh(qt.partial_transpose(rho, [0, 1]).full())))))
def peak_EN(g, kap, gam, n=0.0, nt=301):
    N = max(5, int(np.ceil(4*n)) + 5)
    a = qt.tensor(qt.destroy(N), qt.qeye(N)); b = qt.tensor(qt.qeye(N), qt.destroy(N))
    c = [np.sqrt(kap*(n+1))*a, np.sqrt(gam*(n+1))*b] + ([np.sqrt(kap*n)*a.dag(), np.sqrt(gam*n)*b.dag()] if n > 0 else [])
    t = np.linspace(0, min(40.0/min(kap, gam), 3*np.pi/g + 4/min(kap, gam)), nt)
    r = qt.mesolve(g*(a.dag()*b + a*b.dag()), qt.tensor(qt.fock_dm(N, 1), qt.thermal_dm(N, n)), t, c, options={"store_states": True})
    return max(logneg(s) for s in r.states)
def threshold(ratio, n, step=0.05):
    gam, kap = 1.0, ratio
    for lc in np.arange(-3.0, 3.0 + 1e-9, step):
        C = 10**lc; g = np.sqrt(C*kap*gam*(n + 1))/2
        if peak_EN(g, kap, gam, n) > 0.01: return round(C, 4)
    return None
ratios = [0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100]
R = {"step_log10": 0.05, "n0": {str(r): threshold(r, 0.0) for r in ratios}}
R["kappa_eq_gamma"] = {}
for n in (0, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0):
    C = threshold(1, n); R["kappa_eq_gamma"][str(n)] = {"Cq": C, "g_over_gamma": round(float(np.sqrt(C*(n + 1))/2), 3) if C else None}
R["n1_ratios"] = {str(r): threshold(r, 1.0) for r in (0.1, 10)}
vals = [v for v in R["n0"].values() if v is not None]
R["Cmin_all_ratios"] = min(vals)
R["Cmin_kappa_ge_gamma"] = min(v for r, v in R["n0"].items() if float(r) >= 1 and v is not None)
(HERE/"output").mkdir(exist_ok=True)
json.dump(R, open(HERE/"output/entanglement_threshold.json", "w"), indent=1)
print(json.dumps(R, indent=1))
