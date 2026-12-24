"""Reproduce the computed numbers of the Paper A manuscript (keys prefixed quasistatic_ use the near-field limit, Eq. (9);
the coherence radii and cooperativities quoted in the text come from retarded_coherence.py).

Usage:  python reproduce_paperA.py [--quick]
Requires: Python >= 3.10, numpy, scipy, qutip >= 5.0.
Outputs: key_results.json and CSV tables in ./output/.
"""
import json, sys, itertools, pathlib
import numpy as np
import scipy.sparse.linalg as sla
from scipy.optimize import brentq
import qutip as qt

QUICK = "--quick" in sys.argv
OUT = pathlib.Path(__file__).with_name("output"); OUT.mkdir(exist_ok=True)
res = {}

# ---------------- constants and helpers ----------------
hbar, kB, c_cm, eps0, Debye = 1.054571817e-34, 1.380649e-23, 2.99792458e10, 8.8541878128e-12, 3.33564e-30
w_of = lambda nu: 2 * np.pi * c_cm * nu                       # cm^-1 -> rad/s
def nth(nu, T):
    x = hbar * w_of(nu) / (kB * T)
    return 0.0 if x > 700 else 1.0 / np.expm1(x)
def A_coef(nu, muA=1e6, muB=0.1, n=1e28, kor=2):              # g(r) = A / r^3
    lam = 1 / (nu * 100)
    return kor * muA * Debye * muB * Debye * np.sqrt(n * (lam / 2) ** 3) / (4 * np.pi * eps0 * hbar)
def r_q(nu, T, muA=1e6, muB=0.1, n=1e28, Q=30):               # Eq. (9)
    g = w_of(nu) / Q
    return (2 * A_coef(nu, muA, muB, n) / np.sqrt(g * g * (nth(nu, T) + 1))) ** (1 / 3)

# ---------------- Section 2.2 / 3: dielectric models and poles ----------------
MAT = {
 "bituminous": dict(einf=2.7, drude=None, osc=[(3400,350,.020),(2920,50,.015),(2850,40,.008),(1600,60,.030),(1450,40,.012),(1375,30,.006),(1260,120,.015),(870,30,.005),(815,30,.005),(750,30,.005)]),
 "anthracite": dict(einf=3.5, drude=(1500,3000), osc=[(3400,350,.005),(2920,50,.003),(1600,45,.040),(1440,40,.004),(1100,150,.006),(870,25,.010),(810,25,.010),(750,25,.010)]),
 "biochar": dict(einf=3.0, drude=(1000,4000), osc=[(3400,400,.030),(2920,60,.004),(1590,90,.035),(1440,60,.006),(1150,200,.030),(875,35,.006),(810,35,.006),(750,35,.006)]),
}
def eps(nu, m, scale=None):
    p = MAT[m]; e = np.full_like(nu, p["einf"], dtype=complex)
    for i, (v0, G, f) in enumerate(p["osc"]):
        a, b = scale[i] if scale else (1, 1)
        e += f * a * v0**2 / (v0**2 - nu**2 - 1j * G * b * nu)
    if p["drude"]:
        wp, gd = p["drude"]; e -= wp**2 / (nu**2 + 1j * gd * nu)
    return e
nu = np.linspace(700, 1800, 2201)
names = list(MAT)
res["eps_correlation_700_1800"] = {f"{a}-{b}": round(float(np.corrcoef(eps(nu,a).imag, eps(nu,b).imag)[0,1]), 3)
                                    for a, b in itertools.combinations(names, 2)}
def poles(m, nu_a, gg, kap=60.0):
    osc = [o for o in MAT[m]["osc"] if 1000 < o[0] < 2000]; ref = [o for o in MAT[m]["osc"] if abs(o[0]-1600) < 20][0]
    M = np.zeros((len(osc)+1,)*2, complex); M[0,0] = nu_a - 0.5j*kap
    for i, (v0, Gk, f) in enumerate(osc):
        M[i+1,i+1] = v0 - 0.5j*Gk; M[0,i+1] = M[i+1,0] = gg*ref[1]*np.sqrt((f*v0)/(ref[2]*ref[0]))
    ev = np.sort(np.linalg.eigvals(M).real)
    return float(ev[np.argmin(abs(ev - nu_a))] - nu_a)
res["dispersive_pull_at_1700_cm-1"] = {f"g/gamma={g}": {m: round(poles(m, 1700, g), 3) for m in MAT} for g in (0.05, 2.0)}
rng = np.random.default_rng(7); cors = []
for _ in range(400 if QUICK else 2000):
    sp = {m: [(rng.uniform(.5,1.5), rng.uniform(.5,1.5)) for _ in MAT[m]["osc"]] for m in MAT}
    E = {m: eps(nu, m, sp[m]).imag for m in MAT}
    cors.append([np.corrcoef(E[a], E[b])[0,1] for a, b in itertools.combinations(names, 2)])
cors = np.array(cors)
res["eps_correlation_montecarlo_median_95"] = {f"{a}-{b}": [round(float(np.median(cors[:,i])),2), round(float(np.percentile(cors[:,i],2.5)),2), round(float(np.percentile(cors[:,i],97.5)),2)]
                                                for i, (a, b) in enumerate(itertools.combinations(names, 2))}

# ---------------- Section 4: occupations, coupling, coherence radius ----------------
res["n_th_300K"] = {str(v): float(f"{nth(v,300):.3g}") for v in (2920, 1600, 800, 200, 33.356, 0.33356, 3.3356e-4)}
gam = w_of(60.0)
res["g_over_gamma_1mm_muA1e6"] = float(f"{A_coef(1600)/1e-9/gam:.3g}")
res["quasistatic_r_q_um_300K"] = {str(v): round(r_q(v,300)*1e6, 3) for v in (1600, 2920)}
nus = np.logspace(np.log10(0.3), np.log10(4000), 400)
res["quasistatic_max_rq_over_lambda_nominal"] = round(max(r_q(v,T)/(1/(v*100)) for v in nus for T in (4,77,300)), 3)
box = itertools.product([0.05,0.1,0.3],[1e27,1e28,1e29],[10,30,100],[4,77,300])
res["quasistatic_max_rq_over_lambda_admissible"] = round(max(r_q(v,T,muB=b,n=n,Q=q)/(1/(v*100)) for b,n,q,T in box for v in nus), 3)
res["quasistatic_nu_where_rq_1mm_300K_nominal_cm-1"] = round(brentq(lambda v: r_q(v,300)-1e-3, 1e-4, 10), 3)
res["quasistatic_nu_where_rq_1mm_300K_worstcase_cm-1"] = round(brentq(lambda v: r_q(v,300,muB=.3,n=1e29,Q=100)-1e-3, 1e-4, 100), 3)

# Entanglement map (Fig. 2a, Table 4)
def logneg(rho):
    return float(np.log2(np.sum(np.abs(np.linalg.eigvalsh(qt.partial_transpose(rho,[0,1]).full())))))
def peak_EN(g, n, nt=161):
    N = max(5, int(np.ceil(4*n)) + 5)
    a = qt.tensor(qt.destroy(N), qt.qeye(N)); b = qt.tensor(qt.qeye(N), qt.destroy(N))
    c = [np.sqrt(n+1)*a, np.sqrt(n)*a.dag(), np.sqrt(n+1)*b, np.sqrt(n)*b.dag()]
    t = np.linspace(0, min(12.0, 3*np.pi/g + 2), nt)
    r = qt.mesolve(g*(a.dag()*b + a*b.dag()), qt.tensor(qt.fock_dm(N,1), qt.thermal_dm(N,n)), t, c, options={"store_states": True})
    return max(logneg(s) for s in r.states)
g_list = np.logspace(-2, 1, 13); n_list = [0, .003, .01, .03, .1, .3, 1.0]
EN = np.array([[peak_EN(g, n) for g in g_list] for n in n_list])
np.savetxt(OUT/"entanglement_map.csv", EN, delimiter=",", header="rows: n_th " + str(n_list) + "; cols: g/gamma " + ",".join(f"{g:.4g}" for g in g_list))
res["EN_threshold_g_over_gamma"] = {str(n): (float(f"{g_list[np.where(EN[i]>0.01)[0][0]]:.3g}") if (EN[i]>0.01).any() else None) for i, n in enumerate(n_list)}

# ---------------- Section 5: transfer bound and heat current ----------------
def eta(g, N=8, Om=0.2):
    a = qt.tensor(qt.destroy(N), qt.qeye(N)); b = qt.tensor(qt.qeye(N), qt.destroy(N))
    rho = qt.steadystate(g*(a.dag()*b+a*b.dag()) + Om*(a+a.dag()), [a, b])
    na, nb = qt.expect(a.dag()*a, rho), qt.expect(b.dag()*b, rho); return float(nb/(na+nb))
res["eta_lindblad_vs_C_over_1pC"] = {str(g): [round(eta(g),6), round(4*g*g/(1+4*g*g),6)] for g in (0.05,0.2,0.5,1,2)}
rng = np.random.default_rng(1); S = []
for _ in range(10 if QUICK else 40):
    g, k, gm = rng.uniform(.05, 2, 3); na_, nb_ = rng.uniform(0, 1.5, 2); N = 18
    a = qt.tensor(qt.destroy(N), qt.qeye(N)); b = qt.tensor(qt.qeye(N), qt.destroy(N))
    rho = qt.steadystate(g*(a.dag()*b+a*b.dag()), [np.sqrt(k*(na_+1))*a, np.sqrt(k*na_)*a.dag(), np.sqrt(gm*(nb_+1))*b, np.sqrt(gm*nb_)*b.dag()])
    S.append((gm*(qt.expect(b.dag()*b,rho)-nb_), 4*g*g*k*gm/((k+gm)*(k*gm+4*g*g))*(na_-nb_)))
S = np.array(S)
res["heat_current"] = {"cases": len(S), "reversals": int(np.sum((np.sign(S[:,0])!=np.sign(S[:,1])) & (abs(S[:,0])>1e-6))),
                       "max_abs_deviation": float(f"{np.abs(S[:,0]-S[:,1]).max():.2e}")}

# ---------------- Section 6: Kerr bistability, metastability, antibunching ----------------
D = 2.0
xm, xp = (2*D - np.sqrt(D*D-.75))/3, (2*D + np.sqrt(D*D-.75))/3
yf = lambda x: x*((D-x)**2 + .25)
res["bistable_window_D2"] = [round(yf(xp),4), round(yf(xm),4)]
res["cusp"] = {"D": round(np.sqrt(3)/2,5), "x": round(1/np.sqrt(3),5), "y": round(1/(3*np.sqrt(3)),5)}
def kerr_n(chi, y, N=None):
    N = N or int(min(160, max(20, 3*D/chi + 15))); a = qt.destroy(N)
    H = -D*a.dag()*a + .5*chi*a.dag()*a.dag()*a*a + np.sqrt(y/chi)*(a+a.dag())
    return float(chi*qt.expect(a.dag()*a, qt.steadystate(H, [a])))
res["kerr_scaled_occupation_y0.5"] = {str(c): round(kerr_n(c, .5), 3) for c in (1.0, .2, .05)}
ymid = 0.9229
def lgap(chi, n=0.0):
    N = int(min(200, 3*D/chi + 15 + 8*n)); a = qt.destroy(N)
    H = -D*a.dag()*a + .5*chi*a.dag()*a.dag()*a*a + np.sqrt(ymid/chi)*(a+a.dag())
    c = [np.sqrt(1+n)*a] + ([np.sqrt(n)*a.dag()] if n > 0 else [])
    L = qt.liouvillian(H, c).data.as_scipy().tocsc()
    ev = sla.eigs(L, k=6, sigma=1e-9, which="LM", return_eigenvectors=False)
    return float(-max(e.real for e in ev if abs(e) > 1e-7))
chis = [1.0,.5,.33,.25,.2,.15,.12,.1,.08,.065,.055]
gaps = np.array([lgap(c) for c in chis]); sel = np.array(chis) <= .2
p = np.polyfit(1/np.array(chis)[sel], np.log(gaps[sel]), 1)
res["liouvillian_gap"] = {"chi": chis, "gap": [float(f"{x:.4e}") for x in gaps], "fit_slope": round(p[0],4), "fit_intercept": round(p[1],4),
                          "chi_for_1s_switching_at_kappa1e13": round(1/((np.log(1e-13)-p[1])/p[0]),4)}
def g2(chi, n, Om=.05):
    N = max(8, int(6*n)+8); a = qt.destroy(N)
    H = .5*chi*a.dag()*a.dag()*a*a + Om*(a+a.dag()); c = [np.sqrt(1+n)*a] + ([np.sqrt(n)*a.dag()] if n > 0 else [])
    rho = qt.steadystate(H, c); nn = qt.expect(a.dag()*a, rho); return float(qt.expect(a.dag()*a.dag()*a*a, rho)/nn**2)
res["g2_zero_delay"] = {str(n): {str(c): round(g2(c, n), 3) for c in (1e-3, 1.0, 10.0, 31.6)} for n in (0, .01, .1, 1.0)}
N_coh = 1e28*((1/(1600*100))/2)**3
res["collective_kerr_over_gamma"] = float(f"{w_of(30.0)/N_coh/gam:.3g}")

res["gap_speedup_nth0.1_chi0.1"] = round(lgap(0.1, 0.1) / lgap(0.1), 2)

# ---------------- v4 additions: entanglement radius, robustness, energy, spectral shift ----------------
thr = res["EN_threshold_g_over_gamma"]
Cq_thr = {n: 4 * g * g / (1 + float(n)) for n, g in thr.items() if g is not None}
Cmin = min(Cq_thr.values())
res["Cq_at_EN_threshold"] = {n: round(v, 3) for n, v in Cq_thr.items()}
res["quasistatic_entanglement_radius_over_rq"] = round(Cmin ** (-1/6), 3)
res["quasistatic_max_entanglement_radius_over_lambda"] = round(Cmin ** (-1/6) * res["quasistatic_max_rq_over_lambda_admissible"], 2)
rq1600 = r_q(1600, 300)
res["quasistatic_factor_rq_to_1mm_at_1600"] = round(1e-3 / rq1600, 1)
res["quasistatic_N_increase_needed_for_1mm"] = float(f"{(1e-3/rq1600)**6:.2e}")
res["quasistatic_muA_increase_needed_for_1mm"] = float(f"{(1e-3/rq1600)**3:.2e}")
res["quasistatic_rq_over_lambda2pi_300K_range_above_30cm-1"] = [round(min(r_q(v,300)*2*np.pi*v*100 for v in nus if v > 30), 2), round(max(r_q(v,300)*2*np.pi*v*100 for v in nus if v > 30), 2)]
res["quasistatic_rq_over_lambda2pi_at_0.3cm-1"] = round(r_q(0.3,300)*2*np.pi*0.3*100, 2)
res["quasistatic_nu_where_rq_1cm_300K_nominal_cm-1"] = round(brentq(lambda v: r_q(v,300)-1e-2, 1e-5, 1), 4)
gg = A_coef(1600) / gam                                         # g/gamma at r = 1 m (scale by r^-3)
res["quasistatic_cooperativity_C"] = {r: float(f"{4*(gg/r**3)**2:.2e}") for r in (1e-6, 1e-5, 1e-3)}
frac = 1e-4 / (4*np.pi*0.05**2)
res["geometric_fraction_1cm2_at_5cm"] = float(f"{frac:.3g}"); res["energy_1W_1h_J"] = round(frac*3600, 1); res["dT_10g_K"] = round(frac*3600/10, 2)
g_cm = gg / 1e-9 * 60.0                                          # g in cm^-1 at 1 mm
shift = lambda g, D=100.0, k=60.0: g*g*D/(D*D + (k/2)**2)
res["quasistatic_dispersive_shift_cm-1"] = {"1mm": float(f"{shift(g_cm):.2e}"), "1cm": float(f"{shift(g_cm*1e-3):.2e}")}
g_need = np.sqrt(0.1*(100.0**2 + 30.0**2)/100.0)
res["quasistatic_r_detectable_shift_um"] = round(1e3 * (g_cm/g_need)**(1/3), 2)
res["relaxation_time_ps"] = round(1e12/gam, 3)

json.dump(res, open(OUT/"key_results.json", "w"), indent=1)
print(json.dumps(res, indent=1))
