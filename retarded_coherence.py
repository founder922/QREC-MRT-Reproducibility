"""Coherence radius with (i) the full retarded dipole-dipole coupling and (ii) a source linewidth that includes
its own radiative decay. Writes output/retarded_results.json.

g(r) = A1 F(kr) / r^3, F(x) = 2 sqrt(1+x^2) + x^2: an upper bound on |a(1 - i x) - b x^2| over all dipole orientations,
  with a = e1.e2 - 3(e1.n)(e2.n) (|a| <= 2) and b = e1.e2 - (e1.n)(e2.n) (|b| <= 1)
kappa_a = omega/Q + Gamma_rad,  Gamma_rad = omega^3 mu_a^2 / (3 pi eps0 hbar c^3);  gamma = omega/Q
Coherence radius: C_q(r) = 4 g(r)^2 / (kappa_a gamma (n_th + 1)) = 1.
"""
import json, itertools, pathlib
import numpy as np
from scipy.optimize import brentq
HERE = pathlib.Path(__file__).parent
hbar, kB, c_cm, eps0, Debye, c = 1.054571817e-34, 1.380649e-23, 2.99792458e10, 8.8541878128e-12, 3.33564e-30, 2.99792458e8
w_of = lambda nu: 2*np.pi*c_cm*nu
def nth(nu, T):
    x = hbar*w_of(nu)/(kB*T); return 0.0 if x > 700 else 1/np.expm1(x)
def A1(nu, muA, muB, n):
    lam = 1/(nu*100); return muA*Debye*muB*Debye*np.sqrt(n*(lam/2)**3)/(4*np.pi*eps0*hbar)
F = lambda x: 2*np.sqrt(1 + x*x) + x*x
Grad = lambda nu, muA: w_of(nu)**3*(muA*Debye)**2/(3*np.pi*eps0*hbar*c**3)
def rq(nu, T, muA=1e6, muB=0.1, n=1e28, Q=30, retarded=True, radiative=True, Cmin=1.0):
    k = 2*np.pi*nu*100; a = A1(nu, muA, muB, n); w = w_of(nu)
    kap = w/Q + (Grad(nu, muA) if radiative else 0.0); gam = w/Q
    thr = np.sqrt(Cmin*kap*gam*(nth(nu, T) + 1))/2
    if not retarded: return (2*a/thr)**(1/3)
    f = lambda r: a*F(k*r)/r**3 - thr
    hi = 1.0
    while f(hi) > 0: hi *= 10
    return brentq(f, 1e-15, hi, xtol=1e-19, rtol=1e-12)
R = {}
lam = lambda nu: 1/(nu*100)
R["Gamma_rad_over_kappa_1600"] = {f"{m:g}": float(f"{Grad(1600, m)/(w_of(1600)/30):.3g}") for m in (1, 1e3, 1e6)}
cases = {"static": dict(retarded=False, radiative=False), "retarded": dict(retarded=True, radiative=False), "retarded+radiative": dict(retarded=True, radiative=True)}
R["rq_1600_300K_um"] = {k: round(rq(1600, 300, **v)*1e6, 3) for k, v in cases.items()}
R["rq_2920_300K_um"] = {k: round(rq(2920, 300, **v)*1e6, 3) for k, v in cases.items()}
R["rq_1600_vs_muA_um"] = {f"{m:g}": round(rq(1600, 300, muA=m)*1e6, 3) for m in (1, 1e2, 1e4, 1e6, 1e8, 1e10)}
nus = np.logspace(np.log10(0.3), np.log10(4000), 300); ir = nus[nus >= 200]
muAs = [1, 1e2, 1e4, 1e6, 1e8, 1e10]
box = list(itertools.product(muAs, [0.05, 0.1, 0.3], [1e27, 1e28, 1e29], [10, 30, 100]))
def worst(T_list, nu_list, fn):
    return max(((fn(v, T, a, b, n, q), v, a, b, n, q, T) for a, b, n, q in box for T in T_list for v in nu_list), key=lambda t: t[0])
w300 = worst([300], ir, lambda v, T, a, b, n, q: rq(v, T, a, b, n, q))
wall = worst([4, 77, 300], ir, lambda v, T, a, b, n, q: rq(v, T, a, b, n, q))
R["max_rq_IR_300K_um"] = {"value_um": round(w300[0]*1e6, 2), "at_cm-1": round(w300[1], 1), "muA": w300[2], "muB": w300[3], "n": w300[4], "Q": w300[5]}
R["max_rq_IR_4to300K_um"] = {"value_um": round(wall[0]*1e6, 2), "at_cm-1": round(wall[1], 1), "muA": wall[2], "muB": wall[3], "n": wall[4], "Q": wall[5], "T": wall[6]}
R["max_rq_IR_300K_over_lambda"] = round(max(rq(v, 300, a, b, n, q)/lam(v) for a, b, n, q in box for v in ir), 2)
R["nominal_rq_over_lambda_300K_max"] = round(max(rq(v, 300)/lam(v) for v in nus), 3)
worst_r = lambda v, T: max(rq(v, T, a, 0.3, 1e29, 100) for a in muAs)
R["nu_1mm_300K_worstcase_cm-1"] = round(brentq(lambda v: worst_r(v, 300) - 1e-3, 1e-4, 4000), 3)
R["nu_1mm_300K_nominal_cm-1"] = round(brentq(lambda v: rq(v, 300) - 1e-3, 1e-4, 4000), 3)
# entanglement radius: C_q = C_min, the smallest entanglement threshold over all linewidth ratios (entanglement_threshold.py)
_thr = HERE/"output/entanglement_threshold.json"
Cmin = json.load(open(_thr))["Cmin_all_ratios"] if _thr.exists() else 0.127
R["Cmin_used"] = Cmin
R["rE_1600_300K_um"] = round(rq(1600, 300, Cmin=Cmin)*1e6, 3)
wE = max(rq(v, 300, a, b, n, q, Cmin=Cmin) for a, b, n, q in box for v in ir)
R["max_rE_IR_300K_um"] = round(wE*1e6, 2)
# radiation-limited saturation: C at fixed r becomes independent of muA once Gamma_rad >> omega/Q
def Cq(r, nu, T, muA, muB=0.1, n=1e28, Q=30):
    k = 2*np.pi*nu*100; a = A1(nu, muA, muB, n); w = w_of(nu)
    g = a*F(k*r)/r**3; return 4*g*g/((w/Q + Grad(nu, muA))*(w/Q)*(nth(nu, T) + 1))
R["Cq_1mm_1600_vs_muA"] = {f"{m:g}": float(f"{Cq(1e-3, 1600, 300, m):.3g}") for m in muAs}
R["Cq_1mm_1600_supremum"] = float(f"{Cq(1e-3, 1600, 300, 1e14):.3g}")
# series for figures
R["series_nu"] = [float(v) for v in nus]
R["series_rq_300K_m"] = [rq(v, 300) for v in nus]
R["series_rq_77K_m"] = [rq(v, 77) for v in nus]
R["series_rq_4K_m"] = [rq(v, 4) for v in nus]
R["series_rq_300K_static_m"] = [rq(v, 300, retarded=False, radiative=False) for v in nus]
R["series_rq_300K_max_m"] = [max(rq(v, 300, a, b, n, q) for a, b, n, q in box) for v in nus]
R["series_rq_300K_min_m"] = [min(rq(v, 300, a, b, n, q) for a, b, n, q in box) for v in nus]
(HERE/"output").mkdir(exist_ok=True)
json.dump(R, open(HERE/"output/retarded_results.json", "w"), indent=1)
print(json.dumps({k: v for k, v in R.items() if not k.startswith("series")}, indent=1))

# ---- additional quantities quoted in the text ----
band = nus[(nus >= 700) & (nus <= 3600)]
wb_ = max(((rq(v, 300, a, b, n, q), v, a, b, n, q) for a, b, n, q in box for v in band), key=lambda t: t[0])
R["max_rq_carbonbands_300K_um"] = {"value_um": round(wb_[0]*1e6, 2), "at_cm-1": round(wb_[1], 1), "muA": wb_[2], "muB": wb_[3], "n": wb_[4], "Q": wb_[5]}
R["max_rq_carbonbands_300K_over_lambda"] = round(max(rq(v, 300, a, b, n, q)*v*100 for a, b, n, q in box for v in band), 2)
R["max_rE_carbonbands_300K_um"] = round(max(rq(v, 300, a, b, n, q, Cmin=Cmin) for a, b, n, q in box for v in band)*1e6, 2)
wb4 = max(rq(v, T, a, b, n, q) for a, b, n, q in box for v in band for T in (4, 77, 300))
R["max_rq_carbonbands_4to300K_um"] = round(wb4*1e6, 2)
R["rq_1600_Q_um"] = {str(q): round(rq(1600, 300, Q=q)*1e6, 3) for q in (10, 30, 100)}
R["nu_1cm_300K_nominal_cm-1"] = round(brentq(lambda v: rq(v, 300) - 1e-2, 1e-6, 4000), 4)
R["nth_at_1mm_nominal"] = round(nth(R["nu_1mm_300K_nominal_cm-1"], 300), 0)
R["nth_at_1mm_worstcase"] = round(nth(R["nu_1mm_300K_worstcase_cm-1"], 300), 2)
R["nth_at_1cm_nominal"] = round(nth(R["nu_1cm_300K_nominal_cm-1"], 300), 0)
R["rq_over_lambda2pi_nominal_300K_above30"] = [round(min(rq(v, 300)*2*np.pi*v*100 for v in nus if v > 30), 2), round(max(rq(v, 300)*2*np.pi*v*100 for v in nus if v > 30), 2)]
R["rq_over_lambda2pi_nominal_300K_at0.3"] = round(rq(0.3, 300)*2*np.pi*0.3*100, 2)
# closed-form far-zone saturation: C_sup = (9/16 pi^2) N (Gamma_B/gamma) (lambda/r)^2 / (n+1)
def Csup_far(r, nu, T, muB=0.1, n=1e28, Q=30):
    lamv = 1/(nu*100); N = n*(lamv/2)**3; GB = Grad(nu, muB); g_ = w_of(nu)/Q
    return 9/(16*np.pi**2)*N*(GB/g_)*(lamv/r)**2/(nth(nu, T) + 1)
R["Csup_far_closedform_1mm_1600"] = float(f"{Csup_far(1e-3, 1600, 300):.3g}")
R["Csup_far_closedform_1mm_1600_worst"] = float(f"{Csup_far(1e-3, 1600, 300, 0.3, 1e29, 100):.3g}")
R["Csup_numeric_1mm_1600_worst"] = float(f"{Cq(1e-3, 1600, 300, 1e14, 0.3, 1e29, 100):.3g}")
R["N_1600"] = float(f"{1e28*((1/(1600*100))/2)**3:.3g}")
R["GammaB_over_gamma_1600"] = float(f"{Grad(1600, 0.1)/(w_of(1600)/30):.3g}")
R["muA_saturation_D"] = float(f"{np.sqrt((w_of(1600)/30)/Grad(1600, 1.0)):.3g}")
json.dump(R, open(HERE/"output/retarded_results.json", "w"), indent=1)
print(json.dumps({k: v for k, v in R.items() if not k.startswith("series")}, indent=1))

# ---- Sections 2.3, 5.3, 8.1 with the full kernel (target linewidth 60 cm^-1; source linewidth 60 cm^-1 + radiative) ----
gam60 = w_of(60.0); k16 = 2*np.pi*1600*100
def g_full(r, muA, nu=1600, muB=0.1, n=1e28): return A1(nu, muA, muB, n)*F(2*np.pi*nu*100*r)/r**3
def C_full(r, muA): return 4*g_full(r, muA)**2/((gam60 + Grad(1600, muA))*gam60)
R["C_full_muA1e6"] = {f"{r:g}": float(f"{C_full(r, 1e6):.3g}") for r in (1e-6, 1e-5, 1e-3)}
R["C_full_sup"] = {f"{r:g}": float(f"{C_full(r, 1e14):.3g}") for r in (1e-6, 1e-5, 1e-3)}
R["g_over_omega_10um_muA1e6"] = float(f"{g_full(1e-5, 1e6)/w_of(1600):.2g}")
R["g_over_omega_10um_sup_resonant"] = float(f"{g_full(1e-5, 4.8e5)/w_of(1600):.2g}")
R["muA_resonance_limit_D"] = float(f"{np.sqrt(w_of(1600)/Grad(1600, 1.0)):.2g}")   # Gamma_rad = omega
# dispersive shift supremum over detuning and source strength: max_Delta g^2 Delta/(Delta^2 + kappa^2/4) = g^2/kappa
cm = lambda x: x/(2*np.pi*c_cm)                       # rad/s -> cm^-1
def shift_sup(r): muA = 1e14; return cm(g_full(r, muA)**2/(gam60 + Grad(1600, muA)))
R["dispersive_shift_sup_cm-1"] = {"1mm": float(f"{shift_sup(1e-3):.2g}"), "1cm": float(f"{shift_sup(1e-2):.2g}")}
R["r_detectable_shift_sup_um"] = round(brentq(lambda r: shift_sup(r) - 0.1, 1e-8, 1.0)*1e6, 2)
R["margin_1mm_Cmin_over_Csup"] = float(f"{Cmin/R['Cq_1mm_1600_supremum']:.3g}")
R["rE_factor_quasistatic"] = round(Cmin**(-1/6), 2); R["rE_factor_radiative"] = round(Cmin**(-1/2), 2)
edge = np.concatenate([[700.0], np.linspace(700, 760, 13)])
R["max_rE_carbonbands_um_by_T"] = {str(T): round(max(rq(v, T, a, b, n, q, Cmin=Cmin) for a, b, n, q in box for v in edge)*1e6, 1) for T in (4, 77, 300)}
R["max_rq_carbonbands_um_by_T"] = {str(T): round(max(rq(v, T, a, b, n, q) for a, b, n, q in box for v in edge)*1e6, 2) for T in (4, 77, 300)}
json.dump(R, open(HERE/"output/retarded_results.json", "w"), indent=1)
print(json.dumps({k: R[k] for k in ["Cmin_used", "margin_1mm_Cmin_over_Csup", "rE_factor_quasistatic", "rE_factor_radiative", "max_rE_carbonbands_um_by_T", "max_rq_carbonbands_um_by_T", "rE_1600_300K_um"]}, indent=1))
print(json.dumps({k: R[k] for k in ["C_full_muA1e6", "C_full_sup", "g_over_omega_10um_muA1e6", "g_over_omega_10um_sup_resonant", "muA_resonance_limit_D", "dispersive_shift_sup_cm-1", "r_detectable_shift_sup_um"]}, indent=1))
