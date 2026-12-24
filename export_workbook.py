"""Write PaperA_Simulation_Data.xlsx: numerical series for the reference model, measured XRD summaries,
and historical illustrative experimental templates.

Usage: python export_workbook.py   (run after reproduce_paperA.py, which writes output/key_results.json)
"""
import json, itertools, pathlib
import numpy as np, qutip as qt
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.comments import Comment

HERE = pathlib.Path(__file__).parent
R = json.load(open(HERE / "output/key_results.json"))
hbar, kB, c_cm, eps0, Debye = 1.054571817e-34, 1.380649e-23, 2.99792458e10, 8.8541878128e-12, 3.33564e-30
w_of = lambda nu: 2*np.pi*c_cm*nu
def nth(nu, T):
    x = hbar*w_of(nu)/(kB*T); return 0.0 if x > 700 else 1/np.expm1(x)
def A_coef(nu, muA=1e6, muB=0.1, n=1e28):
    lam = 1/(nu*100); return 2*muA*Debye*muB*Debye*np.sqrt(n*(lam/2)**3)/(4*np.pi*eps0*hbar)
def r_q(nu, T, muA=1e6, muB=0.1, n=1e28, Q=30):
    g = w_of(nu)/Q; return (2*A_coef(nu, muA, muB, n)/np.sqrt(g*g*(nth(nu, T)+1)))**(1/3)
MAT = {
 "bituminous": dict(einf=2.7, drude=None, osc=[(3400,350,.020),(2920,50,.015),(2850,40,.008),(1600,60,.030),(1450,40,.012),(1375,30,.006),(1260,120,.015),(870,30,.005),(815,30,.005),(750,30,.005)]),
 "anthracite": dict(einf=3.5, drude=(1500,3000), osc=[(3400,350,.005),(2920,50,.003),(1600,45,.040),(1440,40,.004),(1100,150,.006),(870,25,.010),(810,25,.010),(750,25,.010)]),
 "biochar": dict(einf=3.0, drude=(1000,4000), osc=[(3400,400,.030),(2920,60,.004),(1590,90,.035),(1440,60,.006),(1150,200,.030),(875,35,.006),(810,35,.006),(750,35,.006)]),
}
def eps(nu, m):
    p = MAT[m]; e = np.full_like(nu, p["einf"], dtype=complex)
    for v0, G, f in p["osc"]: e += f*v0**2/(v0**2 - nu**2 - 1j*G*nu)
    if p["drude"]: wp, gd = p["drude"]; e -= wp**2/(nu**2 + 1j*gd*nu)
    return e

wb = Workbook(); wb.properties.creator = "Dr Reji Kurien Thomas"; wb.properties.lastModifiedBy = "Dr Reji Kurien Thomas"; HDR = Font(name="Arial", bold=True); BODY = Font(name="Arial")
BLUE = Font(name="Arial", color="0000FF"); YEL = PatternFill("solid", fgColor="FFFF00"); GREY = Font(name="Arial", italic=True, color="808080")
DICT = []
def sheet(name, cols, rows, units, desc, src, fmt=None):
    ws = wb.create_sheet(name); ws.append(cols)
    for c in ws[1]: c.font = HDR
    for r in rows: ws.append([float(x) if isinstance(x, (np.floating, np.integer)) else x for x in r])
    for row in ws.iter_rows(min_row=2):
        for c in row:
            c.font = BODY
            if fmt and isinstance(c.value, float): c.number_format = fmt
    for i, c in enumerate(cols): ws.column_dimensions[chr(65+i)].width = max(14, len(c)+2)
    ws.freeze_panes = "A2"
    for c, u, d in zip(cols, units, desc): DICT.append((name, c, u, d, src))
    return ws

# Fig. 1a: dielectric loss
nu = np.arange(600, 3601, 2.0); E = {m: eps(nu, m).imag for m in MAT}
sheet("Fig1a_Dielectric", ["wavenumber_cm-1", "eps2_bituminous", "eps2_anthracite", "eps2_biochar"],
      zip(nu, E["bituminous"], E["anthracite"], E["biochar"]), ["cm^-1", "-", "-", "-"],
      ["Band wavenumber", "Imaginary dielectric function, bituminous coal", "Same, anthracite", "Same, pyrolysed biochar"], "Eq. (4), Table 4", "0.00000")

# Fig. 1b,c: coupled-mode frequencies against bare source frequency
def poles(m, nu_a, gg, kap=60.0):
    osc = [o for o in MAT[m]["osc"] if 1000 < o[0] < 2000]; ref = [o for o in MAT[m]["osc"] if abs(o[0]-1600) < 20][0]
    M = np.zeros((len(osc)+1,)*2, complex); M[0,0] = nu_a - 0.5j*kap
    for i, (v0, Gk, f) in enumerate(osc):
        M[i+1,i+1] = v0 - 0.5j*Gk; M[0,i+1] = M[i+1,0] = gg*ref[1]*np.sqrt((f*v0)/(ref[2]*ref[0]))
    return np.sort(np.linalg.eigvals(M).real)
rows = []
for gg in (0.05, 2.0):
    for m in MAT:
        for na in np.arange(1400, 1801, 5.0):
            for k, ev in enumerate(poles(m, na, gg)): rows.append((gg, m, na, k, ev))
sheet("Fig1bc_CoupledModes", ["g_over_gamma", "material", "source_cm-1", "branch_index", "mode_cm-1"], rows,
      ["-", "-", "cm^-1", "-", "cm^-1"], ["Coupling ratio", "Target", "Bare source frequency", "Eigenvalue index (sorted)", "Real part of coupled-mode frequency"], "Eq. (6)", "0.000")

# Table 3
sheet("Table3_Occupation", ["band", "wavenumber_cm-1", "n_th_300K"],
      [(b, float(v), R["n_th_300K"][k]) for b, v, k in zip(["Aliphatic C-H stretch", "Aromatic C=C", "Aromatic C-H out-of-plane", "Far-IR lattice", "Terahertz (1 THz)", "Microwave (10 GHz)", "Radio frequency (10 MHz)"],
       [2920, 1600, 800, 200, 33.356, 0.33356, 3.3356e-4], R["n_th_300K"])], ["-", "cm^-1", "-"], ["Band", "Wavenumber", "Bose occupation at 300 K"], "Table 5", "0.000E+00")

# Fig. 2a and Table 4: entanglement map, with Cq as a live formula
raw = np.loadtxt(HERE / "output/entanglement_map.csv", delimiter=",")
nl = [0, .003, .01, .03, .1, .3, 1.0]; gl = np.logspace(-2, 1, 13)
ws = sheet("Fig2a_Table4_Entanglement", ["n_th", "g_over_gamma", "peak_EN", "Cq"],
           [(n, g, raw[i, j], None) for i, n in enumerate(nl) for j, g in enumerate(gl)], ["-", "-", "-", "-"],
           ["Thermal occupation", "Coupling / linewidth (kappa = gamma)", "Peak logarithmic negativity", "Formula: 4 g^2 / (n_th + 1), Eq. (8)"], "Fig. 2a, Table 6, Eq. (8)", "0.0000")
for r in range(2, ws.max_row+1): ws[f"D{r}"] = f"=4*B{r}^2/(A{r}+1)"; ws[f"D{r}"].number_format = "0.000"; ws[f"D{r}"].font = BODY

# Fig. 2b, 2c and Fig. 6: retarded, radiation-limited coherence analysis (retarded_coherence.py)
RR = json.load(open(HERE / "output/retarded_results.json"))
Fb = lambda x: 2*np.sqrt(1 + x*x) + x*x
Grad = lambda nu, muA: w_of(nu)**3*(muA*Debye)**2/(3*np.pi*eps0*hbar*2.99792458e8**3)
def Cq_full(r, muA, nu=1600, T=300, Q=30):
    w = w_of(nu); g = A_coef(nu, muA)/2*Fb(2*np.pi*nu*100*r)/r**3
    return 4*g*g/((w/Q + Grad(nu, muA))*(w/Q)*(nth(nu, T) + 1))
rs = np.logspace(-7, -1, 121)
sheet("Fig2b_Cooperativity", ["distance_m", "Cq_muA_1D", "Cq_muA_1e3D", "Cq_muA_1e6D", "Cq_any_source"],
      [(r, Cq_full(r, 1), Cq_full(r, 1e3), Cq_full(r, 1e6), Cq_full(r, 1e14)) for r in rs],
      ["m", "-", "-", "-", "-"], ["Source-target distance", "Thermally corrected cooperativity, 1600 cm^-1, 300 K, source dipole 1 D, Eqs. (3'), (3'')", "Same, 10^3 D", "Same, 10^6 D", "Limit of an infinitely strong source, Eq. (9')"], "Eqs. (3'), (3''), (9'), Fig. 2b", "0.000E+00")
sheet("Fig2c_Fig6_CoherenceRadius", ["wavenumber_cm-1", "rq_4K_m", "rq_77K_m", "rq_300K_m", "rq_300K_min_admissible_m", "rq_300K_max_admissible_m", "rq_300K_quasistatic_eq9_m", "lambda_over_2pi_m"],
      [(v, a4, a77, a300, mn, mx, st, 1/(v*100)/(2*np.pi)) for v, a4, a77, a300, mn, mx, st in zip(RR["series_nu"], RR["series_rq_4K_m"], RR["series_rq_77K_m"], RR["series_rq_300K_m"], RR["series_rq_300K_min_m"], RR["series_rq_300K_max_m"], RR["series_rq_300K_static_m"])],
      ["cm^-1", "m", "m", "m", "m", "m", "m", "m"], ["Band wavenumber", "Coherence radius at 4 K (nominal), Proposition 2", "At 77 K", "At 300 K", "Minimum over admissible box (source dipole 1-1e10 D) at 300 K", "Maximum over admissible box at 300 K", "Quasi-static estimate, Eq. (9)", "Quasi-static edge"], "Proposition 2, Table C.1", "0.000E+00")

# Fig. 3a: efficiency (formula column) and Fig. 3b heat current
def eta(g, N=8, Om=0.2):
    a = qt.tensor(qt.destroy(N), qt.qeye(N)); b = qt.tensor(qt.qeye(N), qt.destroy(N))
    rho = qt.steadystate(g*(a.dag()*b + a*b.dag()) + Om*(a + a.dag()), [a, b])
    na, nb = qt.expect(a.dag()*a, rho), qt.expect(b.dag()*b, rho); return nb/(na + nb)
gs = np.logspace(-1.5, 0.6, 22)
ws = sheet("Fig3a_Efficiency", ["g_over_gamma", "eta_lindblad", "eta_bound_C_over_1pC"], [(g, eta(g), None) for g in gs], ["-", "-", "-"],
           ["Coupling / linewidth (kappa = gamma)", "Exact steady-state fraction of input power dissipated in target", "Formula: C/(1+C) with C = 4 g^2"], "Eq. (11), Fig. 3a", "0.000000")
for r in range(2, ws.max_row+1): ws[f"C{r}"] = f"=4*A{r}^2/(1+4*A{r}^2)"; ws[f"C{r}"].number_format = "0.000000"; ws[f"C{r}"].font = BODY
rng = np.random.default_rng(1); rows = []
for _ in range(40):
    g, k, gm = rng.uniform(.05, 2, 3); na_, nb_ = rng.uniform(0, 1.5, 2); N = 18
    a = qt.tensor(qt.destroy(N), qt.qeye(N)); b = qt.tensor(qt.qeye(N), qt.destroy(N))
    rho = qt.steadystate(g*(a.dag()*b + a*b.dag()), [np.sqrt(k*(na_+1))*a, np.sqrt(k*na_)*a.dag(), np.sqrt(gm*(nb_+1))*b, np.sqrt(gm*nb_)*b.dag()])
    rows.append((g, k, gm, na_, nb_, gm*(qt.expect(b.dag()*b, rho) - nb_), None))
ws = sheet("Fig3b_HeatCurrent", ["g", "kappa", "gamma", "n_a", "n_b", "J_lindblad", "J_eq12"], rows, ["rate", "rate", "rate", "-", "-", "quanta/time", "quanta/time"],
           ["Coupling", "Source decay rate", "Target decay rate", "Source bath occupation", "Target bath occupation", "Exact steady-state heat current", "Formula: Eq. (12)"], "Eq. (12), Fig. 3b", "0.000000")
for r in range(2, ws.max_row+1):
    ws[f"G{r}"] = f"=4*A{r}^2*B{r}*C{r}/((B{r}+C{r})*(B{r}*C{r}+4*A{r}^2))*(D{r}-E{r})"; ws[f"G{r}"].number_format = "0.000000"; ws[f"G{r}"].font = BODY

# Fig. 4a: mean-field and quantum Kerr response; Fig. 4c: g2(0)
D = 2.0; xs = np.linspace(0.001, 3.0, 300)
sheet("Fig4a_MeanField", ["x_scaled_occupation", "y_scaled_drive", "stable"], [(x, x*((D-x)**2 + .25), int(3*x*x - 4*D*x + D*D + .25 > 0)) for x in xs],
      ["-", "-", "1/0"], ["x = chi n / kappa", "y from Eq. (14), Delta = 2 kappa", "1 if dy/dx > 0 (stable branch)"], "Eq. (14)", "0.0000")
def kerr_n(chi, y):
    N = int(min(160, max(20, 3*D/chi + 15))); a = qt.destroy(N)
    H = -D*a.dag()*a + .5*chi*a.dag()*a.dag()*a*a + np.sqrt(y/chi)*(a + a.dag())
    return chi*qt.expect(a.dag()*a, qt.steadystate(H, [a]))
ys = np.linspace(0.05, 2.0, 40)
sheet("Fig4a_Quantum", ["y_scaled_drive", "x_chi_1.0", "x_chi_0.2", "x_chi_0.05"], [(y, kerr_n(1.0, y), kerr_n(0.2, y), kerr_n(0.05, y)) for y in ys],
      ["-", "-", "-", "-"], ["Scaled drive", "Exact steady-state scaled occupation, chi/kappa = 1", "chi/kappa = 0.2", "chi/kappa = 0.05"], "Fig. 4a", "0.0000")
rows = [(float(n), float(c), v) for n, d in R["g2_zero_delay"].items() for c, v in d.items()]
sheet("Fig4c_g2", ["n_th", "chi_over_kappa", "g2_0"], rows, ["-", "-", "-"], ["Thermal occupation", "Kerr / linewidth", "Zero-delay second-order correlation (Omega = 0.05 kappa)"], "Fig. 4c; Antibunching as a test case", "0.000")

# Fig. 5b: Liouvillian gap with the fit of Eq. (16) as formulas
ws = sheet("Fig5b_LiouvillianGap", ["chi_over_kappa", "gap_over_kappa", "kappa_over_chi", "fit_eq16"],
           [(c, g, None, None) for c, g in zip(R["liouvillian_gap"]["chi"], R["liouvillian_gap"]["gap"])], ["-", "-", "-", "-"],
           ["Kerr / linewidth", "Smallest nonzero Liouvillian decay rate (n_th = 0, Delta = 2 kappa, centre of window)", "Formula: 1/chi", "Formula: exp(slope kappa/chi + intercept), Eq. (16)"], "Eq. (16), Fig. 5b", "0.0000E+00")
ws["F1"] = "fit_slope"; ws["G1"] = R["liouvillian_gap"]["fit_slope"]; ws["F2"] = "fit_intercept"; ws["G2"] = R["liouvillian_gap"]["fit_intercept"]
for c in ("G1", "G2"): ws[c].font = BLUE; ws[c].comment = Comment("Least-squares fit of ln(gap) on kappa/chi for chi/kappa <= 0.2, from reproduce_paperA.py", "Dr Reji Kurien Thomas")
for r in range(2, ws.max_row+1):
    ws[f"C{r}"] = f"=1/A{r}"; ws[f"D{r}"] = f"=EXP($G$1*C{r}+$G$2)"
    for c in ("C", "D"): ws[f"{c}{r}"].number_format = "0.0000E+00"; ws[f"{c}{r}"].font = BODY

# Table C.1: Monte Carlo correlations (all 2000 draws)
rng = np.random.default_rng(7); nuc = np.linspace(700, 1800, 2201); names = list(MAT); rows = []
def eps_s(nu, m, sc):
    p = MAT[m]; e = np.full_like(nu, p["einf"], dtype=complex)
    for (v0, G, f), (a, b) in zip(p["osc"], sc): e += f*a*v0**2/(v0**2 - nu**2 - 1j*G*b*nu)
    if p["drude"]: wp, gd = p["drude"]; e -= wp**2/(nu**2 + 1j*gd*nu)
    return e
for i in range(2000):
    sp = {m: [(rng.uniform(.5, 1.5), rng.uniform(.5, 1.5)) for _ in MAT[m]["osc"]] for m in MAT}
    Ei = {m: eps_s(nuc, m, sp[m]).imag for m in MAT}
    rows.append([i+1] + [np.corrcoef(Ei[a], Ei[b])[0, 1] for a, b in itertools.combinations(names, 2)])
sheet("TableC1_MonteCarlo", ["draw", "r_bituminous_anthracite", "r_bituminous_biochar", "r_anthracite_biochar"], rows, ["-", "-", "-", "-"],
      ["Random draw (seed 7)", "Pearson correlation of eps2, 700-1800 cm^-1", "Same", "Same"], "Appendix C, Table C.1", "0.0000")

# Key results
def flat(d, p=""):
    for k, v in d.items():
        if isinstance(v, dict): yield from flat(v, p + k + " / ")
        else: yield (p + k, json.dumps(v) if isinstance(v, list) else v)
sheet("Key_Results", ["quantity", "value"], list(flat(R)) + [("retarded / " + k, v) for k, v in flat({k: v for k, v in RR.items() if not k.startswith("series")})], ["-", "-"], ["Name in reproduce_paperA.py output", "Value as quoted in the manuscript"], "output/key_results.json")

# Table 7: measured XRD (independent laboratory report, 4 December 2026), values as reported
import csv
X = list(csv.DictReader(open(HERE / "data/XRD_reported_values.csv")))
cols = ["code", "label", "group", "amorph", "kaol", "qtz", "d001_A", "L_kaol001_nm", "L_kaol25_nm", "L_qtz_nm"]
sheet("Table7_XRD_measured", cols, [[float(r[c]) if c not in ("code", "label", "group") and r[c] else (r[c] or None) for c in cols] for r in X],
      ["-", "-", "-", "%", "%", "%", "Å", "nm", "nm", "nm"],
      ["independent laboratory specimen suffix", "Sample ID in report", "Group as labelled", "Amorphous content (Rietveld)", "Kaolinite 1A (Rietveld)", "Quartz low (Rietveld)",
       "Kaolinite d001, observed peak maximum near 12.4 deg", "Scherrer size, kaolinite 001 (K = 0.89)", "Scherrer size, kaolinite peak near 24.9 deg (not listed for raw specimen)", "Scherrer size, quartz 101 near 26.6 deg"],
      "Table 8; measured, not simulated")
XS = json.load(open(HERE / "output/xrd_summary.json"))
sheet("Table7_XRD_summary", ["quantity", "control_min", "control_max", "control_spread", "treated_min", "treated_max", "treated_max_departure_from_control_range"],
      [[k] + [v[x] for x in ("ctl_min", "ctl_max", "ctl_spread", "trt_min", "trt_max", "max_dev_from_ctl_range")] for k, v in XS.items() if isinstance(v, dict)]
      + [["d-spacing per 0.019 deg step at d001 (A)", XS["d_per_step_A"], None, None, None, None, None]],
      ["-"] * 7, ["Column of Table7_XRD_measured", "", "", "", "Treated includes +2 days", "", "Section 9"], "Section 9; xrd_summary.json")

# Paper B experiment: design and blank template
ws = wb.create_sheet("PaperB_Design")
ws.append(["Factor", "Levels", "Purpose (historical design)"])
for r in [("Material", "bituminous coal; anthracite; pyrolysed biochar", "Composition test"), ("Distance r", "1 cm; 5 cm; 20 cm", "Distance scaling: r^-6 vs r^-2 vs constant"),
          ("Source frequency", "on-band; off-band, same power", "Frequency test"), ("Exposure duration", "short; long, same power", "Dose growth test"),
          ("Arm", "treated; sham with matched temperature and humidity history", "Separates field effect from dose")]: ws.append(list(r))
ws.append([]); ws.append(["Sample-size calculation (two-sided two-sample comparison, treated vs sham, per cell)"])
ws.append(["alpha", 0.05]); ws.append(["power", 0.80]); ws.append(["standardised effect size d to detect", 1.0])
ws.append(["n per arm per cell", "=CEILING(2*((NORMSINV(1-B9/2)+NORMSINV(B10))/B11)^2,1)"])
ws.append(["cells (3 materials x 3 distances x 2 frequencies x 2 durations)", 36]); ws.append(["total specimens (treated + sham)", "=B12*2*B13"])
for c in ("B9", "B10", "B11", "B13"): ws[c].font = BLUE; ws[c].fill = YEL
ws["B9"].comment = Comment("Assumption: conventional significance level; change as required.", "Dr Reji Kurien Thomas")
ws["B11"].comment = Comment("Assumption: smallest effect worth detecting, in SD units; set from pilot data.", "Dr Reji Kurien Thomas")
for row in ws.iter_rows():
    for c in row:
        if c.font != BLUE: c.font = HDR if c.row == 1 else BODY
ws.column_dimensions["A"].width = 60; ws.column_dimensions["B"].width = 48; ws.column_dimensions["C"].width = 44
ws = wb.create_sheet("PaperB_Template")
cols = ["specimen_id", "material", "arm", "distance_cm", "source_frequency", "exposure_min", "mass_g", "absorbed_energy_J",
        "peak_temperature_C", "moisture_before_pct", "moisture_after_pct", "ftir_1600_band_cm-1_before", "ftir_1600_band_cm-1_after",
        "raman_ID_IG_before", "raman_ID_IG_after", "xrd_d002_nm_before", "xrd_d002_nm_after", "calorific_value_MJ_kg_before", "calorific_value_MJ_kg_after", "notes"]
ws.append(cols); ws.append(["BIT-T-05-ON-L-R01", "bituminous", "treated", 5, "on-band", "long"] + ["(measure)"]*13 + ["HISTORICAL EXAMPLE ROW: design fields only; not measured data or current protocol"])
for c in ws[1]: c.font = HDR
for c in ws[2]: c.font = GREY
for r in range(3, 3+36*2*int(np.ceil(2*((1.959964+0.841621)/1.0)**2))):
    for j in range(1, len(cols)+1): ws.cell(r, j).fill = YEL
for i, c in enumerate(cols): ws.cell(1, i+1).comment = None; ws.column_dimensions[ws.cell(1, i+1).column_letter].width = max(14, len(c)+2)
ws.freeze_panes = "A2"
for (n, c, u, d) in [("PaperB_Template", c, u, d) for c, u, d in zip(cols,
    ["-", "-", "treated/sham", "cm", "on-band/off-band", "min", "g", "J", "deg C", "%", "%", "cm^-1", "cm^-1", "-", "-", "nm", "nm", "MJ/kg", "MJ/kg", "-"],
    ["Unique ID: material-arm-distance-frequency-duration-replicate", "Target material", "Treated or matched sham", "Source-specimen distance", "Source frequency relative to the 1600 cm^-1 band",
     "Exposure duration", "Specimen mass", "Calorimetric absorbed energy", "Maximum specimen temperature during exposure", "Moisture before", "Moisture after",
     "Fitted aromatic C=C band position before", "Same after", "Raman D/G intensity ratio before", "Same after", "XRD interlayer spacing before", "Same after",
     "Gross calorific value before", "Same after", "Free text"])]: DICT.append((n, c, u, d, "Historical design template (not the current protocol)"))

# README and data dictionary first
ws = wb["Sheet"]; ws.title = "README"
for line in ["QREC-MRT simulation data, measured XRD data and historical experimental template",
             "Numerical series and calculations for Figs. 1–6, Tables 4–6 and Appendix C. XRD values and summary: Table 8. See package data/ for additional XRD analyses.",
             "Measured XRD data are included. PaperB_Design and PaperB_Template are historical illustrative templates, not the geographical validation protocol in Tables 11 and 12.",
             "Legend: black = values or formulas; blue on yellow = assumptions you may change; yellow cells in PaperB_Template = cells to fill; grey italic row = format example only.",
             "Formula columns (Cq, eta bound, J_eq12, fit_eq16, sample size) recompute from adjacent cells; the historical sample-size template is not the current power analysis.",
             "Column definitions, units and current manuscript references: Data_Dictionary. Legacy tab names are retained for compatibility."]:
    ws.append([line])
ws["A1"].font = Font(name="Arial", bold=True, size=13)
for r in range(2, 7): ws[f"A{r}"].font = BODY
ws.column_dimensions["A"].width = 150
dd = wb.create_sheet("Data_Dictionary", 1); dd.append(["sheet", "column", "unit", "description", "source in manuscript"])
for c in dd[1]: c.font = HDR
for r in DICT: dd.append(list(r))
for row in dd.iter_rows(min_row=2):
    for c in row: c.font = BODY
for col, w in zip("ABCDE", (28, 34, 14, 80, 26)): dd.column_dimensions[col].width = w
dd.freeze_panes = "A2"
wb.save(HERE / "output/PaperA_Simulation_Data.xlsx"); print("saved", len(wb.sheetnames), "sheets")
