#!/usr/bin/env python3
"""
run_all.py  -  revised iron-model pipeline, v3 (single-file version)

Replaces the original iron_model.py (Stages 6-9).  One command runs everything:

    python run_all.py

Configuration comes from environment variables (all optional except IRON_MODEL
when the SBML file is not in the current folder):

    IRON_MODEL        full path to Lactobacillus_plantarum_WCFS1.xml
    IRON_OUT          output folder (default: results)
    PATRIC_FEATURES   path to patric_features_220668.9.csv (gene / locus / product columns)
    MEDIUM_A_FILE     optional CSV (columns: reaction, kind) that overrides the rebuilt Medium A
    CODE_COMMIT       git commit hash of this code (recorded in the run info)
    MU_MAX_REF        optional measured growth rate for the organic-cap calibration

Sections (they follow the change list, M1-M8):
    M1  defined medium, unit conversion, iron / oxygen sweeps, sensitivity, calibration
    M2  transporter capacity versus iron supply
    M3  full scenario table for both media + FVA + run info
    M4  FVA by optimality fraction, 2^4 factorial, combo reconciliation, relax screen
    M5  clinical values recomputed, why the model gives +50 %
    M6  target identity (gene level versus reaction level), regulator annotation
    M7  ferrichrome feasibility, isochorismate dead-end, siderophore scan, unregulated Fur scan
    S9  revised Stage 9 summary generated from the results
    ST  self-test (12 checks)
    M8  provenance: checksums, versions, code commit

Only reaction BOUNDS are ever changed, always inside a context manager, so the
model in memory is identical before and after every scenario.
"""
import datetime
import hashlib
import itertools
import json
import os
import platform
import re
import sys
import traceback
from importlib.metadata import PackageNotFoundError, version as pkg_version
from pathlib import Path

import numpy as np
import pandas as pd
import cobra
from cobra import Metabolite, Reaction
from cobra.flux_analysis import flux_variability_analysis, pfba

# =============================================================================
# configuration
# =============================================================================
MODEL_PATH = Path(os.environ.get("IRON_MODEL", "Lactobacillus_plantarum_WCFS1.xml"))
OUT = Path(os.environ.get("IRON_OUT", "results"))
PATRIC_PATH = os.environ.get("PATRIC_FEATURES", "")
_DEFAULT_A = Path(__file__).resolve().with_name("medium_A_defined.csv")   # the defined Medium A (Table S-M1)
MEDIUM_A_FILE = os.environ.get("MEDIUM_A_FILE", str(_DEFAULT_A) if _DEFAULT_A.exists() else "")
CODE_COMMIT = os.environ.get("CODE_COMMIT", "NOT SET")
MU_MAX_REF = os.environ.get("MU_MAX_REF", "")

MODEL_MD5 = "75e88bf8c5822dcb95502d937f02e8dd"   # model file used for all reported results
TOL = 1e-7                                        # solver tolerance (reset after every FVA)
BIG = 1000.0                                      # AGORA2 "unbounded" convention

# ---- reaction identifiers (AGORA2 naming) -----------------------------------
FE2_EX, FE3_EX, FECRM_EX, O2_EX = "EX_fe2(e)", "EX_fe3(e)", "EX_fecrm(e)", "EX_o2(e)"
T2, T3, TC = "FE2abc", "FE3abc", "FECRMabc"
IRON6 = [FE2_EX, FE3_EX, FECRM_EX, T2, T3, TC]
IRON_KEYWORDS = ["iron", "fe2", "fe3", "feo", "ferrous", "ferric", "fecrm"]

# ---- parameters.  ASSUMPTION = not measured here; cite it or label it ------
GUT_FE = 0.02            # mmol/gDW/h uptake bound per iron species (typed as "0.02 mM" originally)
GUT_O2 = 0.05            # mmol/gDW/h oxygen uptake bound (a flux, NOT a gas percentage)
GLUCOSE_CAP = 10.0       # mmol/gDW/h, Medium A
ORGANIC_CAP = 0.2        # mmol/gDW/h per organic nutrient, Medium A (CALIBRATION - see organic_calibration.csv)
CELL_DENSITY_X = 10.0    # gDW/L          ASSUMPTION
TRANSIT_T = 6.0          # h              ASSUMPTION (gut transit window used in Stage 2)

O2_CAPS = (0.0, 0.005, 0.01, 0.05, 1.0, 1000.0)
FOLDS = (1, 1.5, 2, 3, 5, 10)
SCAN = (0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10)
FVA_FRACS = (1.0, 0.99, 0.95, 0.9, 0.5)
FVA_TOLS = (1e-7, 1e-9)
MEDIA = ("open", "A")    # open = model default bounds; A = defined medium
DEF = dict(fe2=GUT_FE, fe3=GUT_FE, o2=GUT_O2, fecrm=None)

MEDIUM_A = {}            # reaction id -> 'inorganic' | 'organic' | 'glucose'  (filled in main)
PATRIC = None            # PATRIC feature table (filled in main if available)
R = {}                   # shared results used by the self-test and the Stage 9 text
FAILED = []


# =============================================================================
# small helpers
# =============================================================================
def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pkg(name):
    try:
        return pkg_version(name)
    except PackageNotFoundError:
        return "not installed"


def finite(x):
    return x is not None and isinstance(x, (int, float, np.floating)) and np.isfinite(x)


def pct(g, ref):
    """percent change of g relative to ref: (g / ref - 1) * 100  (the ONLY formula used)"""
    if not finite(g) or not finite(ref) or ref == 0:
        return float("nan")
    return (g / ref - 1.0) * 100.0


def loss(g, base):
    """percent growth lost relative to base; an infeasible / missing value counts as zero growth"""
    if not finite(base) or base <= 0:
        return float("nan")
    g = g if finite(g) else 0.0
    return (1.0 - g / base) * 100.0


def save(df, name):
    df = df.copy()
    for c in df.select_dtypes(include="number").columns:
        df[c] = df[c].round(10) + 0.0        # drops -4.4e-14 style noise and negative zero
    df.to_csv(OUT / name, index=False)
    print("  wrote %s  (%d rows)" % (name, len(df)))


def safe(label, fn, *args):
    print("\n== %s ==" % label)
    try:
        return fn(*args)
    except Exception:
        traceback.print_exc()
        FAILED.append(label)
        return None


# =============================================================================
# medium handling
# =============================================================================
def find_glucose(m):
    for rid in ("EX_glc_D(e)", "EX_glc(e)", "EX_glc__D(e)"):
        if rid in m.reactions:
            return rid
    for r in m.reactions:
        if r.id.startswith("EX_") and len(r.metabolites) == 1:
            if next(iter(r.metabolites)).id.lower().startswith("glc_d"):
                return r.id
    return None


def is_organic(r):
    met = next(iter(r.metabolites))
    f = (met.formula or "").strip()
    if not f:
        return True
    if f in ("CO2", "CO"):
        return False
    return re.search(r"C(?![a-z])", f) is not None


def build_medium_A(m):
    """Medium A = closed exchanges + the nutrients the model actually imports.

    The nutrient set is taken from the pFBA solution on the open gut medium (so no list is
    guessed).  Inorganic nutrients are unlimited, organic nutrients are capped at ORGANIC_CAP,
    glucose at GLUCOSE_CAP; iron, oxygen and ferrichrome are set per scenario.
    To use your own list instead, point MEDIUM_A_FILE to a CSV with columns: reaction, kind
    (kind = inorganic | organic | glucose).
    """
    if MEDIUM_A_FILE and Path(MEDIUM_A_FILE).exists():
        df = pd.read_csv(MEDIUM_A_FILE)
        out = {str(a): str(b) for a, b in zip(df["reaction"], df["kind"])}
        bad = [k for k in out if k not in m.reactions]
        if bad:
            sys.exit("ERROR: MEDIUM_A_FILE lists reactions not in the model: %s" % bad[:5])
        print("  Medium A read from %s" % MEDIUM_A_FILE)
        return out
    print("  WARNING: Medium A is being REBUILT from the pFBA uptake set. This is NOT the defined Table S-M1 medium\n"
          "  (15 inorganic + 43 organic, mu 0.5592). Put medium_A_defined.csv next to this script or set MEDIUM_A_FILE.")
    with m:
        apply_medium(m, "open", GUT_FE, GUT_FE, GUT_O2)
        try:
            sol = pfba(m)
        except Exception:
            sol = m.optimize()
        used = [r.id for r in m.reactions if r.id.startswith("EX_") and sol.fluxes[r.id] < -1e-9]
    out = {}
    for rid in used:
        if rid in (FE2_EX, FE3_EX, FECRM_EX, O2_EX):
            continue
        out[rid] = "organic" if is_organic(m.reactions.get_by_id(rid)) else "inorganic"
    glc = find_glucose(m)
    if glc:
        out[glc] = "glucose"
    return out


def apply_medium(m, medium, fe2=None, fe3=None, o2=None, fecrm=None, organic_cap=None, glc=None):
    """Set UPTAKE caps (positive numbers, mmol/gDW/h).  Call inside `with m:`.

    medium 'open': model default bounds; only the arguments that are not None are changed.
    medium 'A'   : every EX_ reaction is closed for uptake (secretion stays open), then the
                   Medium A nutrients are opened; o2=None means unlimited oxygen.
    """
    if medium == "A":
        cap = ORGANIC_CAP if organic_cap is None else organic_cap
        for r in m.reactions:
            if r.id.startswith("EX_"):
                r.lower_bound = 0.0
        for rid, kind in MEDIUM_A.items():
            r = m.reactions.get_by_id(rid)
            if kind == "inorganic":
                r.lower_bound = -BIG
            elif kind == "glucose":
                r.lower_bound = -(GLUCOSE_CAP if glc is None else glc)
            else:
                r.lower_bound = -cap
        if o2 is None:
            o2 = BIG
    elif glc is not None:
        gx = find_glucose(m)
        if gx:
            m.reactions.get_by_id(gx).lower_bound = -float(glc)
    for rid, v in ((FE2_EX, fe2), (FE3_EX, fe3), (O2_EX, o2), (FECRM_EX, fecrm)):
        if v is not None:
            m.reactions.get_by_id(rid).lower_bound = -float(v)


def solve(m, medium, fe2=GUT_FE, fe3=GUT_FE, o2=GUT_O2, fecrm=None, edits=None,
          organic_cap=None, glc=None):
    """one FBA.  Returns (growth, iron-reaction fluxes, binding bounds, solver status)."""
    with m:
        apply_medium(m, medium, fe2, fe3, o2, fecrm, organic_cap, glc)
        for rid, (lb, ub) in (edits or {}).items():
            r = m.reactions.get_by_id(rid)
            r.bounds = (r.lower_bound if lb is None else lb, r.upper_bound if ub is None else ub)
        sol = m.optimize()
        if sol.status != "optimal":
            return float("nan"), {}, [], sol.status
        flux = {rid: sol.fluxes[rid] for rid in IRON6}
        binding = []
        for rid in IRON6 + [O2_EX]:
            r = m.reactions.get_by_id(rid)
            f = sol.fluxes[rid]
            if r.lower_bound < 0 and abs(f - r.lower_bound) <= 1e-7:
                binding.append(rid + "@lb")
            if 0 < r.upper_bound < BIG - 1 and abs(f - r.upper_bound) <= 1e-7:
                binding.append(rid + "@ub")
        return sol.objective_value, flux, binding, sol.status


def run(m, rows, medium, group, name, ref=None, meta=None, **kw):
    """solve one scenario and append a fully documented row (bounds, status, fluxes)."""
    p = dict(DEF)
    p.update(kw)
    edits = p.get("edits") or {}
    g, flux, binding, status = solve(m, medium, **p)
    row = dict(
        scenario_id="S%03d" % (len(rows) + 1), medium=medium, group=group, scenario=name,
        fe2_cap=p["fe2"], fe3_cap=p["fe3"],
        o2_cap=("default" if p["o2"] is None else p["o2"]), fecrm_cap=p["fecrm"],
        edits="; ".join("%s[%s,%s]" % (k, v[0], v[1]) for k, v in edits.items()),
        growth=g, reference_mu=ref,
        improvement_pct=pct(g, ref) if ref is not None else float("nan"),
        status=status, binding="; ".join(binding))
    for rid in IRON6:
        row["flux_" + rid] = flux.get(rid, float("nan"))
    if meta:
        row.update(meta)
    rows.append(row)
    return row


def wt_flux(m, medium, rids):
    """pFBA fluxes of the wild type (a unique, minimal-flux reference vertex)."""
    with m:
        apply_medium(m, medium, GUT_FE, GUT_FE, GUT_O2)
        try:
            sol = pfba(m)
        except Exception:
            sol = m.optimize()
        return {rid: sol.fluxes[rid] for rid in rids}


# =============================================================================
# M1  defined medium, units, sweeps
# =============================================================================
def m1_defined_medium(m):
    rows = []
    for medium in MEDIA:
        with m:
            apply_medium(m, medium, GUT_FE, GUT_FE, GUT_O2)
            for r in m.reactions:
                if r.id.startswith("EX_"):
                    role = MEDIUM_A.get(r.id, "")
                    if r.id in (FE2_EX, FE3_EX, O2_EX, FECRM_EX):
                        role = "scenario parameter"
                    rows.append(dict(medium=medium, reaction=r.id, name=r.name,
                                     lower_bound=r.lower_bound, upper_bound=r.upper_bound,
                                     medium_A_role=role))
    save(pd.DataFrame(rows), "Table_S-M1_medium.csv")


def m1_unit_conversion():
    conc = GUT_FE
    conv = conc / (CELL_DENSITY_X * TRANSIT_T)
    df = pd.DataFrame([
        ["concentration typed in the manuscript", conc, "mM (= mmol/L)", "Stage 2 parameter table"],
        ["cell density X", CELL_DENSITY_X, "gDW/L", "ASSUMPTION - cite or measure"],
        ["transit time T", TRANSIT_T, "h", "ASSUMPTION - cite"],
        ["converted bound  C / (X * T)", conv, "mmol/gDW/h", "this is dimensionally a flux"],
        ["bound actually typed into the model", GUT_FE, "mmol/gDW/h", "original code (lower_bound = -0.02)"],
        ["typed / converted", GUT_FE / conv, "-", "how much larger the typed bound is"],
    ], columns=["quantity", "value", "unit", "note"])
    save(df, "Table_S-M2_unit_conversion.csv")
    R["conv"] = conv
    print("  typed bound %.4f vs converted %.5f  (ratio %.0f)" % (GUT_FE, conv, GUT_FE / conv))
    return conv


def m1_iron_sweep(m, wt, conv):
    xs = sorted(set([0.0001, 0.0003, round(conv, 6), 0.001, 0.005, 0.0112, 0.02, 0.03,
                     0.04, 0.05, 0.06, 0.08, 0.10, 1.0]))
    rows = []
    for medium in MEDIA:
        for x in xs:
            g = solve(m, medium, fe2=x, fe3=x, o2=GUT_O2)[0]
            rows.append(dict(medium=medium, fe_each=x, growth=g, pct_vs_gut_baseline=pct(g, wt[medium])))
    save(pd.DataFrame(rows), "iron_bound_sweep.csv")


def m1_knockout_vs_oxygen(m, conv):
    rows = []
    for medium in MEDIA:
        for fe in (GUT_FE, round(conv, 6)):
            for o2 in O2_CAPS:
                base = solve(m, medium, fe2=fe, fe3=fe, o2=o2)[0]
                for rid in IRON6:
                    g = solve(m, medium, fe2=fe, fe3=fe, o2=o2, edits={rid: (0.0, 0.0)})[0]
                    rows.append(dict(medium=medium, fe_each=fe, o2_cap=o2, reaction=rid,
                                     baseline_growth=base, ko_growth=g, pct_loss=loss(g, base)))
    save(pd.DataFrame(rows), "knockout_vs_oxygen.csv")


def m1_sensitivity(m):
    """one-at-a-time sensitivity in Medium A (several parameters only matter there)."""
    p0 = dict(fe=GUT_FE, o2=GUT_O2, organic_cap=ORGANIC_CAP, glc=GLUCOSE_CAP,
              C=GUT_FE, X=CELL_DENSITY_X, T=TRANSIT_T, use_conv=False)

    def growth(p):
        fe = p["C"] / (p["X"] * p["T"]) if p["use_conv"] else p["fe"]
        return solve(m, "A", fe2=fe, fe3=fe, o2=p["o2"], organic_cap=p["organic_cap"], glc=p["glc"])[0]

    rows = []
    g0 = growth(p0)
    rows.append(dict(parameter="baseline (typed bound)", factor=1.0, value=np.nan, growth=g0, pct_change=0.0))
    for name in ("fe", "o2", "organic_cap", "glc"):
        for f in (0.5, 2.0):
            p = dict(p0)
            p[name] = p0[name] * f
            g = growth(p)
            rows.append(dict(parameter=name, factor=f, value=p[name], growth=g, pct_change=pct(g, g0)))
    pc = dict(p0)
    pc["use_conv"] = True
    gc = growth(pc)
    rows.append(dict(parameter="baseline (converted bound C/(X*T))", factor=1.0, value=np.nan,
                     growth=gc, pct_change=0.0))
    for name in ("X", "T"):
        for f in (0.5, 2.0):
            p = dict(pc)
            p[name] = p0[name] * f
            g = growth(p)
            rows.append(dict(parameter=name, factor=f, value=p[name], growth=g, pct_change=pct(g, gc)))
    save(pd.DataFrame(rows), "sensitivity_oat.csv")


def m1_organic_calibration(m):
    rows = []
    for cap in (0.05, 0.1, 0.2, 0.5, 1.0):
        g_gut = solve(m, "A", organic_cap=cap)[0]
        g_unl = solve(m, "A", fe2=1.0, fe3=1.0, organic_cap=cap)[0]
        rows.append(dict(organic_cap=cap, growth_gut_iron=g_gut, growth_iron_unlimited=g_unl))
    df = pd.DataFrame(rows)
    save(df, "organic_calibration.csv")
    if MU_MAX_REF:
        try:
            mu = float(MU_MAX_REF)
            first = df.iloc[0]
            slope = first["growth_iron_unlimited"] / first["organic_cap"]
            print("  organic cap that gives mu = %.3f (organic-limited, linear estimate): %.3f"
                  % (mu, mu / slope))
        except ValueError:
            print("  MU_MAX_REF is not a number; ignored")
    return df


# =============================================================================
# M2  capacity versus supply
# =============================================================================
def m2_capacity_supply(m, wt):
    rows = []
    for medium in MEDIA:
        ref = wt[medium]
        vwt = wt_flux(m, medium, [T2])[T2]
        run(m, rows, medium, "M2", "A_control", ref=ref, meta=dict(fold_k=1))
        for k in FOLDS:
            arms = [
                ("B_cap_set_to_original_20xk", dict(edits={T2: (None, 20.0 * k)})),   # model default ub is 1000: this is not a relaxation
                ("C_supply_alone", dict(fe2=GUT_FE * k)),
                ("D_original_design", dict(fe2=GUT_FE * k, edits={T2: (None, 20.0 * k)})),
            ]
            if vwt > 1e-9:
                arms += [
                    ("E_capLimitedWT_capacity_alone", dict(edits={T2: (None, vwt * k)})),
                    ("F_capLimitedWT_supply_and_capacity",
                     dict(fe2=GUT_FE * k, edits={T2: (None, vwt * k)})),
                ]
            for name, kw in arms:
                run(m, rows, medium, "M2", name, ref=ref, meta=dict(fold_k=k, wt_FE2abc_flux=vwt), **kw)
    save(pd.DataFrame(rows), "M2_capacity_vs_supply.csv")


# =============================================================================
# M3  scenarios for both media, FVA, run info
# =============================================================================
def fva_table(m, media=MEDIA, fracs=FVA_FRACS, tols=FVA_TOLS):
    rows = []
    for medium in media:
        for tol in tols:
            for fr in fracs:
                with m:
                    apply_medium(m, medium, GUT_FE, GUT_FE, GUT_O2)
                    m.tolerance = tol
                    df = flux_variability_analysis(m, reaction_list=IRON6,
                                                   fraction_of_optimum=fr, processes=1)
                m.tolerance = TOL      # a with-block does NOT revert the tolerance
                for rid, r in df.iterrows():
                    rows.append(dict(medium=medium, tolerance=tol, fraction=fr, reaction=rid,
                                     minimum=r["minimum"], maximum=r["maximum"],
                                     width=r["maximum"] - r["minimum"]))
    return pd.DataFrame(rows)


def m3_scenarios(m, wt):
    rows = []
    for medium in MEDIA:
        ref = wt[medium]
        run(m, rows, medium, "baseline", "gut baseline", ref=ref)
        for x in SCAN:
            run(m, rows, medium, "iron_scan_both_original_O2default", "fe2=fe3=%s" % x,
                ref=ref, fe2=x, fe3=x, o2=None)
        for x in SCAN:
            run(m, rows, medium, "iron_scan_both_O2cap0.05", "fe2=fe3=%s" % x,
                ref=ref, fe2=x, fe3=x, o2=GUT_O2)
        for rid in IRON6:
            run(m, rows, medium, "knockout", "KO " + rid, ref=ref, edits={rid: (0.0, 0.0)})
        for k in FOLDS:
            run(m, rows, medium, "strain1_original_design",
                "EX_fe2 x%s, FE2abc ub 20 x%s" % (k, k), ref=ref, fe2=GUT_FE * k,
                edits={T2: (None, 20.0 * k)}, meta=dict(fold_k=k))
        for k in FOLDS:
            run(m, rows, medium, "strain1_fe2_supply_only", "EX_fe2 x%s (Fe3 fixed)" % k,
                ref=ref, fe2=GUT_FE * k, meta=dict(fold_k=k))
        for k in FOLDS:
            run(m, rows, medium, "strain1_fe2_and_fe3_supply", "EX_fe2 and EX_fe3 x%s" % k,
                ref=ref, fe2=GUT_FE * k, fe3=GUT_FE * k, meta=dict(fold_k=k))
        for s in (0, 0.005, 0.01, 0.02, 0.05):
            run(m, rows, medium, "strain2_ferrichrome", "ferrichrome %s" % s, ref=ref, fecrm=s)
        for k, s in [(1, 0), (2, 0.01), (2, 0.02), (3, 0.02), (5, 0.05)]:
            run(m, rows, medium, "strain3_combined", "FE2abc x%s + ferrichrome %s" % (k, s),
                ref=ref, fe2=GUT_FE * k, fecrm=s, edits={T2: (None, 20.0 * k)}, meta=dict(fold_k=k))
    df = pd.DataFrame(rows)
    save(df, "M3_scenarios.csv")
    fva = fva_table(m, fracs=(0.9,), tols=(TOL,))
    save(fva, "M3_fva.csv")
    return df


def write_run_info(m):
    info = dict(
        timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        command=" ".join(sys.argv),
        model_file=str(MODEL_PATH), model_md5=R.get("md5"), model_md5_expected=MODEL_MD5,
        model_md5_matches=R.get("md5_ok"), model_sha256=R.get("sha256"),
        n_reactions=len(m.reactions), n_metabolites=len(m.metabolites), n_genes=len(m.genes),
        objective=str(m.objective.expression),
        python=platform.python_version(), platform=platform.platform(),
        cobra=pkg("cobra"), optlang=pkg("optlang"), swiglpk=pkg("swiglpk"),
        pandas=pkg("pandas"), numpy=pkg("numpy"),
        solver=m.solver.interface.__name__, solver_tolerance=m.tolerance,
        code_commit=CODE_COMMIT,
        medium_A_source=(MEDIUM_A_FILE if MEDIUM_A_FILE else "rebuilt from pFBA uptake set"),
        medium_A_n_inorganic=sum(1 for v in MEDIUM_A.values() if v == "inorganic"),
        medium_A_n_organic=sum(1 for v in MEDIUM_A.values() if v == "organic"),
        parameters=dict(GUT_FE=GUT_FE, GUT_O2=GUT_O2, GLUCOSE_CAP=GLUCOSE_CAP, ORGANIC_CAP=ORGANIC_CAP,
                        CELL_DENSITY_X_ASSUMED=CELL_DENSITY_X, TRANSIT_T_ASSUMED=TRANSIT_T),
        wild_type_growth=R.get("wt"),
        model_modifications="None. Only reaction bounds were changed, in memory, inside context managers. "
                            "The hypothetical ferrichrome-release reaction was added to a COPY only.",
        failed_steps=FAILED)
    (OUT / "M3_run_info.json").write_text(json.dumps(info, indent=2, default=str), encoding="utf-8")
    print("  wrote M3_run_info.json")


# =============================================================================
# M4  FVA classes, factorial, combo reconciliation, relax screen, ceiling
# =============================================================================
def m4_fva(m):
    df = fva_table(m)
    save(df, "fva_by_fraction.csv")
    lo, hi = min(FVA_FRACS), max(FVA_FRACS)
    cls = []
    for medium in MEDIA:
        for rid in IRON6:
            d = df[(df.medium == medium) & (df.reaction == rid) & (np.isclose(df.tolerance, FVA_TOLS[0]))]
            loose = d[np.isclose(d.fraction, lo)].iloc[0]
            tight = d[np.isclose(d.fraction, hi)].iloc[0]
            maxabs = max(abs(loose.minimum), abs(loose.maximum))
            w1 = tight.width
            c = "BLOCKED" if maxabs <= 1e-9 else ("RIGID" if w1 <= 1e-6 else "FLEXIBLE")
            cls.append({"medium": medium, "reaction": rid, "loosest_fraction": lo,
                        "max_abs_flux_at_loosest": maxabs, "width_at_fraction_1.0": w1, "class": c})
    save(pd.DataFrame(cls), "reaction_class.csv")


def m4_factorial(m, wt):
    four = [FE2_EX, T2, FE3_EX, T3]
    rows = []
    for medium in MEDIA:
        for state in itertools.product((1, 0), repeat=4):
            edits = {rid: (0.0, 0.0) for rid, s in zip(four, state) if s == 0}
            g, flux, binding, status = solve(m, medium, edits=edits)
            row = dict(medium=medium, state="".join(map(str, state)))
            for rid, s in zip(four, state):
                row[rid + "_open"] = s
            row.update(growth=g, pct_vs_gut_baseline=pct(g, wt[medium]), status=status)
            rows.append(row)
    save(pd.DataFrame(rows), "factorial_2x4.csv")


def m4_combos(m, wt):
    """what the four earlier 'combination' scenarios really opened (three were identical)."""
    combos = [
        ("Combo 1: EX_fe2 + EX_fe3", [FE2_EX, FE3_EX, T2, T3]),
        ("Combo 2: EX_fe2 + FE3abc", [FE2_EX, T2, FE3_EX, T3]),
        ("Combo 3: FE2abc + EX_fe2", [FE2_EX, T2]),
        ("Combo 4: FE2abc + FE3abc", [FE2_EX, FE3_EX, T2, T3]),
    ]
    seen, rows = {}, []
    for name, opened in combos:
        edits = {rid: (0.0, 0.0) for rid in IRON6 if rid not in opened}
        g = solve(m, "open", edits=edits)[0]
        sig = "+".join(sorted(opened))
        first = seen.setdefault(sig, name)
        rows.append(dict(combo=name, reactions_left_open=sig, growth=g,
                         pct_vs_gut_baseline=pct(g, wt["open"]),
                         identical_by_construction_to=("" if first == name else first)))
    save(pd.DataFrame(rows), "combo_reconciliation.csv")


def m4_routes(m, wt):
    rows = []
    for medium in MEDIA:
        for fe2_on in (1, 0):
            for fe3_on in (1, 0):
                edits = {}
                if not fe2_on:
                    edits.update({FE2_EX: (0.0, 0.0), T2: (0.0, 0.0)})
                if not fe3_on:
                    edits.update({FE3_EX: (0.0, 0.0), T3: (0.0, 0.0)})
                g = solve(m, medium, edits=edits)[0]
                rows.append(dict(medium=medium, fe2_route_open=fe2_on, fe3_route_open=fe3_on,
                                 growth=g, pct_vs_gut_baseline=pct(g, wt[medium])))
    save(pd.DataFrame(rows), "iron_route_combinations.csv")


def m4_relax_screen(m, wt):
    """double every finite uptake cap, one at a time: which cap limits growth?"""
    rows = []
    for medium in MEDIA:
        with m:
            apply_medium(m, medium, GUT_FE, GUT_FE, GUT_O2)
            caps = [r.id for r in m.reactions
                    if r.id.startswith("EX_") and -BIG < r.lower_bound < 0]
        for rid in caps:
            with m:
                apply_medium(m, medium, GUT_FE, GUT_FE, GUT_O2)
                r = m.reactions.get_by_id(rid)
                old = r.lower_bound
                r.lower_bound = 2.0 * old
                g = m.slim_optimize()
            rows.append(dict(medium=medium, reaction=rid, cap_before=old, cap_after=2.0 * old,
                             growth=g, gain_pct=pct(g, wt[medium])))
    df = pd.DataFrame(rows).sort_values(["medium", "gain_pct"], ascending=[True, False])
    save(df, "relax_screen.csv")
    for medium in MEDIA:
        d = df[df.medium == medium]
        if len(d):
            print("  top cap in medium %s: %s (%+.1f%% when doubled)"
                  % (medium, d.iloc[0]["reaction"], d.iloc[0]["gain_pct"]))


def m4_max_uptake(m, wt):
    """stoichiometric ceiling of each transporter (growth >= 0.9 x gut baseline, supply relaxed).
    Transporters stay irreversible (the original code made them reversible)."""
    rows = []
    for medium in MEDIA:
        for rid, label in ((T2, "Fe2+"), (T3, "Fe3+"), (TC, "ferrichrome")):
            with m:
                apply_medium(m, medium, BIG if rid != TC else GUT_FE, BIG if rid != TC else GUT_FE,
                             GUT_O2, fecrm=(BIG if rid == TC else None))
                m.reactions.get_by_id("biomass524").lower_bound = 0.9 * wt[medium]
                m.objective = m.reactions.get_by_id(rid)
                m.objective_direction = "max"
                v = m.slim_optimize()
            note = "stoichiometric ceiling, not a physiological capacity"
            if finite(v) and v >= BIG - 1:
                note = "reaches the default bound: no stoichiometric ceiling found"
            rows.append(dict(medium=medium, transporter=rid, substrate=label,
                             max_flux=(v if finite(v) else 0.0), note=note))
    save(pd.DataFrame(rows), "max_iron_uptake.csv")


# =============================================================================
# M5  clinical values recomputed
# =============================================================================
CLINICAL_PAIRS = [
    # (label, control %, probiotic %, source).  ONLY values quoted in the manuscript / reviewer
    # report are filled in.  Add further rows after checking them in the original papers.
    ("fruit-drink study, as quoted in the manuscript", 20.1, 29.1,
     "manuscript Introduction; reviewer Major 5"),
]


def m5_clinical(m):
    rows = []
    for label, a, b, src in CLINICAL_PAIRS:
        rows.append(dict(comparison=label, control_pct=a, probiotic_pct=b,
                         abs_difference_pp=b - a, relative_change_pct=(b / a - 1) * 100, source=src))
    save(pd.DataFrame(rows), "clinical_values_recomputed.csv")
    R["clinical_rel"] = rows[0]["relative_change_pct"] if rows else float("nan")

    g0 = solve(m, "open")[0]
    g_sup = solve(m, "open", fe2=GUT_FE * 2)[0]
    g_cap = solve(m, "open", edits={T2: (None, 20.0 * 2)})[0]
    g_both = solve(m, "open", fe2=GUT_FE * 2, fe3=GUT_FE * 2)[0]
    R["sup_pct"], R["cap_pct"] = pct(g_sup, g0), pct(g_cap, g0)
    df = pd.DataFrame([
        dict(item="wild-type total iron supply bound (EX_fe2 + EX_fe3)", value=2 * GUT_FE, note=""),
        dict(item="Fe2+ supply doubled, Fe3+ fixed: total supply bound", value=3 * GUT_FE, note=""),
        dict(item="ratio of total supply bounds", value=1.5, note="= 0.06 / 0.04"),
        dict(item="growth ratio, supply x2 / control", value=g_sup / g0 if g0 else np.nan,
             note="equals the supply ratio: the +50% is the arithmetic of the bounds"),
        dict(item="growth change when the FE2abc upper bound is set to the original 2x value, 40 (model default 1000) (%)", value=R["cap_pct"],
             note="capacity is not what changes growth in this model"),
        dict(item="growth change when Fe2+ and Fe3+ supply are both doubled (%)", value=pct(g_both, g0),
             note=""),
    ])
    save(df, "why_model_gives_50pct.csv")


# =============================================================================
# M6  target identity
# =============================================================================
def load_patric():
    global PATRIC
    if not PATRIC_PATH or not Path(PATRIC_PATH).exists():
        print("WARNING: PATRIC_FEATURES not set or file not found - gene / locus / product "
              "columns will be EMPTY")
        return
    df = pd.read_csv(PATRIC_PATH, sep=None, engine="python", dtype=str)
    df.columns = [re.sub(r"\W+", "_", c.strip().lower()).strip("_") for c in df.columns]
    peg_col = None
    for c in df.columns:
        vals = df[c].dropna().head(200)
        if len(vals) and vals.str.contains(r"\.peg\.\d+", regex=True).any():
            peg_col = c
            break
    if peg_col is None:
        print("WARNING: no column with PATRIC peg IDs found in %s; gene columns will be EMPTY" % PATRIC_PATH)
        return
    df["_peg"] = df[peg_col].str.extract(r"\.peg\.(\d+)")[0]
    PATRIC = df.dropna(subset=["_peg"]).drop_duplicates("_peg").set_index("_peg")
    print("  PATRIC features loaded: %d peg records (peg column: %s)" % (len(PATRIC), peg_col))


def _val(row, key):
    if PATRIC is None or key not in PATRIC.columns:
        return ""
    v = row[key]
    return "" if pd.isna(v) else str(v)


def gene_info(gene_id):
    mt = re.search(r"(\d+)$", gene_id)
    peg = mt.group(1) if mt else ""
    out = dict(gene=gene_id, peg=peg, locus_tags="", gene_name="", product="")
    if PATRIC is not None and peg in PATRIC.index:
        row = PATRIC.loc[peg]
        tags = [_val(row, c) for c in ("locus_tag", "alt_locus_tag", "refseq_locus_tag")]
        out["locus_tags"] = "; ".join(t for t in tags if t)
        out["gene_name"] = _val(row, "gene_symbol") or _val(row, "gene")
        out["product"] = _val(row, "product")
    return out


def iron_reaction_list(m):
    ids = [r.id for r in m.reactions
           if any(k in (r.name or "").lower() or k in r.id.lower() for k in IRON_KEYWORDS)]
    for rid in IRON6:
        if rid not in ids:
            ids.append(rid)
    return ids


def m6_target_identity(m, wt):
    rows, summary = [], {}
    for rid in iron_reaction_list(m):
        r = m.reactions.get_by_id(rid)
        genes = sorted(r.genes, key=lambda g: g.id)
        infos = [gene_info(g.id) for g in genes]
        summary[rid] = infos
        rows.append(dict(
            reaction=rid, name=r.name, equation=r.reaction,
            lower_bound=r.lower_bound, upper_bound=r.upper_bound,
            gene_reaction_rule=r.gene_reaction_rule,
            genes="; ".join(g.id for g in genes) or "NO GENE ASSIGNED",
            patric_peg="; ".join(i["peg"] for i in infos),
            locus_tags="; ".join(i["locus_tags"] for i in infos),
            gene_names="; ".join(i["gene_name"] for i in infos),
            products="; ".join(i["product"] for i in infos)))
    save(pd.DataFrame(rows), "reactions_iron.csv")
    R["gene_summary"] = summary

    ko = []
    for medium in MEDIA:
        for rid in IRON6:
            r = m.reactions.get_by_id(rid)
            genes = sorted(r.genes, key=lambda g: g.id)
            g_rxn = solve(m, medium, edits={rid: (0.0, 0.0)})[0]
            ko.append(dict(medium=medium, level="reaction", target=rid,
                           genes="; ".join(g.id for g in genes) or "NO GENE ASSIGNED",
                           n_reactions_affected=1, growth=g_rxn,
                           pct_change=pct(g_rxn if finite(g_rxn) else 0.0, wt[medium])))
            if not genes:
                ko.append(dict(medium=medium, level="gene", target=rid + " (NO GENE ASSIGNED)",
                               genes="NO GENE ASSIGNED", n_reactions_affected=0,
                               growth=float("nan"), pct_change=float("nan")))
            for gene in genes:
                with m:
                    apply_medium(m, medium, GUT_FE, GUT_FE, GUT_O2)
                    gene.knock_out()
                    g = m.slim_optimize()
                info = gene_info(gene.id)
                ko.append(dict(medium=medium, level="gene", target=rid, genes=gene.id,
                               n_reactions_affected=len(gene.reactions), growth=g,
                               pct_change=pct(g if finite(g) else 0.0, wt[medium]),
                               patric_peg=info["peg"], locus_tags=info["locus_tags"],
                               product=info["product"]))
    save(pd.DataFrame(ko), "knockout_gene_vs_reaction.csv")


def m6_regulators():
    cols = ["patric_peg", "locus_tags", "gene", "product"]
    R["regulators"] = []
    if PATRIC is None or "product" not in PATRIC.columns:
        save(pd.DataFrame(columns=cols), "regulators_annotation.csv")
        print("  PATRIC table not available - regulator list is empty")
        return
    pat = r"(?i)\b(?:fur|zur|perr|ferric uptake|iron[- ]dependent(?: transcriptional)? repressor|dtxr|mntr)\b"
    hit = PATRIC[PATRIC["product"].fillna("").str.contains(pat, regex=True)]
    rows = []
    for peg, row in hit.iterrows():
        tags = [_val(row, c) for c in ("locus_tag", "alt_locus_tag", "refseq_locus_tag")]
        rows.append(dict(patric_peg=peg, locus_tags="; ".join(t for t in tags if t),
                         gene=_val(row, "gene_symbol") or _val(row, "gene"), product=_val(row, "product")))
    save(pd.DataFrame(rows, columns=cols), "regulators_annotation.csv")
    R["regulators"] = rows
    print("  NOTE: LP_RS03750 / LP_RS13620 cannot be mapped from the PATRIC file (no LP_RS tags); "
          "check them against the RefSeq annotation at NCBI.")


# =============================================================================
# M7  siderophore / ferrichrome / Fur checks
# =============================================================================
def consumers_of(met):
    return [r for r in met.reactions
            if (r.metabolites[met] < 0 and r.upper_bound > 0) or (r.metabolites[met] > 0 and r.lower_bound < 0)]


def producers_of(met):
    return [r for r in met.reactions
            if (r.metabolites[met] > 0 and r.upper_bound > 0) or (r.metabolites[met] < 0 and r.lower_bound < 0)]


def m7_ferrichrome(m, wt):
    mets = [x for x in m.metabolites if x.id.lower().startswith("fecrm") and x.compartment == "c"]
    rows, cons_ids = [], []
    for x in mets:
        cons, prod = consumers_of(x), producers_of(x)
        cons_ids += [r.id for r in cons if r.id != TC]
        for r in x.reactions:
            role = "consumer" if r in cons else ("producer" if r in prod else "blocked")
            rows.append(dict(metabolite=x.id, reaction=r.id, role=role, equation=r.reaction))
    with m:
        apply_medium(m, "open", GUT_FE, GUT_FE, GUT_O2, fecrm=10.0)
        m.objective = m.reactions.get_by_id(TC)
        m.objective_direction = "max"
        mx = m.slim_optimize()
    mx = mx if finite(mx) else 0.0
    rows.append(dict(metabolite="(summary)", reaction="consumers of fecrm[c] other than " + TC,
                     role=str(len(cons_ids)), equation="max %s flux with ferrichrome supplied = %.6g" % (TC, mx)))
    save(pd.DataFrame(rows), "ferrichrome_feasibility.csv")
    R["fecrm_consumers"], R["fecrm_max_flux"] = cons_ids, mx
    print("  consumers of fecrm[c]: %d | max %s flux: %.6g" % (len(cons_ids), TC, mx))

    # HYPOTHETICAL release step, added to a COPY only
    out = []
    if mets and "fe2[c]" in m.metabolites:
        mc = m.copy()
        fcc = mc.metabolites.get_by_id(mets[0].id)
        fe2c = mc.metabolites.get_by_id("fe2[c]")
        apo = Metabolite("apoferrichrome_HYP[c]", compartment="c")
        rel = Reaction("FECRM_release_HYP")
        rel.bounds = (0.0, BIG)
        rel.add_metabolites({fcc: -1.0, fe2c: 1.0, apo: 1.0})
        mc.add_reactions([rel])
        mc.add_boundary(apo, type="sink", reaction_id="SK_apoferrichrome_HYP", lb=0.0, ub=BIG)
        for medium in MEDIA:
            for o2 in (0.0, GUT_O2):
                g = solve(mc, medium, fe2=0.0, fe3=0.0, o2=o2, fecrm=GUT_FE)[0]
                out.append(dict(medium=medium, o2_cap=o2, ferrichrome_supply=GUT_FE, growth=g,
                                label="HYPOTHETICAL: reaction not in AGORA2; no enzyme or gene evidence"))
    save(pd.DataFrame(out), "ferrichrome_hypothetical_release.csv")


def m7_isochorismate(m):
    rows = []
    for x in m.metabolites:
        if re.match(r"(?i)(ichor|isochor)", x.id) or "isochorismate" in (x.name or "").lower():
            rows.append(dict(metabolite=x.id, name=x.name,
                             n_producers=len(producers_of(x)), n_consumers=len(consumers_of(x)),
                             producers="; ".join(r.id for r in producers_of(x)),
                             consumers="; ".join(r.id for r in consumers_of(x))))
    if not rows:
        rows.append(dict(metabolite="(none)", name="no isochorismate metabolite in the model",
                         n_producers=0, n_consumers=0, producers="", consumers=""))
    save(pd.DataFrame(rows), "ichort_deadend_check.csv")
    R["ichor_producers"] = sum(r["n_producers"] for r in rows)


def m7_siderophore_scan(m):
    keys = ["siderophore", "enterobactin", "enterochelin", "ferrichrome", "fecrm", "yersiniabactin",
            "salicylate", "dihydroxybenzo", "isochorismate", "aerobactin", "hydroxamate", "desferr"]
    rows = []
    for r in m.reactions:
        txt = (r.id + " " + (r.name or "")).lower()
        if any(k in txt for k in keys):
            rows.append(dict(type="reaction", id=r.id, name=r.name, detail=r.reaction,
                             subsystem=r.subsystem))
    for x in m.metabolites:
        txt = (x.id + " " + (x.name or "")).lower()
        if any(k in txt for k in keys):
            rows.append(dict(type="metabolite", id=x.id, name=x.name, detail=x.formula, subsystem=""))
    save(pd.DataFrame(rows, columns=["type", "id", "name", "detail", "subsystem"]),
         "model_siderophore_scan.csv")


def m7_fur_scan(m, wt):
    rows = []
    for medium in MEDIA:
        for x in SCAN:
            g = solve(m, medium, fe2=x, fe3=x, o2=GUT_O2)[0]
            rows.append(dict(medium=medium, fe_each=x, growth=g, pct_vs_gut_baseline=pct(g, wt[medium]),
                             regulation_modelled=False,
                             note="plain bound scan; Fur regulation is NOT represented in this model"))
    save(pd.DataFrame(rows), "fur_scan_unregulated.csv")


# =============================================================================
# Stage 9 (revised) - every number comes from the analysis above
# =============================================================================
def iron_limited_threshold_A(m):
    small = 0.005
    g_small = solve(m, "A", fe2=small, fe3=small)[0]
    g_plateau = solve(m, "A", fe2=1.0, fe3=1.0)[0]
    if not (finite(g_small) and finite(g_plateau)) or g_small <= 0:
        return float("nan"), float("nan")
    return g_plateau / (g_small / small), g_plateau


def stage9_text(m):
    wt = R["wt"]
    thr, plateau = iron_limited_threshold_A(m)
    gs = R.get("gene_summary", {})

    def genes_of(rid):
        infos = gs.get(rid)
        if infos is None:
            return "gene assignment not resolved"
        if not infos:
            return "NO GENE ASSIGNED"
        return "; ".join("%s (%s) %s" % (i["gene"], i["locus_tags"] or "locus tag n/a",
                                          i["product"] or "product n/a") for i in infos)

    ko_open = {rid: loss(solve(m, "open", edits={rid: (0.0, 0.0)})[0], wt["open"]) for rid in IRON6}
    ko_A = {rid: loss(solve(m, "A", edits={rid: (0.0, 0.0)})[0], wt["A"]) for rid in IRON6}
    regs = R.get("regulators") or []
    if regs:
        reg_txt = "; ".join("%s (%s) %s" % (r["patric_peg"], r["locus_tags"] or "locus tag n/a", r["product"])
                            for r in regs)
    else:
        reg_txt = "not resolved here (PATRIC_FEATURES not supplied or no hits)"

    L = []
    L.append("STAGE 9 - PROJECT SUMMARY (REVISED; generated from results/*.csv)")
    L.append("=" * 70)
    L.append("Model: AGORA2, L. plantarum WCFS1; SBML MD5 %s; COBRApy %s; solver %s; code commit %s"
             % (R.get("md5"), pkg("cobra"), m.solver.interface.__name__, CODE_COMMIT))
    L.append("All values are predictions of a constraint-based model under the stated bounds. They are")
    L.append("hypotheses about the model, not findings about the living organism.")
    L.append("")
    L.append("1. Pathway searches")
    L.append("Classical enterobactin (ent) and yersiniabactin (ybtS) pathways were not detected in the")
    L.append("searches performed (record: Table S-B1 - add database versions, thresholds and alignment")
    L.append("coverage). This does not exclude unannotated or non-classical iron-chelation systems.")
    L.append("Isochorismate producers in the model: %s. Consumers of fecrm[c] besides %s: %d; maximum"
             % (R.get("ichor_producers", "n/a"), TC, len(R.get("fecrm_consumers", []))))
    L.append("%s flux with ferrichrome supplied: %.6g." % (TC, R.get("fecrm_max_flux", float("nan"))))
    L.append("")
    L.append("2. Iron import in the model")
    L.append("Fe2+ import is the model reaction %s (ATP-coupled): genes = %s." % (T2, genes_of(T2)))
    L.append("%s: %s.  %s: %s." % (T3, genes_of(T3), TC, genes_of(TC)))
    L.append("Annotated Fur-family / metal-sensing regulators in the PATRIC annotation: %s." % reg_txt)
    L.append("None is shown here to regulate iron uptake; regulation is not modelled.")
    L.append("")
    L.append("3. What limits growth in the model")
    L.append("Open medium: wild-type growth %.4f; growth is set by the supply bounds on %s and %s."
             % (wt["open"], FE2_EX, FE3_EX))
    L.append("Medium A: wild-type growth %.4f; growth is set by the organic calibration cap (%.2f);"
             % (wt["A"], ORGANIC_CAP))
    L.append("it is iron-limited only below about %.4f per iron species (plateau %.4f)." % (thr, plateau))
    L.append("Deletions, open medium (% growth lost): " + ", ".join("%s %.1f" % (k, v) for k, v in ko_open.items()))
    L.append("Deletions, Medium A (% growth lost):    " + ", ".join("%s %.1f" % (k, v) for k, v in ko_A.items()))
    L.append("")
    L.append("4. Supply versus capacity")
    L.append("Doubling Fe2+ supply changes growth by %+.1f%%; setting the %s upper bound to the original script's 2x value (40; model default 1000) changes it by %+.1f%%."
             % (R.get("sup_pct", float("nan")), T2, R.get("cap_pct", float("nan"))))
    L.append("The +50% equals the ratio of the supply bounds (0.06 / 0.04). Changing a bound is not")
    L.append("overexpression, and no statement about transporter expression is made. The wild-type FE2abc flux (0.02) is far below")
    L.append("any bound tested, so the transporter bound does not limit growth here; capacity-limited cases are in M2 (arms E, F).")
    L.append("")
    L.append("5. Comparison with human data is not validation")
    L.append("The quoted clinical change, 20.1%% to 29.1%%, is +%.1f%% relative (9.0 percentage points)."
             % R.get("clinical_rel", float("nan")))
    L.append("The model endpoint (biomass flux of WCFS1) and the clinical endpoint (fractional iron")
    L.append("absorption in humans, strain 299v) differ; no agreement is claimed.")
    L.append("")
    L.append("6. Candidate follow-up (hypothesis only)")
    L.append("- Identify the gene(s) behind %s and confirm whether %s corresponds to FeoB (GTPase)." % (T3, T2))
    L.append("- Measure Fe2+/Fe3+ uptake and growth at defined iron supply in a defined medium.")
    L.append("- Test whether the annotated regulators control iron-uptake genes.")
    L.append("Any clinical question requires separate safety and regulatory work and is not proposed here.")
    L.append("")
    L.append("7. Limitations")
    L.append("1) Model predictions only; they need experimental testing.")
    L.append("2) Uptake bounds are fluxes; the concentration-to-flux conversion uses assumed X and T.")
    L.append("3) The organic cap of Medium A is a calibration, not a measurement.")
    L.append("4) Gene assignment is partial (e.g. %s has no gene; %s is ATP-coupled in the model)." % (T3, T2))
    L.append("5) Regulation is not modelled.")
    L.append("6) Host effects, microbial competition and strain differences (WCFS1 vs 299v) are absent.")
    (OUT / "Stage9_Project_Summary_REVISED.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("  wrote Stage9_Project_Summary_REVISED.txt")


# =============================================================================
# self-test: 12 checks (open-medium checks must PASS; Medium A checks WARN if the rebuilt
# medium differs from the one used for the reference numbers)
# =============================================================================
def selftest(m):
    wt = R["wt"]
    res = []

    def add(name, ok, soft, detail):
        status = "PASS" if ok else ("WARN" if soft else "FAIL")
        res.append(dict(check=name, status=status, detail=detail))
        print("  [%s] %s: %s" % (status, name, detail))

    def near(a, b, tol):
        return finite(a) and abs(a - b) <= tol

    ko = lambda medium, rid: -loss(solve(m, medium, edits={rid: (0.0, 0.0)})[0], wt[medium])
    add("1  model MD5 matches the registered file", R.get("md5_ok", False), False,
        "%s (expected %s)" % (R.get("md5"), MODEL_MD5))
    add("2  open medium wild-type growth = 0.9988", near(wt["open"], 0.9988, 5e-4), False, "%.4f" % wt["open"])
    add("3  Medium A wild-type growth = 0.5592", near(wt["A"], 0.5592, 5e-4), True,
        "%.4f (reference value from the earlier run; a mismatch means Medium A was rebuilt differently)" % wt["A"])
    v = ko("open", T2)
    add("4  open: FE2abc deletion = -100%", near(v, -100.0, 0.1), False, "%.1f%%" % v)
    v = ko("open", T3)
    add("5  open: FE3abc deletion = -50%", near(v, -50.0, 0.1), False, "%.1f%%" % v)
    v = ko("open", TC)
    add("6  open: FECRMabc deletion = 0%", near(v, 0.0, 0.1), False, "%.1f%%" % v)
    v = ko("A", T3)
    add("7  Medium A: FE3abc deletion = -10.7%", near(v, -10.7, 0.1), True, "%.1f%%" % v)
    v = pct(solve(m, "open", fe2=GUT_FE * 2)[0], wt["open"])
    add("8  open: Fe2+ supply x2 = +50%", near(v, 50.0, 0.1), False, "%+.1f%%" % v)
    v = pct(solve(m, "open", edits={T2: (None, 20.0 * 2)})[0], wt["open"])
    add("9  open: FE2abc ub set to 40 (original 2x) = 0%", near(v, 0.0, 0.1), False, "%+.1f%%" % v)
    want = [1.2485, 1.4982, 1.9976, 2.9964, 5.4934]
    got = [solve(m, "open", fe2=GUT_FE * k, edits={T2: (None, 20.0 * k)})[0] for k in (1.5, 2, 3, 5, 10)]
    add("10 open: original strain-1 growth values", all(near(a, b, 5e-4) for a, b in zip(got, want)), False,
        ", ".join("%.4f" % g for g in got))
    n, mx = len(R.get("fecrm_consumers", [1])), R.get("fecrm_max_flux", 1.0)
    add("11 fecrm[c] has no consumer and max FECRMabc = 0", n == 0 and near(mx, 0.0, 1e-9), False,
        "%d consumers, max flux %.6g" % (n, mx))
    conv = R.get("conv", GUT_FE / (CELL_DENSITY_X * TRANSIT_T))
    add("12 typed bound / converted bound = 60", near(GUT_FE / conv, 60.0, 0.5), False,
        "%.1f" % (GUT_FE / conv))
    df = pd.DataFrame(res)
    save(df, "selftest.csv")
    print("  RESULT: %d PASS, %d WARN, %d FAIL"
          % ((df.status == "PASS").sum(), (df.status == "WARN").sum(), (df.status == "FAIL").sum()))


# =============================================================================
# main
# =============================================================================
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if not MODEL_PATH.exists():
        sys.exit("ERROR: model file not found: %s\nSet IRON_MODEL to the full path of the SBML file."
                 % MODEL_PATH)
    R["md5"], R["sha256"] = md5_of(MODEL_PATH), sha256_of(MODEL_PATH)
    R["md5_ok"] = R["md5"] == MODEL_MD5
    print("Model file : %s" % MODEL_PATH)
    print("MD5        : %s  (%s)" % (R["md5"], "matches registered file" if R["md5_ok"] else "DIFFERS from registered file"))
    if not R["md5_ok"]:
        print("WARNING: this is not the model file the reported numbers were produced with.")

    m = cobra.io.read_sbml_model(str(MODEL_PATH))
    m.tolerance = TOL
    m.objective = "biomass524"
    print("Loaded     : %d reactions, %d metabolites, %d genes | solver %s | tolerance %g"
          % (len(m.reactions), len(m.metabolites), len(m.genes), m.solver.interface.__name__, m.tolerance))
    missing = [r for r in IRON6 + [O2_EX, "biomass524"] if r not in m.reactions]
    if missing:
        sys.exit("ERROR: reaction IDs not found in the model: %s" % missing)

    load_patric()
    MEDIUM_A.update(build_medium_A(m))
    n_in = sum(1 for v in MEDIUM_A.values() if v == "inorganic")
    n_org = sum(1 for v in MEDIUM_A.values() if v == "organic")
    print("Medium A   : %d inorganic + %d organic (cap %.2f) + glucose (cap %.1f)   "
          "[earlier run reported 15 / 43]" % (n_in, n_org, ORGANIC_CAP, GLUCOSE_CAP))

    wt = {md: solve(m, md)[0] for md in MEDIA}
    R["wt"] = wt
    print("Wild type  : open %.4f | Medium A %.4f" % (wt["open"], wt["A"]))
    if not all(finite(v) and v > 0 for v in wt.values()):
        sys.exit("ERROR: wild-type growth is zero or infeasible in one medium; check the model / Medium A.")

    safe("M1 defined medium", m1_defined_medium, m)
    conv = safe("M1 unit conversion", m1_unit_conversion) or GUT_FE / (CELL_DENSITY_X * TRANSIT_T)
    safe("M1 iron bound sweep", m1_iron_sweep, m, wt, conv)
    safe("M1 knockout vs oxygen", m1_knockout_vs_oxygen, m, conv)
    safe("M1 sensitivity (one at a time)", m1_sensitivity, m)
    safe("M1 organic calibration", m1_organic_calibration, m)
    safe("M2 capacity vs supply", m2_capacity_supply, m, wt)
    safe("M3 scenarios + FVA", m3_scenarios, m, wt)
    safe("M4 FVA by fraction + classes", m4_fva, m)
    safe("M4 2^4 factorial", m4_factorial, m, wt)
    safe("M4 combo reconciliation", m4_combos, m, wt)
    safe("M4 iron route combinations", m4_routes, m, wt)
    safe("M4 relax screen", m4_relax_screen, m, wt)
    safe("M4 stoichiometric ceilings", m4_max_uptake, m, wt)
    safe("M5 clinical values", m5_clinical, m)
    safe("M6 target identity", m6_target_identity, m, wt)
    safe("M6 regulator annotation", m6_regulators)
    safe("M7 ferrichrome feasibility", m7_ferrichrome, m, wt)
    safe("M7 isochorismate dead-end", m7_isochorismate, m)
    safe("M7 siderophore scan", m7_siderophore_scan, m)
    safe("M7 unregulated Fur scan", m7_fur_scan, m, wt)
    safe("S9 revised Stage 9 text", stage9_text, m)
    safe("SELF-TEST", selftest, m)
    safe("M8 run info", write_run_info, m)

    print("\nFinished. Outputs are in: %s" % OUT.resolve())
    if FAILED:
        print("STEPS THAT RAISED AN ERROR (traceback above): %s" % ", ".join(FAILED))
    else:
        print("All steps completed.")


if __name__ == "__main__":      # required on Windows
    main()