"""
NSS 75th (2017-18) vs 80th (2025) round - cancer hospitalisation harmonisation pipeline
=======================================================================================

Builds two analysis files from the MoSPI unit-level data:
  1. episodes.csv   - one row per hospitalisation episode (both rounds, harmonised)
  2. households.csv - one row per household with hospitalisation OOPE, catastrophic
                      health expenditure (CHE) flags and a cancer-household flag
plus qc_report.txt with counts, weighted totals and missing-value checks.

Variable names below were taken from the official data dictionaries:
  75th round: microdata.gov.in catalogue 152 (files R75250L01 ... L07)
  80th round: microdata.gov.in catalogue 290 (files hhscsL1 ... hhscsL7)

Anything marked  >>> SET BEFORE RUNNING <<<  could not be verified from the online
dictionary and MUST be filled from the schedule / instructions / code lists you
download. The script stops with a clear message if a required value is missing.

Usage
-----
    python nss_cancer_harmonise.py --raw NSS_cancer/raw --out NSS_cancer/clean
    python nss_cancer_harmonise.py --selftest        # runs on synthetic data only

No result produced by --selftest is real; it only checks that the code runs.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# =============================================================================
# CONFIGURATION
# =============================================================================

CONFIG = {
    # ---------------- 75th round (2017-18), catalogue 152 -------------------
    "r75": {
        # file stems as downloaded (extension is detected automatically)
        "files": {
            "hh_ident": "R75250L01",   # Block 0/1  identification + weights
            "hh_char": "R75250L02",    # Block 3    household characteristics
            "persons": "R75250L03",    # Block 4    demographic particulars
            "hosp": "R75250L05",       # Block 6    in-patient particulars
            "hosp_exp1": "R75250L06",  # Block 7    expenses items 1-14
            "hosp_exp2": "R75250L07",  # Block 7    items 15-20 (reimbursement, finance)
        },
        # household identifier columns (verified in dictionary)
        # Hamlet_Sub_block is needed: without it 113,823 households collapse to 88,813
        # keys (checked on the released CSVs); with it the key is unique and every
        # hospitalisation record matches a household.
        "hh_id": ["FSU", "Hamlet_Sub_block", "Second_stage_stratum", "Sample_hhld"],
        "episode_id": ["Srl_no_of_hospitalisation_case", "Srl_no_of_member_hospitalised"],
        # weights: final weight = MULT/100 if NSS == NSC else MULT/200 (dictionary note)
        "weight_cols": {"mult": "MULT", "nss": "NSS", "nsc": "NSC"},
        # design variables
        "sector": "Sector",                  # 1 rural, 2 urban
        "nss_region": "NSS_Region",          # state = first two digits (verify)
        "district": "District",
        "stratum": "Stratum",
        "sub_stratum": "Sub_stratum",
        # ailment
        "ailment": "Nature_of_ailment",
        "cancer_codes": ["13"],              # verified: 13 = CANCERS (known/suspected)
        "childbirth_codes": ["87", "88", "89"],  # verified dummy codes for childbirth
        "comparison_codes": None,            # >>> SET BEFORE RUNNING <<< list of NCD codes
        # expenditure (verified names)
        "med_exp": "Medical_expenditure_totalitem_Rs",
        "total_exp": "Expenditure_Total_items_Rs",
        "reimbursed": "Total_amount_reimbursed_by_medic",
        "finance_source": "Major_source_of_finance",
        "income_loss": "Loss_of_household_income_due_to_",
        "age": "Age",
        # household characteristics (verified names)
        "hh_size": "Household_size",
        "social_group": "Social_group",
        "religion": "Religion",
        "monthly_cons": "Household_usual_consumer_expendi",
        # >>> SET BEFORE RUNNING <<< (names not visible in the online summary)
        # 1 public, 2 charitable/trust/NGO, 3 private (same codes as the 2025 schedule)
        "facility_type": "Type_of_medical_institution",
        "insurance_person": None,            # person-level coverage variable, Level 3
    },
    # ---------------- 80th round (2025), catalogue 290 ----------------------
    "r80": {
        "files": {
            "hh": "hhscsL1",      # household (consumption, weights)
            "persons": "hhscsL2", # persons (insurance coverage b3c17)
            "hosp": "hhscsL4",    # hospitalisation particulars + expenses
        },
        # household identifier: all of these that exist are used (verified names)
        # suno is blank for 854 households in hhscsL1 but filled in hhscsL4, so it is
        # left out; fsu+sd+sss+hhd is unique in hhscsL1 and matches 100% of L2 and L4
        # (checked on the released CSVs).
        "hh_id": ["fsu", "sd", "sss", "hhd"],
        "episode_id": ["b6i1", "b6i2"],
        "weight_cols": {"mult": "mult"},
        # mult/100 sums to 294.8 million households over hhscsL1 (2017-18 round: 262.1
        # million), consistent with India's household count. Confirm in the estimation note.
        "weight_divisor": 100,
        "sector": "sec",
        "state": "st",
        "district": "dist",
        "stratum": "strm",
        "sub_stratum": "sstrm",
        "ailment": "b6i5",
        # Data evidence (not the code list): code 13 has 3,283 episodes with median age 54
        # (2017-18 code 13: median 52), and 87/88/89 have shares like 2017-18. But the 2025
        # list adds codes 61 and 62 and several shares moved, so confirm from the code list.
        # Confirmed from the 2025 Schedule 25.0 (catalogue 290, download 4904), Block 6 item 5:
        # 13 = cancers (known/suspected) or growing painless lump; 87/88/89 = childbirth.
        "cancer_codes": ["13"],
        "childbirth_codes": ["87", "88", "89"],
        "comparison_codes": None, # >>> SET BEFORE RUNNING <<<
        "med_exp": "b7i12",
        "total_exp": "b7i15",
        "reimbursed": "b7i16",
        "finance_source": "b7i17",
        "income_loss": "b7i20",
        "age": "b6i3",
        "facility_type": "b6i7",
        "ward_type": "b6i9",
        "stay_days": "b6i12",
        "hh_size": "hhsz",
        "social_group": "b5i3",
        "religion": "b5i2",
        "monthly_cons": "umce",
        "insurance_person": "b3c17",
    },
    # ---------------- shared settings ---------------------------------------
    # CPI (Combined, general index) averages for each survey period.
    # >>> SET BEFORE RUNNING <<< from the official MoSPI CPI series.
    "cpi": {"r75": None, "r80": None},
    # source-of-finance codes meaning borrowing (2) / sale of physical assets (3).
    # Confirmed: 2025 schedule Block 7 item 17; 2017-18 data dictionary variable V690
    # (its published counts 80,020 / 7,850 / 271 / 2,505 match the CSV exactly).
    "distress_codes": {"r75": ["2", "3"], "r80": ["2", "3"]},
    "che_thresholds": [0.10, 0.25],
}


# =============================================================================
# HELPERS
# =============================================================================

class ConfigError(RuntimeError):
    pass


def require(value, name: str):
    if value is None:
        raise ConfigError(
            f"Configuration value '{name}' is not set. Fill it from the downloaded "
            f"schedule/instructions before running (see CONFIG in this script)."
        )
    return value


def find_file(folder: Path, stem: str) -> Path:
    for ext in (".csv", ".dta", ".sav", ".parquet", ".txt"):
        p = folder / f"{stem}{ext}"
        if p.exists():
            return p
    # released file names wrap the stem, e.g. Block_6_Level_5_R75250L05.csv
    matches = sorted(p for p in folder.rglob(f"*{stem}*") if p.is_file())
    if len(matches) > 1:
        raise FileNotFoundError(f"Several files match '{stem}' in {folder}: {[m.name for m in matches]}")
    if matches:
        return matches[0]
    raise FileNotFoundError(f"No file containing '{stem}' in {folder}")


def read_any(path: Path, layout: Path | None = None) -> pd.DataFrame:
    """Read csv / dta / sav / parquet; fixed-width .txt needs a layout csv
    with columns name,start,end (1-based, inclusive) from the data dictionary."""
    suf = path.suffix.lower()
    if suf == ".csv":
        return pd.read_csv(path, dtype=str, low_memory=False)
    if suf == ".dta":
        return pd.read_stata(path, convert_categoricals=False).astype(str)
    if suf == ".sav":
        import pyreadstat  # pip install pyreadstat
        df, _ = pyreadstat.read_sav(str(path), apply_value_formats=False)
        return df.astype(str)
    if suf == ".parquet":
        return pd.read_parquet(path).astype(str)
    if suf == ".txt":
        if layout is None or not layout.exists():
            raise FileNotFoundError(
                f"{path.name} is fixed-width. Save a layout file {path.stem}_layout.csv "
                f"(name,start,end) from the data dictionary next to it."
            )
        lay = pd.read_csv(layout)
        colspecs = [(int(s) - 1, int(e)) for s, e in zip(lay["start"], lay["end"])]
        return pd.read_fwf(path, colspecs=colspecs, names=list(lay["name"]), dtype=str)
    raise ValueError(f"Unsupported file type: {path}")


def load(folder: Path, stem: str) -> pd.DataFrame:
    p = find_file(folder, stem)
    df = read_any(p, folder / f"{stem}_layout.csv")
    df.columns = [c.strip() for c in df.columns]
    # strip text columns; works for pandas 2 (object dtype) and pandas 3 (str dtype)
    return df.apply(lambda s: s.str.strip() if pd.api.types.is_string_dtype(s) else s)


def num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s.replace({"": np.nan, "nan": np.nan, "None": np.nan}), errors="coerce")


def code(s: pd.Series, width: int = 2) -> pd.Series:
    """Normalise categorical codes to zero-padded strings ('13', '05'); a missing value
    becomes the text 'nan' in every pandas version (pandas 3 keeps NaN after astype(str))."""
    out = s.astype(object).where(s.notna(), "nan").astype(str).str.replace(r"\.0$", "", regex=True).str.strip()
    out = pd.Series(out.to_numpy(dtype=object), index=s.index)
    return out.where(~out.str.fullmatch(r"\d+"), out.str.zfill(width))


def make_key(df: pd.DataFrame, cols: list[str]) -> pd.Series:
    """Strict: every id column must exist, so keys match across all files."""
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise KeyError(f"id columns {missing} missing - keys would not match across files")
    return df[cols].astype(str).apply(lambda s: s.str.replace(r"\.0$", "", regex=True)).agg("|".join, axis=1)


def check_cols(df: pd.DataFrame, cols: list[str], where: str):
    missing = [c for c in cols if c and c not in df.columns]
    if missing:
        raise KeyError(f"{where}: columns not found {missing}. Check names against the dictionary.")


# =============================================================================
# ROUND-SPECIFIC BUILDERS
# =============================================================================

def build_r75(raw: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    c = CONFIG["r75"]
    f = c["files"]
    ident = load(raw, f["hh_ident"])
    char = load(raw, f["hh_char"])
    hosp = load(raw, f["hosp"])
    e1 = load(raw, f["hosp_exp1"])
    e2 = load(raw, f["hosp_exp2"])

    for d in (ident, char, hosp, e1, e2):
        d["hh_key"] = make_key(d, c["hh_id"])
    for d in (hosp, e1, e2):
        d["ep_key"] = d["hh_key"] + "#" + make_key(d, c["episode_id"])

    # weights (verified rule): MULT/100 if NSS == NSC else MULT/200
    w = c["weight_cols"]
    check_cols(ident, [w["mult"], w["nss"], w["nsc"]], "r75 weights")
    mult, nss_, nsc_ = num(ident[w["mult"]]), num(ident[w["nss"]]), num(ident[w["nsc"]])
    ident["weight"] = np.where(nss_ == nsc_, mult / 100.0, mult / 200.0)

    region = code(ident[c["nss_region"]], 3)
    ident["state"] = region.str[:2]  # verify against the NSS state code list
    hh = ident[["hh_key", "weight", "state", c["sector"], c["district"],
                c["stratum"], c["sub_stratum"], "FSU"]].rename(columns={
        c["sector"]: "sector", c["district"]: "district",
        c["stratum"]: "stratum", c["sub_stratum"]: "sub_stratum", "FSU": "psu"})
    hh = hh.drop_duplicates("hh_key")
    ch = char[["hh_key", c["hh_size"], c["social_group"], c["religion"], c["monthly_cons"]]].rename(
        columns={c["hh_size"]: "hh_size", c["social_group"]: "social_group",
                 c["religion"]: "religion", c["monthly_cons"]: "monthly_cons"})
    hh = hh.merge(ch.drop_duplicates("hh_key"), on="hh_key", how="left")

    keep_h = ["ep_key", "hh_key", c["ailment"], c["age"]] + ([c["facility_type"]] if c["facility_type"] else [])
    ep = hosp[keep_h].rename(columns={c["ailment"]: "ailment", c["age"]: "age"})
    if c["facility_type"]:
        ep = ep.rename(columns={c["facility_type"]: "facility_type"})
    ep = ep.merge(e1[["ep_key", c["med_exp"], c["total_exp"]]], on="ep_key", how="left")
    ep = ep.merge(e2[["ep_key", c["reimbursed"], c["finance_source"], c["income_loss"]]],
                  on="ep_key", how="left")
    ep = ep.rename(columns={c["med_exp"]: "med_exp", c["total_exp"]: "total_exp",
                            c["reimbursed"]: "reimbursed", c["finance_source"]: "finance_source",
                            c["income_loss"]: "income_loss"})
    if len(ep) != len(hosp):
        raise ValueError(f"r75 episode merge changed row count {len(hosp)} -> {len(ep)}; check keys")
    if len(hh) != len(ident):
        raise ValueError(f"r75 household key not unique: {len(ident)} rows -> {len(hh)} keys")
    ep["round"] = "r75"
    persons = load(raw, f["persons"]) if c["insurance_person"] else None
    return ep, hh, persons


def build_r80(raw: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    c = CONFIG["r80"]
    f = c["files"]
    hhf = load(raw, f["hh"])
    hosp = load(raw, f["hosp"])
    persons = load(raw, f["persons"])
    for d in (hhf, hosp, persons):
        d["hh_key"] = make_key(d, c["hh_id"])
    hosp["ep_key"] = hosp["hh_key"] + "#" + make_key(hosp, c["episode_id"])

    divisor = require(c["weight_divisor"], "r80.weight_divisor")
    hhf["weight"] = num(hhf[c["weight_cols"]["mult"]]) / float(divisor)
    cols = {c["sector"]: "sector", c["state"]: "state", c["district"]: "district",
            c["stratum"]: "stratum", c["sub_stratum"]: "sub_stratum", "fsu": "psu",
            c["hh_size"]: "hh_size", c["social_group"]: "social_group",
            c["religion"]: "religion", c["monthly_cons"]: "monthly_cons"}
    check_cols(hhf, list(cols), "r80 household file")
    hh = hhf[["hh_key", "weight"] + list(cols)].rename(columns=cols).drop_duplicates("hh_key")
    hh["state"] = code(hh["state"], 2)

    ecols = {c["ailment"]: "ailment", c["age"]: "age", c["facility_type"]: "facility_type",
             c["ward_type"]: "ward_type", c["stay_days"]: "stay_days",
             c["med_exp"]: "med_exp", c["total_exp"]: "total_exp",
             c["reimbursed"]: "reimbursed", c["finance_source"]: "finance_source",
             c["income_loss"]: "income_loss"}
    check_cols(hosp, list(ecols), "r80 hospitalisation file")
    ep = hosp[["ep_key", "hh_key"] + list(ecols)].rename(columns=ecols)
    ep["round"] = "r80"
    return ep, hh, persons


# =============================================================================
# HARMONISATION AND OUTCOMES
# =============================================================================

def classify(ep: pd.DataFrame, rnd: str) -> pd.DataFrame:
    c = CONFIG[rnd]
    ep = ep.copy()
    ep["ailment"] = code(ep["ailment"], 2)
    cancer = [str(x).zfill(2) for x in require(c["cancer_codes"], f"{rnd}.cancer_codes")]
    birth = [str(x).zfill(2) for x in require(c["childbirth_codes"], f"{rnd}.childbirth_codes")]
    ep["is_childbirth"] = ep["ailment"].isin(birth)
    ep["is_cancer"] = ep["ailment"].isin(cancer)
    comp = c["comparison_codes"]
    ep["is_comparison"] = ep["ailment"].isin([str(x).zfill(2) for x in comp]) if comp else False
    return ep


def money(ep: pd.DataFrame, rnd: str) -> pd.DataFrame:
    ep = ep.copy()
    for col in ("med_exp", "total_exp", "reimbursed", "income_loss", "age"):
        ep[col] = num(ep[col])
    ep["reimbursed"] = ep["reimbursed"].fillna(0)
    # NSS CSVs leave zero amounts blank. In the 2017-18 release 7,531 episodes have a blank
    # medical total but most have a total-expenditure entry; treat those as zero medical
    # spending and flag them so a sensitivity analysis can drop them.
    blank = ep["med_exp"].isna() & ep["total_exp"].notna()
    ep["flag_med_blank_set0"] = blank
    ep.loc[blank, "med_exp"] = 0.0
    raw_oope = ep["med_exp"] - ep["reimbursed"]
    ep["flag_reimb_gt_exp"] = raw_oope < 0
    ep["oope_nominal"] = raw_oope.clip(lower=0)
    cpi = CONFIG["cpi"]
    r75, r80 = cpi["r75"], cpi["r80"]
    if r75 is None or r80 is None:
        ep["oope_real2025"] = np.nan
        ep["total_exp_real2025"] = np.nan
    else:
        factor = (r80 / r75) if rnd == "r75" else 1.0
        ep["oope_real2025"] = ep["oope_nominal"] * factor
        ep["total_exp_real2025"] = ep["total_exp"] * factor
    dcodes = CONFIG["distress_codes"][rnd]
    ep["distress_financing"] = (code(ep["finance_source"], 1).isin([str(x) for x in dcodes])
                                if dcodes else np.nan)
    return ep


def household_outcomes(ep: pd.DataFrame, hh: pd.DataFrame) -> pd.DataFrame:
    """CHE uses ALL hospitalisation OOPE of the household (excluding childbirth),
    over annual consumption (usual monthly consumer expenditure x 12)."""
    e = ep[~ep["is_childbirth"]]
    agg = e.groupby("hh_key").agg(
        hh_oope_nominal=("oope_nominal", "sum"),
        hh_oope_real2025=("oope_real2025", "sum"),
        n_hosp=("ep_key", "count"),
        cancer_household=("is_cancer", "max"),
    ).reset_index()
    out = hh.merge(agg, on="hh_key", how="inner")
    out["annual_cons"] = num(out["monthly_cons"]) * 12
    share = out["hh_oope_nominal"] / out["annual_cons"].replace(0, np.nan)
    for t in CONFIG["che_thresholds"]:
        out[f"che_{int(t * 100)}"] = (share > t).astype(float).where(share.notna())
    out["oope_share_cons"] = share
    return out


def state_coverage(persons: pd.DataFrame | None, hh: pd.DataFrame, rnd: str) -> pd.DataFrame | None:
    """Weighted share of persons covered by any health-financing scheme, by state.
    The code meaning 'government-funded scheme' must be confirmed per round."""
    var = CONFIG[rnd]["insurance_person"]
    if persons is None or var is None or var not in persons.columns:
        return None
    p = persons[["hh_key", var]].merge(hh[["hh_key", "weight", "state"]], on="hh_key", how="inner")
    p["covered_raw_code"] = code(p[var], 1)
    tab = (p.groupby(["state", "covered_raw_code"])["weight"].sum()
             .groupby(level=0).transform(lambda s: s / s.sum())
             .rename("weighted_share").reset_index())
    tab["round"] = rnd
    return tab


# =============================================================================
# QC REPORT
# =============================================================================

def qc(ep: pd.DataFrame, hhout: pd.DataFrame, hh_all: dict) -> str:
    lines = ["QC REPORT - NSS 75th vs 80th round cancer harmonisation", "=" * 60]
    for rnd in ("r75", "r80"):
        e = ep[ep["round"] == rnd]
        h = hh_all[rnd]
        lines.append(f"\n[{rnd}] households in household file: {len(h):,}")
        lines.append(f"[{rnd}] weighted households (check vs official estimate): {h['weight'].sum():,.0f}")
        lines.append(f"[{rnd}] hospitalisation episodes: {len(e):,}")
        lines.append(f"[{rnd}] childbirth episodes excluded: {int(e['is_childbirth'].sum()):,}")
        lines.append(f"[{rnd}] cancer episodes (unweighted): {int(e['is_cancer'].sum()):,}")
        lines.append(f"[{rnd}] comparison episodes (unweighted): {int(e['is_comparison'].sum()):,}")
        lines.append(f"[{rnd}] episodes with reimbursement > expenditure (OOPE set to 0): "
                     f"{int(e['flag_reimb_gt_exp'].sum()):,}")
        miss = e[["med_exp", "reimbursed", "ailment"]].isna().mean().round(4).to_dict()
        lines.append(f"[{rnd}] missing share: {miss}")
        unmatched = (~e['hh_key'].isin(h['hh_key'])).sum()
        lines.append(f"[{rnd}] episodes with no household match: {int(unmatched):,}")
        top = e["ailment"].value_counts().head(10).to_dict()
        lines.append(f"[{rnd}] ten most common ailment codes (use to confirm code lists): {top}")
    if CONFIG["cpi"]["r75"] is None:
        lines.append("\nNOTE: CPI not set - real 2025 rupee columns are empty.")
    if CONFIG["distress_codes"]["r75"] is None:
        lines.append("NOTE: distress-financing codes not set - that column is empty.")
    return "\n".join(lines)


# =============================================================================
# MAIN
# =============================================================================

def run(raw_root: Path, out: Path):
    out.mkdir(parents=True, exist_ok=True)
    ep75, hh75, p75 = build_r75(raw_root / "r75")
    ep80, hh80, p80 = build_r80(raw_root / "r80")
    ep75 = money(classify(ep75, "r75"), "r75")
    ep80 = money(classify(ep80, "r80"), "r80")
    ep = pd.concat([ep75, ep80], ignore_index=True)
    hh75["round"], hh80["round"] = "r75", "r80"
    hhout = pd.concat([household_outcomes(ep75, hh75), household_outcomes(ep80, hh80)],
                      ignore_index=True)
    ep = ep.merge(pd.concat([hh75, hh80])[["hh_key", "round", "weight", "state", "sector",
                                            "stratum", "psu"]],
                  on=["hh_key", "round"], how="left")
    ep.to_csv(out / "episodes.csv", index=False)
    hhout.to_csv(out / "households.csv", index=False)
    cov = [t for t in (state_coverage(p75, hh75, "r75"), state_coverage(p80, hh80, "r80")) if t is not None]
    if cov:
        pd.concat(cov).to_csv(out / "state_coverage_raw_codes.csv", index=False)
    report = qc(ep, hhout, {"r75": hh75, "r80": hh80})
    (out / "qc_report.txt").write_text(report, encoding="utf-8")
    print(report)
    print(f"\nWrote: {out/'episodes.csv'}, {out/'households.csv'}, {out/'qc_report.txt'}")


# =============================================================================
# SELF-TEST ON SYNTHETIC DATA (checks the code runs; numbers are NOT real)
# =============================================================================

def _selftest():
    import tempfile
    rng = np.random.default_rng(1)
    tmp = Path(tempfile.mkdtemp())
    (tmp / "raw" / "r75").mkdir(parents=True)
    (tmp / "raw" / "r80").mkdir(parents=True)
    n_hh = 200

    # ---- synthetic 75th ----
    ids = pd.DataFrame({"FSU": rng.integers(10000, 10050, n_hh).astype(str),
                        "Hamlet_Sub_block": "1",
                        "Second_stage_stratum": "1",
                        "Sample_hhld": np.arange(n_hh).astype(str)})
    l01 = ids.assign(MULT=rng.integers(100, 900000, n_hh), NSS="1",
                     NSC=rng.choice(["1", "2"], n_hh), Sector=rng.choice(["1", "2"], n_hh),
                     NSS_Region=rng.choice(["191", "292", "331"], n_hh), District="01",
                     Stratum="1", Sub_stratum="1")
    l02 = ids.assign(Household_size=rng.integers(1, 8, n_hh), Social_group="9", Religion="1",
                     Household_usual_consumer_expendi=rng.integers(3000, 40000, n_hh))
    l03 = ids.assign(Person="1")
    hsel = rng.choice(n_hh, 120)
    epi = ids.iloc[hsel].reset_index(drop=True).assign(
        Srl_no_of_hospitalisation_case="01", Srl_no_of_member_hospitalised="1",
        Age=rng.integers(1, 90, 120), Nature_of_ailment=rng.choice(["13", "21", "88", "5"], 120))
    epi["Srl_no_of_hospitalisation_case"] = (epi.groupby("Sample_hhld").cumcount() + 1).astype(str).str.zfill(2)
    l05 = epi.assign(Type_of_medical_institution=rng.choice(["1", "2", "3"], 120))
    l06 = epi.assign(Medical_expenditure_totalitem_Rs=rng.integers(0, 200000, 120),
                     Expenditure_Total_items_Rs=rng.integers(0, 220000, 120))
    l07 = epi.assign(Total_amount_reimbursed_by_medic=rng.integers(0, 20000, 120),
                     Major_source_of_finance=rng.choice(["1", "2", "3"], 120),
                     Loss_of_household_income_due_to_=rng.integers(0, 5000, 120))
    for name, d in {"R75250L01": l01, "R75250L02": l02, "R75250L03": l03, "R75250L05": l05,
                    "R75250L06": l06, "R75250L07": l07}.items():
        d.to_csv(tmp / "raw" / "r75" / f"{name}.csv", index=False)

    # ---- synthetic 80th ----
    ids8 = pd.DataFrame({"fsu": rng.integers(20000, 20050, n_hh).astype(str), "suno": "1",
                         "sd": "1", "sss": "1", "hhd": np.arange(n_hh).astype(str)})
    l1 = ids8.assign(mult=rng.integers(100, 900000, n_hh), sec=rng.choice(["1", "2"], n_hh),
                     st=rng.choice(["19", "29", "33"], n_hh), dist="01", strm="1", sstrm="1",
                     hhsz=rng.integers(1, 8, n_hh), b5i3="9", b5i2="1",
                     umce=rng.integers(3000, 60000, n_hh))
    l2 = ids8.assign(b3c17=rng.choice(["1", "2"], n_hh))
    hs8 = rng.choice(n_hh, 150)
    l4 = ids8.iloc[hs8].reset_index(drop=True).assign(
        b6i2="1", b6i3=rng.integers(1, 90, 150), b6i5=rng.choice(["13", "21", "88", "5"], 150),
        b6i7=rng.choice(["1", "2", "3"], 150), b6i9="1", b6i12=rng.integers(1, 20, 150),
        b7i12=rng.integers(0, 250000, 150), b7i15=rng.integers(0, 260000, 150),
        b7i16=rng.integers(0, 30000, 150), b7i17=rng.choice(["1", "2", "3"], 150),
        b7i20=rng.integers(0, 5000, 150))
    l4["b6i1"] = (l4.groupby("hhd").cumcount() + 1).astype(str).str.zfill(2)
    for name, d in {"hhscsL1": l1, "hhscsL2": l2, "hhscsL4": l4}.items():
        d.to_csv(tmp / "raw" / "r80" / f"{name}.csv", index=False)

    # fill required config with TEST values only
    CONFIG["r75"]["comparison_codes"] = ["21"]
    CONFIG["r75"]["insurance_person"] = None
    CONFIG["r80"].update(weight_divisor=100, cancer_codes=["13"], childbirth_codes=["88"],
                         comparison_codes=["21"])
    CONFIG["cpi"] = {"r75": 100.0, "r80": 140.0}
    CONFIG["distress_codes"] = {"r75": ["2", "3"], "r80": ["2", "3"]}
    run(tmp / "raw", tmp / "clean")
    eps = pd.read_csv(tmp / "clean" / "episodes.csv")
    hhs = pd.read_csv(tmp / "clean" / "households.csv")
    assert set(eps["round"]) == {"r75", "r80"}, "both rounds should be present"
    assert (eps["oope_nominal"] >= 0).all(), "OOPE must be non-negative"
    assert eps["weight"].notna().all(), "every episode needs a weight"
    assert hhs["che_10"].dropna().isin([0, 1]).all(), "CHE flag must be 0/1"
    print("\nSELF-TEST PASSED (synthetic data only - no real results).")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", type=Path, help="folder containing r75/ and r80/ subfolders")
    ap.add_argument("--out", type=Path, default=Path("clean"))
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    try:
        if a.selftest:
            _selftest()
        elif a.raw:
            run(a.raw, a.out)
        else:
            ap.print_help()
    except ConfigError as err:
        sys.exit(f"CONFIG ERROR: {err}")
