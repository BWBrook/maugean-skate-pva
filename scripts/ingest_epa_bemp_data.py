#!/usr/bin/env python3
"""
Reproducible ingestion, quality screening, site-zone mapping, and monthly/seasonal
aggregation of public EPA Tasmania and BEMP Macquarie Harbour DO & water temperature
workbooks (Phase 3B.1).

Outputs (committed compact derived public CSVs):
  - data/epa-bemp-site-mapping.csv
  - data/historical-do-monthly.csv
  - data/historical-temp-monthly.csv
  - data/historical-forcing-2005-2025.csv (updated with empirical DO/temp & Ross 2026 MHOP timeline)

Raw source workbooks reside exclusively in gitignored data-raw/epa/.
"""

from __future__ import annotations

import math
import re
import zipfile
from pathlib import Path
import numpy as np
import openpyxl
import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data-raw" / "epa"
DATA_DIR = ROOT / "data"

BEMP_DO_XLSX = RAW_DIR / "REMI_EPA_BEMP_Macquarie_Harbour_Dissolved_Oxygen_122025_Protected.xlsx"
EPA_DO_XLSX = RAW_DIR / "REMI_EPA_Macquarie_Harbour_Dissolved_Oxygen_150426.xlsx"
TEMP_XLSX = RAW_DIR / "20260116_BEMP_EPA_Water_Temp_IMAS_request.xlsx"
LOGGER_ZIP = RAW_DIR / "Request_for_Information.zip"
FORCING_CSV = DATA_DIR / "historical-forcing-2005-2025.csv"


def assign_depth_stratum(depth: pd.Series) -> pd.Series:
    return pd.Series(
        np.where(depth <= 5.0, "0-5m", np.where(depth <= 15.0, "5-15m", ">15m")),
        index=depth.index,
    )


def assign_zone_from_coords(lat: float, site_code: str) -> tuple[str, str]:
    """Assign Macquarie Harbour skate zone from verified latitude & official station description."""
    if pd.isna(lat):
        return ("MH_Pre2002_Unlocated", "Unlocated historical MLRRDP station (1993-2001 only); Harbour_All only")
    if lat > -42.240:
        return ("MH_SwanBasin", f"Latitude {lat:.4f} N of -42.240 (Swan Basin / King R / northern channel)")
    if lat >= -42.325:
        return ("MH_TableHead", f"Latitude {lat:.4f} between -42.325 and -42.240 (Central Harbour / Table Head / Pet 3 / Leases)")
    return ("MH_WHA", f"Latitude {lat:.4f} S of -42.325 (World Heritage Area / Gordon R boundary)")


def benson_krause_do_sat_mgl(temp_c: float | np.ndarray, salinity_psu: float | np.ndarray) -> np.ndarray:
    """Benson & Krause (1984) / USGS dissolved oxygen saturation (mg/L at 1 atm)."""
    t_k = np.asarray(temp_c, dtype=float) + 273.15
    s = np.asarray(salinity_psu, dtype=float)
    ln_c_star = (
        -139.34411
        + 1.575701e5 / t_k
        - 6.642308e7 / (t_k ** 2)
        + 1.243800e10 / (t_k ** 3)
        - 8.621949e11 / (t_k ** 4)
        - s * (0.017674 - 10.754 / t_k + 2140.7 / (t_k ** 2))
    )
    return np.exp(ln_c_star)


def water_year_season(year: int, month: int) -> tuple[int, str, str]:
    """
    Match PVA calendar convention (1 Nov start):
      Nov-Dec(Y-1) + Jan-Apr(Y) -> (water_year=Y, season='warm')
      May-Oct(Y)                -> (water_year=Y, season='cool')
    """
    if month >= 11:
        return (year + 1, "warm", f"{year}-11-01")
    if month <= 4:
        return (year, "warm", f"{year - 1}-11-01")
    return (year, "cool", f"{year}-05-01")


def load_bemp_do() -> tuple[pd.DataFrame, dict]:
    df = pd.read_excel(BEMP_DO_XLSX, sheet_name="Oct2011_Dec2025")
    n_raw = len(df)
    df["Date_Time"] = pd.to_datetime(df["Date_Time"], errors="coerce")
    df["Depth"] = pd.to_numeric(df["Depth"], errors="coerce")
    df["Value"] = pd.to_numeric(df["Value"], errors="coerce")
    df = df.dropna(subset=["Location", "Date_Time", "Depth", "Value"]).copy()
    n_non_null = len(df)
    mask_valid = (df["Depth"] >= 0.0) & (df["Depth"] <= 60.0) & (df["Value"] >= 0.0) & (df["Value"] <= 20.0)
    df = df[mask_valid].copy()
    n_range = len(df)
    df = df.drop_duplicates(subset=["Location", "Date_Time", "Depth", "Value"]).copy()
    n_dedup = len(df)
    df["date"] = df["Date_Time"].dt.normalize()
    df["year"] = df["Date_Time"].dt.year
    df["month"] = df["Date_Time"].dt.month
    df["depth_stratum"] = assign_depth_stratum(df["Depth"])
    df = df.rename(columns={"Location": "site_code", "Site_Name": "site_name", "Latitude": "lat", "Longitude": "lon", "Depth": "depth_m", "Value": "do_mgl"})
    qc = {"raw": n_raw, "non_null": n_non_null, "in_range": n_range, "dedup": n_dedup, "dropped": n_raw - n_dedup}
    return df, qc


def load_epa_do(coord_lookup: dict[str, tuple[float, float]]) -> tuple[pd.DataFrame, dict]:
    wb = openpyxl.load_workbook(EPA_DO_XLSX, read_only=True, data_only=True)
    recs = []
    title_map = {}
    for s in wb.sheetnames:
        ws = wb[s]
        it = ws.iter_rows(values_only=True)
        row0 = next(it)
        title_map[s] = str(row0[1] or s).strip()
        next(it)
        next(it)
        for r in it:
            if r[0] is None:
                continue
            recs.append((s, r[0], r[3], r[7], r[9]))
    wb.close()

    df = pd.DataFrame(recs, columns=["site_code", "Date_Time", "depth_m", "do_mgl", "do_pct"])
    n_raw = len(df)
    df["Date_Time"] = pd.to_datetime(df["Date_Time"], errors="coerce")
    df["depth_m"] = pd.to_numeric(df["depth_m"], errors="coerce")
    df["do_mgl"] = pd.to_numeric(df["do_mgl"], errors="coerce")
    df["do_pct"] = pd.to_numeric(df["do_pct"], errors="coerce")
    df = df.dropna(subset=["Date_Time", "depth_m"]).copy()
    df = df[df["do_mgl"].notna() | df["do_pct"].notna()].copy()
    n_non_null = len(df)

    # Set out-of-range DO values cleanly to NaN then drop rows missing both
    df = df[(df["depth_m"] >= 0.0) & (df["depth_m"] <= 60.0)].copy()
    df.loc[(df["do_mgl"] < 0.0) | (df["do_mgl"] > 20.0), "do_mgl"] = np.nan
    df.loc[(df["do_pct"] < 0.0) | (df["do_pct"] > 160.0), "do_pct"] = np.nan
    df = df[df["do_mgl"].notna() | df["do_pct"].notna()].copy()
    n_range = len(df)

    df = df.drop_duplicates(subset=["site_code", "Date_Time", "depth_m", "do_mgl", "do_pct"]).copy()
    n_dedup = len(df)
    df["site_name"] = df["site_code"].map(title_map)
    df["lat"] = df["site_code"].map(lambda c: coord_lookup.get(c, (np.nan, np.nan))[0])
    df["lon"] = df["site_code"].map(lambda c: coord_lookup.get(c, (np.nan, np.nan))[1])
    df["date"] = df["Date_Time"].dt.normalize()
    df["year"] = df["Date_Time"].dt.year
    df["month"] = df["Date_Time"].dt.month
    df["depth_stratum"] = assign_depth_stratum(df["depth_m"])
    qc = {"raw": n_raw, "non_null": n_non_null, "in_range": n_range, "dedup": n_dedup, "dropped": n_raw - n_dedup}
    return df, qc


def load_temp_data() -> tuple[pd.DataFrame, dict, dict[str, tuple[float, float]]]:
    b_t = pd.read_excel(TEMP_XLSX, sheet_name="BEMP-MH")
    e_t = pd.read_excel(TEMP_XLSX, sheet_name="EPA-MH")
    b_t["dataset"] = "BEMP"
    e_t["dataset"] = "EPA"
    df = pd.concat([b_t, e_t], ignore_index=True)
    n_raw = len(df)

    temp_col = "Water Temperature " if "Water Temperature " in df.columns else "Water Temperature"
    df["Date_Time"] = pd.to_datetime(df["Date_Time"], errors="coerce")
    df["Depth"] = pd.to_numeric(df["Depth"], errors="coerce")
    df["temp_c"] = pd.to_numeric(df[temp_col], errors="coerce")
    df = df.dropna(subset=["Site", "Date_Time", "Depth", "temp_c"]).copy()
    n_non_null = len(df)

    df = df[(df["Depth"] >= 0.0) & (df["Depth"] <= 60.0) & (df["temp_c"] >= 4.0) & (df["temp_c"] <= 30.0)].copy()
    n_range = len(df)
    df = df.drop_duplicates(subset=["dataset", "Site", "Date_Time", "Depth", "temp_c"]).copy()
    n_dedup = len(df)

    # Extract standardized site_code matching DO datasets
    def parse_code(row: pd.Series) -> str:
        s = str(row["Site"])
        m = re.search(r"(BEMP-MH\d+)", s)
        if m:
            return m.group(1)
        m2 = re.search(r"MACQUARIE HARBOUR MH\s*(\d+)", s)
        if m2:
            return f"MH{m2.group(1)}"
        m3 = re.search(r"\((WHA\d+)\)", s)
        if m3:
            return m3.group(1)
        return s.strip()

    df["site_code"] = df.apply(parse_code, axis=1)
    df = df.rename(columns={"Site": "site_name", "Latitude": "lat", "Longitude": "lon", "Depth": "depth_m"})
    df["date"] = df["Date_Time"].dt.normalize()
    df["year"] = df["Date_Time"].dt.year
    df["month"] = df["Date_Time"].dt.month
    df["depth_stratum"] = assign_depth_stratum(df["depth_m"])

    # Build coordinate lookup including EPA code aliases (WH1=BEMP-MH11, WH2=BEMP-MH10, WHN=BEMP-MH9, GR2=BEMP-MH17)
    coord_lookup: dict[str, tuple[float, float]] = {}
    for _, row in df[["site_code", "lat", "lon"]].drop_duplicates().iterrows():
        coord_lookup[row["site_code"]] = (float(row["lat"]), float(row["lon"]))
    aliases = {"WH1": "BEMP-MH11", "WH2": "BEMP-MH10", "WHN": "BEMP-MH9", "GR2": "BEMP-MH17"}
    for epa_c, bemp_c in aliases.items():
        if bemp_c in coord_lookup:
            coord_lookup[epa_c] = coord_lookup[bemp_c]

    qc = {"raw": n_raw, "non_null": n_non_null, "in_range": n_range, "dedup": n_dedup, "dropped": n_raw - n_dedup}
    return df, qc, coord_lookup


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    temp_df, qc_temp, coord_lookup = load_temp_data()
    bemp_df, qc_bemp = load_bemp_do()
    for _, r in bemp_df[["site_code", "lat", "lon"]].drop_duplicates().iterrows():
        coord_lookup.setdefault(r["site_code"], (float(r["lat"]), float(r["lon"])))

    epa_df, qc_epa = load_epa_do(coord_lookup)

    # Canonical BEMP site code on EPA overlap sheets for cross-validation
    epa_to_bemp = {"WH1": "BEMP-MH11", "WH2": "BEMP-MH10", "WHN": "BEMP-MH9", "GR2": "BEMP-MH17"}
    epa_df["canonical_site"] = epa_df["site_code"].map(lambda c: epa_to_bemp.get(c, c))
    bemp_df["canonical_site"] = bemp_df["site_code"]
    temp_df["canonical_site"] = temp_df["site_code"]

    # Attach zone mapping cleanly
    for frame in (bemp_df, epa_df, temp_df):
        mapped = frame.apply(lambda r: assign_zone_from_coords(r["lat"], r["canonical_site"]), axis=1)
        frame["zone"] = [m[0] for m in mapped]
        frame["mapping_basis"] = [m[1] for m in mapped]

    # Check BEMP month coverage invariant (169/171 Oct 2011 - Dec 2025, missing Aug-Sep 2021)
    bemp_ym = set(bemp_df["Date_Time"].dt.to_period("M").unique())
    expected_ym = set(pd.period_range("2011-10", "2025-12", freq="M"))
    missing_bemp = sorted(str(p) for p in (expected_ym - bemp_ym))
    assert len(bemp_ym) == 169 and missing_bemp == ["2021-08", "2021-09"], (
        f"Expected 169/171 BEMP months missing only 2021-08/09, got {len(bemp_ym)} missing {missing_bemp}"
    )

    # QC Diagnostic check: EPA 2022 vs 2024 cool season (May-Oct) matched station-month paired changes
    sub2224 = epa_df[epa_df["do_pct"].notna() & epa_df["year"].isin([2022, 2024]) & epa_df["month"].isin([5, 6, 7, 8, 9, 10])]
    prof2224 = sub2224.groupby(["site_code", "year", "month", "date", "depth_stratum"], as_index=False)["do_pct"].median()
    sm2224 = prof2224.groupby(["site_code", "year", "month", "depth_stratum"], as_index=False)["do_pct"].median()
    piv = sm2224.pivot(index=["site_code", "month", "depth_stratum"], columns="year", values="do_pct").dropna()
    piv["diff"] = piv[2024] - piv[2022]
    diag_5_15 = piv.xs("5-15m", level="depth_stratum")["diff"]
    diag_gt15 = piv.xs(">15m", level="depth_stratum")["diff"]
    assert len(diag_5_15) == 25 and abs(diag_5_15.median() - 25.2) < 1.2, diag_5_15.describe()
    assert len(diag_gt15) == 13 and abs(diag_gt15.median() - 32.5) < 1.0 and (diag_gt15 > 0).all(), diag_gt15.describe()

    # Build profile-level paired BEMP temp to convert BEMP mg/L -> calibrated % sat
    temp_prof = temp_df.groupby(["canonical_site", "date", "depth_stratum"], as_index=False)["temp_c"].median()
    bemp_prof = bemp_df.groupby(
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False
    ).agg(do_bemp_mgl=("do_mgl", "median"), n_obs=("do_mgl", "count"))
    bemp_prof = bemp_prof.merge(temp_prof, on=["canonical_site", "date", "depth_stratum"], how="left")
    # Fill rare missing BEMP profile temp with stratum x month climatological median
    clim_t = temp_prof.assign(month=pd.to_datetime(temp_prof["date"]).dt.month).groupby(["month", "depth_stratum"])["temp_c"].median()
    miss_t = bemp_prof["temp_c"].isna()
    if miss_t.any():
        bemp_prof.loc[miss_t, "temp_c"] = [
            clim_t.get((m, ds), 14.5) for m, ds in zip(bemp_prof.loc[miss_t, "month"], bemp_prof.loc[miss_t, "depth_stratum"])
        ]

    # Calibrate effective stratum salinity (PSU) against overlapping EPA % sat profiles (WH1, WH2, WHN, GR2)
    epa_prof = epa_df.groupby(
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False
    ).agg(
        do_epa_pct=("do_pct", "median"),
        do_epa_mgl=("do_mgl", "median"),
        n_obs=("date", "count"),
    )
    ov = bemp_prof.merge(
        epa_prof[["canonical_site", "date", "depth_stratum", "do_epa_pct", "do_epa_mgl"]],
        on=["canonical_site", "date", "depth_stratum"],
        how="inner",
    ).dropna(subset=["do_bemp_mgl", "do_epa_pct", "temp_c"])

    sal_by_stratum = {}
    cv_rmse = {}
    for band, s_grid in [
        ("0-5m", np.linspace(0.0, 26.0, 105)),
        ("5-15m", np.linspace(6.0, 31.0, 101)),
        (">15m", np.linspace(26.0, 35.0, 37)),
    ]:
        sub_ov = ov[ov["depth_stratum"] == band]
        best_s, best_err = 25.0, 1e9
        for s_try in s_grid:
            pred_pct = 100.0 * sub_ov["do_bemp_mgl"].to_numpy() / benson_krause_do_sat_mgl(sub_ov["temp_c"].to_numpy(), s_try)
            rmse = float(np.sqrt(np.mean((pred_pct - sub_ov["do_epa_pct"].to_numpy()) ** 2)))
            if rmse < best_err:
                best_err, best_s = rmse, float(s_try)
        sal_by_stratum[band] = best_s
        cv_rmse[band] = best_err

    bemp_prof["sal_ref_psu"] = bemp_prof["depth_stratum"].map(sal_by_stratum)
    bemp_prof["do_bemp_pct_est"] = 100.0 * bemp_prof["do_bemp_mgl"] / benson_krause_do_sat_mgl(
        bemp_prof["temp_c"].to_numpy(), bemp_prof["sal_ref_psu"].to_numpy()
    )
    bemp_prof["do_bemp_pct_est"] = bemp_prof["do_bemp_pct_est"].clip(0.0, 140.0)

    # --- 1. Emit site mapping table ---
    site_rows = []
    seen = set()
    for ds_name, fr in [("BEMP_DO", bemp_df), ("EPA_DO", epa_df), ("BEMP_EPA_TEMP", temp_df)]:
        g = fr.groupby(["site_code", "canonical_site", "site_name", "zone", "mapping_basis"], as_index=False).agg(
            latitude=("lat", "first"),
            longitude=("lon", "first"),
            min_date=("date", "min"),
            max_date=("date", "max"),
            max_depth_m=("depth_m", "max"),
            n_obs=("depth_m", "count"),
        )
        for _, r in g.iterrows():
            key = (ds_name, r["site_code"])
            if key in seen:
                continue
            seen.add(key)
            site_rows.append({
                "dataset": ds_name,
                "site_code": r["site_code"],
                "canonical_site": r["canonical_site"],
                "site_name": r["site_name"],
                "zone": r["zone"],
                "latitude": round(float(r["latitude"]), 6) if pd.notna(r["latitude"]) else "",
                "longitude": round(float(r["longitude"]), 6) if pd.notna(r["longitude"]) else "",
                "min_date": str(r["min_date"].date()),
                "max_date": str(r["max_date"].date()),
                "max_depth_m": round(float(r["max_depth_m"]), 2),
                "n_obs": int(r["n_obs"]),
                "mapping_basis": r["mapping_basis"],
            })
    site_map_df = pd.DataFrame(site_rows).sort_values(["dataset", "zone", "site_code"])
    site_map_df.to_csv(DATA_DIR / "epa-bemp-site-mapping.csv", index=False)

    # --- 2. Emit monthly DO summary across zones & Harbour_All ---
    def agg_do_zone(sub_epa: pd.DataFrame, sub_bemp: pd.DataFrame, zone_label: str) -> pd.DataFrame:
        e_g = sub_epa.groupby(["year", "month", "depth_stratum"], as_index=False).agg(
            do_epa_pct_median=("do_pct", "median") if "do_pct" in sub_epa else ("do_epa_pct", "median"),
            do_epa_pct_q25=("do_epa_pct", lambda x: np.nanpercentile(x.dropna(), 25) if len(x.dropna()) else np.nan),
            do_epa_pct_q75=("do_epa_pct", lambda x: np.nanpercentile(x.dropna(), 75) if len(x.dropna()) else np.nan),
            do_epa_mgl_median=("do_epa_mgl", "median"),
            n_profiles_epa=("canonical_site", "count"),
            n_sites_epa=("canonical_site", "nunique"),
        ) if False else None
        # Compute clean quantiles helper
        def q25(x):
            v = x.dropna()
            return float(np.percentile(v, 25)) if len(v) else np.nan
        def q75(x):
            v = x.dropna()
            return float(np.percentile(v, 75)) if len(v) else np.nan

        eg = sub_epa.groupby(["year", "month", "depth_stratum"], as_index=False).agg(
            do_epa_pct_median=("do_epa_pct", "median"),
            do_epa_pct_iqr=("do_epa_pct", lambda s: q75(s) - q25(s)),
            do_epa_mgl_median=("do_epa_mgl", "median"),
            n_profiles_epa=("canonical_site", "count"),
            n_sites_epa=("canonical_site", "nunique"),
        )
        bg = sub_bemp.groupby(["year", "month", "depth_stratum"], as_index=False).agg(
            do_bemp_mgl_median=("do_bemp_mgl", "median"),
            do_bemp_mgl_iqr=("do_bemp_mgl", lambda s: q75(s) - q25(s)),
            do_bemp_pct_est_median=("do_bemp_pct_est", "median"),
            n_profiles_bemp=("canonical_site", "count"),
            n_sites_bemp=("canonical_site", "nunique"),
        )
        m = eg.merge(bg, on=["year", "month", "depth_stratum"], how="outer")
        m["zone"] = zone_label
        return m

    zones_do = [agg_do_zone(epa_prof, bemp_prof, "Harbour_All")]
    for z in ["MH_TableHead", "MH_SwanBasin", "MH_WHA"]:
        zones_do.append(agg_do_zone(epa_prof[epa_prof["zone"] == z], bemp_prof[bemp_prof["zone"] == z], z))
    do_monthly = pd.concat(zones_do, ignore_index=True)

    # Ensure explicit gap_missing rows for Aug-Sep 2021 in Harbour_All across 3 depth strata
    gap_rows = []
    for mo in [8, 9]:
        for ds in ["0-5m", "5-15m", ">15m"]:
            exists = ((do_monthly["zone"] == "Harbour_All") & (do_monthly["year"] == 2021) & (do_monthly["month"] == mo) & (do_monthly["depth_stratum"] == ds)).any()
            if not exists:
                gap_rows.append({"zone": "Harbour_All", "year": 2021, "month": mo, "depth_stratum": ds})
    if gap_rows:
        do_monthly = pd.concat([do_monthly, pd.DataFrame(gap_rows)], ignore_index=True)

    # Fused empirical % sat: prefer BEMP calibrated % sat when n_sites_bemp >= 2 (harbour-wide multi-site coverage),
    # or EPA direct % sat where BEMP is absent (1993-Oct 2011 & Jan-Mar 2026); tag provenance explicitly
    has_epa = do_monthly["do_epa_pct_median"].notna()
    has_bemp = do_monthly["do_bemp_pct_est_median"].notna()
    use_epa = has_epa & ((~has_bemp) | (do_monthly["zone"] == "MH_WHA") | (do_monthly["n_sites_epa"].fillna(0) >= do_monthly["n_sites_bemp"].fillna(0)))
    do_monthly["do_pct_fused"] = np.where(
        use_epa,
        do_monthly["do_epa_pct_median"],
        do_monthly["do_bemp_pct_est_median"],
    )
    do_monthly["data_tier"] = np.where(
        use_epa & has_bemp, "empirical_epa_and_bemp",
        np.where(use_epa, "empirical_epa_direct",
                 np.where(has_bemp, "empirical_bemp_bk_converted", "gap_missing"))
    )
    for col in ["n_profiles_epa", "n_sites_epa", "n_profiles_bemp", "n_sites_bemp"]:
        do_monthly[col] = do_monthly[col].fillna(0).astype(int)
    for col in ["do_epa_pct_median", "do_epa_pct_iqr", "do_epa_mgl_median", "do_bemp_mgl_median", "do_bemp_mgl_iqr", "do_bemp_pct_est_median", "do_pct_fused"]:
        do_monthly[col] = do_monthly[col].round(3)

    do_cols = [
        "zone", "year", "month", "depth_stratum",
        "do_pct_fused", "do_epa_pct_median", "do_epa_pct_iqr", "do_epa_mgl_median",
        "do_bemp_mgl_median", "do_bemp_mgl_iqr", "do_bemp_pct_est_median",
        "n_profiles_epa", "n_sites_epa", "n_profiles_bemp", "n_sites_bemp", "data_tier",
    ]
    do_monthly = do_monthly[do_cols].sort_values(["zone", "year", "month", "depth_stratum"])
    do_monthly.to_csv(DATA_DIR / "historical-do-monthly.csv", index=False)

    # --- 3. Emit monthly water temperature summary ---
    t_prof_full = temp_df.groupby(
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False
    ).agg(temp_c=("temp_c", "median"))
    t_parts = []
    for z in ["Harbour_All", "MH_TableHead", "MH_SwanBasin", "MH_WHA"]:
        sub = t_prof_full if z == "Harbour_All" else t_prof_full[t_prof_full["zone"] == z]
        tg = sub.groupby(["year", "month", "depth_stratum"], as_index=False).agg(
            temp_c_median=("temp_c", "median"),
            temp_c_q25=("temp_c", lambda s: float(np.percentile(s, 25))),
            temp_c_q75=("temp_c", lambda s: float(np.percentile(s, 75))),
            n_profiles=("canonical_site", "count"),
            n_sites=("canonical_site", "nunique"),
        )
        tg["temp_c_iqr"] = (tg["temp_c_q75"] - tg["temp_c_q25"]).round(3)
        tg["temp_c_median"] = tg["temp_c_median"].round(3)
        tg["zone"] = z
        tg["data_tier"] = "empirical_bemp_epa_temp"
        t_parts.append(tg[["zone", "year", "month", "depth_stratum", "temp_c_median", "temp_c_iqr", "n_profiles", "n_sites", "data_tier"]])
    temp_monthly = pd.concat(t_parts, ignore_index=True).sort_values(["zone", "year", "month", "depth_stratum"])
    temp_monthly.to_csv(DATA_DIR / "historical-temp-monthly.csv", index=False)

    # --- 4. Update data/historical-forcing-2005-2025.csv ---
    frc = pd.read_csv(FORCING_CSV)
    # Compute seasonal Harbour_All profile medians aligned to 1 Nov water-year warm/cool bins
    epa_prof["wy"] = [water_year_season(y, m)[0] for y, m in zip(epa_prof["year"], epa_prof["month"])]
    epa_prof["seas"] = [water_year_season(y, m)[1] for y, m in zip(epa_prof["year"], epa_prof["month"])]
    bemp_prof["wy"] = [water_year_season(y, m)[0] for y, m in zip(bemp_prof["year"], bemp_prof["month"])]
    bemp_prof["seas"] = [water_year_season(y, m)[1] for y, m in zip(bemp_prof["year"], bemp_prof["month"])]
    t_prof_full["wy"] = [water_year_season(y, m)[0] for y, m in zip(t_prof_full["year"], t_prof_full["month"])]
    t_prof_full["seas"] = [water_year_season(y, m)[1] for y, m in zip(t_prof_full["year"], t_prof_full["month"])]

    # Combine profile pools (prefer EPA % sat if available alongside BEMP calibrated % sat for harbour-wide balance:
    # aggregate each site first within season x depth_stratum so BEMP + EPA give balanced station-weighted signal)
    bemp_s = bemp_prof.rename(columns={"do_bemp_pct_est": "pct_val"})[["canonical_site", "wy", "seas", "depth_stratum", "pct_val", "do_bemp_mgl"]]
    epa_s = epa_prof.rename(columns={"do_epa_pct": "pct_val"})[["canonical_site", "wy", "seas", "depth_stratum", "pct_val"]].copy()
    epa_s["do_bemp_mgl"] = np.nan

    # Use native EPA for pre-2012 (where BEMP doesn't exist), and union (EPA WH/MH + BEMP MH1..17 without duplicating WH1/WH2/WHN/GR2 EPA+BEMP)
    bemp_keys = set(zip(bemp_prof["canonical_site"], bemp_prof["date"], bemp_prof["depth_stratum"]))
    epa_only_mask = [
        (cs, dt, ds) not in bemp_keys
        for cs, dt, ds in zip(epa_prof["canonical_site"], epa_prof["date"], epa_prof["depth_stratum"])
    ]
    all_do_prof = pd.concat([bemp_s, epa_s[epa_only_mask]], ignore_index=True)

    # First average per site x season x stratum, then take harbour-wide median across sites
    site_seas = all_do_prof.groupby(["wy", "seas", "depth_stratum", "canonical_site"], as_index=False).agg(
        pct_site=("pct_val", "median"),
        mgl_site=("do_bemp_mgl", "median"),
        n_prof=("pct_val", "count"),
    )
    harb_seas = site_seas.groupby(["wy", "seas", "depth_stratum"], as_index=False).agg(
        pct_med=("pct_site", "median"),
        mgl_med=("mgl_site", "median"),
        n_profiles=("n_prof", "sum"),
        n_sites=("canonical_site", "nunique"),
    )
    temp_seas_site = t_prof_full.groupby(["wy", "seas", "depth_stratum", "canonical_site"], as_index=False)["temp_c"].median()
    temp_seas = temp_seas_site.groupby(["wy", "seas", "depth_stratum"], as_index=False)["temp_c"].median()

    do_lookup = {
        (int(r["wy"]), str(r["seas"]), str(r["depth_stratum"])): r
        for _, r in harb_seas.iterrows()
    }
    temp_lookup = {
        (int(r["wy"]), str(r["seas"]), str(r["depth_stratum"])): float(r["temp_c"])
        for _, r in temp_seas.iterrows()
    }

    # Exact MHOP timeline correction per Ross et al. (2026, pp. 21, 49)
    mhop_updates = {
        (2024, "warm"): (0.14, "Stage 1 Feb 20-27 (~0.75 t/d) + Stage 2 start Apr 17-30 (~1.3-2.0 t/d), ~25 t / 182 d (Ross et al. 2026 pp. 21)"),
        (2024, "cool"): (0.92, "Stage 2 May 1-28 (~1.3-3.0 t/d) + Aug storm-aborted trial (~2-3 t/d) + Stage 3 start Oct 15-31 (~3.8 t/d), ~170 t / 184 d"),
        (2025, "warm"): (1.34, "Stage 3 ~3.8 t/d Nov-Dec 2024 (~242 t total Oct-Jan continuous) + intermittent ops Jan-Apr 2025 (181 d mean)"),
        (2025, "cool"): (2.26, "Intermittent May-Jun + continuous stabilised ~3.5 t/d from 5 Jul 2025 (119 d x 3.5 / 184 d >= 2.26 t/d seasonal mean)"),
    }

    new_cols = {
        "do_emp_shallow_pct": [],
        "do_emp_mid_pct": [],
        "do_emp_deep_pct": [],
        "do_bemp_mid_mgl": [],
        "do_bemp_deep_mgl": [],
        "temp_emp_deep_c": [],
        "n_do_profiles_mid": [],
        "n_do_profiles_deep": [],
        "do_data_tier": [],
        "temp_data_tier": [],
    }

    for idx, row in frc.iterrows():
        yr = int(row["year"])
        seas = str(row["season"])
        rec_sh = do_lookup.get((yr, seas, "0-5m"))
        rec_mid = do_lookup.get((yr, seas, "5-15m"))
        rec_dp = do_lookup.get((yr, seas, ">15m"))
        t_dp = temp_lookup.get((yr, seas, ">15m"))

        sh_v = round(float(rec_sh["pct_med"]), 2) if rec_sh is not None else np.nan
        mid_v = round(float(rec_mid["pct_med"]), 2) if rec_mid is not None else np.nan
        dp_v = round(float(rec_dp["pct_med"]), 2) if rec_dp is not None else np.nan
        mgl_mid = round(float(rec_mid["mgl_med"]), 3) if rec_mid is not None and pd.notna(rec_mid["mgl_med"]) else np.nan
        mgl_dp = round(float(rec_dp["mgl_med"]), 3) if rec_dp is not None and pd.notna(rec_dp["mgl_med"]) else np.nan
        n_pmid = int(rec_mid["n_profiles"]) if rec_mid is not None else 0
        n_pdp = int(rec_dp["n_profiles"]) if rec_dp is not None else 0

        new_cols["do_emp_shallow_pct"].append(sh_v)
        new_cols["do_emp_mid_pct"].append(mid_v)
        new_cols["do_emp_deep_pct"].append(dp_v)
        new_cols["do_bemp_mid_mgl"].append(mgl_mid)
        new_cols["do_bemp_deep_mgl"].append(mgl_dp)
        new_cols["temp_emp_deep_c"].append(round(t_dp, 2) if t_dp is not None else np.nan)
        new_cols["n_do_profiles_mid"].append(n_pmid)
        new_cols["n_do_profiles_deep"].append(n_pdp)

        if pd.notna(mid_v) and pd.notna(dp_v):
            frc.at[idx, "do_regime_mid_pct"] = mid_v
            frc.at[idx, "do_regime_deep_pct"] = dp_v
            do_tier = "empirical_bemp_epa" if pd.notna(mgl_dp) else "empirical_epa_sparse"
        elif pd.notna(mid_v) and pd.isna(dp_v):
            # Preserve empirical mid, retain conditional reconstruction for deep if unsampled (<15 m cast years)
            frc.at[idx, "do_regime_mid_pct"] = mid_v
            do_tier = "empirical_mid_reconstructed_deep_gap"
        else:
            do_tier = "reconstructed_proxy_gap"

        new_cols["do_data_tier"].append(do_tier)

        if t_dp is not None:
            frc.at[idx, "temp_anomaly_c"] = round(t_dp - 15.0, 3)
            new_cols["temp_data_tier"].append("empirical_bemp_epa_temp")
        else:
            new_cols["temp_data_tier"].append("reconstructed_proxy_gap")

        if (yr, seas) in mhop_updates:
            val, note_mhop = mhop_updates[(yr, seas)]
            frc.at[idx, "mhop_injected_tpd"] = val
            frc.at[idx, "notes"] = f"{row['notes']} | MHOP: {note_mhop}"

        # Clean authoritative data_tier and source tags
        tiers = []
        if "empirical" in do_tier:
            tiers.append("empirical_reported")
        else:
            tiers.append("reconstructed_proxy")
        tiers.append("policy_milestone_dated")
        frc.at[idx, "data_tier"] = ";".join(tiers)
        frc.at[idx, "source"] = "EPA Tasmania DO/Temp REMI (2025-2026); Ross et al. (2026); NRE Tas (2024); Woolley et al. (2026)"

    for k, vals in new_cols.items():
        frc[k] = vals

    frc.to_csv(FORCING_CSV, index=False)

    # Log logger archive manifest summary
    zip_files = []
    with zipfile.ZipFile(LOGGER_ZIP) as zf:
        for inf in zf.infolist():
            if inf.filename.endswith(".xlsx"):
                zip_files.append(f"{Path(inf.filename).name} ({inf.file_size / 1e6:.2f} MB)")

    print("=== QC & INGESTION SUMMARY ===")
    print("QC BEMP DO :", qc_bemp)
    print("QC EPA DO  :", qc_epa)
    print("QC Temp    :", qc_temp)
    print("BEMP 169/171 months verified; missing:", missing_bemp)
    print("EPA 2022->2024 Cool diagnostic 5-15m:", f"n={len(diag_5_15)}, median={diag_5_15.median():.2f} pp")
    print("EPA 2022->2024 Cool diagnostic >15m :", f"n={len(diag_gt15)}, median={diag_gt15.median():.2f} pp (all >0: {(diag_gt15 > 0).all()})")
    print("Benson-Krause stratum salinity calibration (PSU) & CV RMSE (% sat):", sal_by_stratum, {k: round(v, 2) for k, v in cv_rmse.items()})
    print("Empirical forcing rows with direct mid+deep DO:", int((frc["do_data_tier"].isin(["empirical_bemp_epa", "empirical_epa_sparse"])).sum()), "/", len(frc))
    print("Logger archive workbooks:", len(zip_files))
    for lf in zip_files:
        print("  -", lf)
    print("Derived file sizes (KB):", {p.name: round(p.stat().st_size / 1024, 1) for p in [
        DATA_DIR / "epa-bemp-site-mapping.csv",
        DATA_DIR / "historical-do-monthly.csv",
        DATA_DIR / "historical-temp-monthly.csv",
        FORCING_CSV,
    ]})


if __name__ == "__main__":
    main()
