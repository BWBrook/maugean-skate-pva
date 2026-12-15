#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "pandas==3.1.2", "openpyxl==3.1.5"]
# ///
"""
Idempotent ingestion, QC screening, site-zone mapping, and monthly/seasonal
aggregation of public EPA Tasmania & BEMP dissolved oxygen, sonde salinity/sat,
water temperature, and continuous logger workbooks (Phase 3C.1).

Deterministic & idempotent: running twice produces byte-for-byte identical CSVs
in data/ without appending duplicate notes.

Outputs:
  - data/epa-bemp-site-mapping.csv
  - data/historical-do-monthly.csv
  - data/historical-temp-monthly.csv
  - data/historical-forcing-2005-2025.csv
  - data/historical-forcing-monthly-2011-2025.csv
  - data/historical-logger-monthly.csv
  - data/logger-vs-profile-diagnostics.csv
"""

from __future__ import annotations

import calendar
import io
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
BEMP_SONDE_AUG24_XLSX = RAW_DIR / "Macquarie_Harbour_BEMP_data_as_at_13August2024.xlsx"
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
    if pd.isna(lat):
        return ("MH_Pre2002_Unlocated", "Unlocated historical MLRRDP station (1993-2001 only); Harbour_All only")
    if lat > -42.240:
        return ("MH_SwanBasin", f"Latitude {lat:.4f} N of -42.240 (Swan Basin / King R / northern channel)")
    if lat >= -42.325:
        return ("MH_TableHead", f"Latitude {lat:.4f} between -42.325 and -42.240 (Central Harbour / Table Head / Pet 3 / Leases)")
    return ("MH_WHA", f"Latitude {lat:.4f} S of -42.325 (World Heritage Area / Gordon R boundary)")


def benson_krause_do_sat_mgl(temp_c: float | np.ndarray, salinity_psu: float | np.ndarray) -> np.ndarray:
    """Benson & Krause (1984) dissolved oxygen saturation (mg/L at 1 atm)."""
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
    if month >= 11:
        return (year + 1, "warm", f"{year}-11-01")
    if month <= 4:
        return (year, "warm", f"{year - 1}-11-01")
    return (year, "cool", f"{year}-05-01")


def base_forcing_skeleton() -> pd.DataFrame:
    """Immutable deterministic skeleton for 2005-2025 semi-annual forcing."""
    rows = []
    # Farm load trajectory: pre-2009 0.45, 2009 0.65, 2010-2012 0.85, 2013 0.95,
    # 2014-2015 1.00, 2016-2017 0.90, 2018-2025 0.78 (nominal ~8.0-10.3 t/d scale)
    load_map = {
        2005: (0.45, 4.6, 55.0, 52.0, "Pre-2009 reference DO regime (~40-70% sat, midpoint 55%)"),
        2006: (0.45, 4.6, 55.0, 52.0, "Pre-2009 reference DO regime (~40-70% sat, midpoint 55%)"),
        2007: (0.45, 4.6, 55.0, 52.0, "Pre-2009 reference DO regime (~40-70% sat, midpoint 55%)"),
        2008: (0.45, 4.6, 55.0, 52.0, "Pre-2009 reference DO regime (~40-70% sat, midpoint 55%)"),
        2009: (0.65, 6.7, 40.0, 36.0, "2009 mid-deep DO step-down transition"),
        2010: (0.85, 8.76, 29.0, 26.0, "Post-2009 degraded DO regime ahead of 2012 lease expansion peak"),
        2011: (0.85, 8.76, 29.0, 26.0, "Post-2009 degraded DO regime ahead of 2012 lease expansion peak"),
        2012: (0.85, 8.76, 29.0, 26.0, "Post-2009 degraded DO regime ahead of 2012 lease expansion peak"),
        2013: (0.95, 9.79, 29.0, 26.0, "Post-2009 degraded DO regime ahead of 2012 lease expansion peak"),
        2014: (1.00, 10.3, 26.0, 22.0, "Peak salmon biomass (>20,000 t 2014/15); 20 m troughs observed in 2014"),
        2015: (1.00, 10.3, 26.0, 22.0, "Peak salmon biomass (>20,000 t 2014/15); 20 m troughs observed in 2014"),
        2016: (0.90, 9.27, 26.0, 23.0, "Spring 2016-17 benthic collapse followed by initial biomass caps"),
        2017: (0.90, 9.27, 26.0, 23.0, "Spring 2016-17 benthic collapse followed by initial biomass caps"),
        2018: (0.78, 8.03, 26.0, 23.0, "Spring 2016-17 benthic collapse followed by initial biomass caps"),
        2019: (0.78, 8.0, 24.0, 20.0, "2019 acute warm-season hypoxia/thermal mortality event (11/25 tagged deaths)"),
        2020: (0.78, 8.0, 28.0, 25.0, "2021 deep recharge pulse followed by 2022-23 <10% troughs at 15-20 m"),
        2021: (0.78, 8.0, 31.0, 28.0, "2021 deep recharge pulse followed by 2022-23 <10% troughs at 15-20 m"),
        2022: (0.78, 8.0, 28.0, 25.0, "2021 deep recharge pulse followed by 2022-23 <10% troughs at 15-20 m"),
        2023: (0.78, 8.0, 28.0, 25.0, "TPDNO cap active; 1 Nov 2023 commercial/recreational soak rules start"),
        2024: (0.78, 8.0, 29.0, 27.0, "Wombat MHOP Stage 1-3 trials (Ross et al. 2026); 1 Nov 2024 rec gillnet ban"),
        2025: (0.78, 8.0, 29.0, 27.0, "Wet spring-summer onset & MHOP stabilised ~3.5 t/d from 5 Jul 2025"),
    }
    step_idx = 0
    for yr in range(2005, 2026):
        fl, o2p, mid_fb, dp_fb, note_base = load_map[yr]
        for seas in ("warm", "cool"):
            p_start = f"{yr - 1}-11-01" if seas == "warm" else f"{yr}-05-01"
            g_mort = 0.02 if yr <= 2023 else (0.01 if yr == 2024 else 0.002)
            acute = "2019_telemetry_event" if (yr == 2019 and seas == "warm") else "none"
            t_anom_fb = round((0.055 * (yr - 2014)) + (1.5 if seas == "warm" else -1.5), 3)
            rows.append({
                "step_index": step_idx,
                "year": yr,
                "season": seas,
                "period_start": p_start,
                "farm_load_index": fl,
                "aquaculture_o2_demand_tpd_proxy": o2p,
                "mhop_injected_tpd": 0.0,
                "gillnet_mort_annual": g_mort,
                "do_regime_mid_pct": mid_fb,
                "do_regime_deep_pct": dp_fb,
                "known_acute_event": acute,
                "temp_anomaly_c": t_anom_fb,
                "data_tier": "reconstructed_proxy;policy_milestone_dated",
                "source": "EPA Tasmania; Ross et al. (2026); NRE Tas (2024); Woolley et al. (2026)",
                "notes": note_base,
            })
            step_idx += 1
    return pd.DataFrame(rows)


def load_bemp_do() -> tuple[pd.DataFrame, dict]:
    df = pd.read_excel(BEMP_DO_XLSX, sheet_name="Oct2011_Dec2025")
    n_raw = len(df)
    df["Date_Time"] = pd.to_datetime(df["Date_Time"], errors="coerce")
    df["Depth"] = pd.to_numeric(df["Depth"], errors="coerce")
    df["Value"] = pd.to_numeric(df["Value"], errors="coerce")
    df = df.dropna(subset=["Location", "Date_Time", "Depth", "Value"]).copy()
    n_non_null = len(df)
    df = df[(df["Depth"] >= 0.0) & (df["Depth"] <= 60.0) & (df["Value"] >= 0.0) & (df["Value"] <= 20.0)].copy()
    n_range = len(df)
    df = df.drop_duplicates(subset=["Location", "Date_Time", "Depth", "Value"]).copy()
    n_dedup = len(df)
    df["date"] = df["Date_Time"].dt.normalize()
    df["year"] = df["Date_Time"].dt.year
    df["month"] = df["Date_Time"].dt.month
    df["depth_stratum"] = assign_depth_stratum(df["Depth"])
    df = df.rename(columns={
        "Location": "site_code", "Site_Name": "site_name",
        "Latitude": "lat", "Longitude": "lon", "Depth": "depth_m", "Value": "do_mgl",
    })
    return df, {"raw": n_raw, "non_null": n_non_null, "in_range": n_range, "dedup": n_dedup, "dropped": n_raw - n_dedup}


def load_aug2024_sonde(coord_lookup: dict[str, tuple[float, float]]) -> tuple[pd.DataFrame, dict]:
    df = pd.read_excel(BEMP_SONDE_AUG24_XLSX, sheet_name="sonde data")
    n_raw = len(df)
    df["Date"] = pd.to_datetime(df["Date"], errors="coerce")
    df["depth_m"] = pd.to_numeric(df["Depth (m)"], errors="coerce")
    df["temp_c"] = pd.to_numeric(df["Temp (deg C)"], errors="coerce")
    df["sal_ppt"] = pd.to_numeric(df["Salinity (ppt)"], errors="coerce")
    df["do_pct"] = pd.to_numeric(df["ODOsat (%)"], errors="coerce")
    df["do_mgl"] = pd.to_numeric(df["ODO (mg/L)"], errors="coerce")
    df["Site"] = df["Site"].astype(str).str.strip()

    code_to_bemp = {
        "HG1": "BEMP-MH1", "SB": "BEMP-MH2", "KR1": "BEMP-MH3", "CHN": "BEMP-MH4",
        "CC": "BEMP-MH5", "CHE": "BEMP-MH6", "CH1": "BEMP-MH7", "PET3": "BEMP-MH8",
        "WHN": "BEMP-MH9", "WH2": "BEMP-MH10", "WH1": "BEMP-MH11", "HG3": "BEMP-MH12",
        "CH5": "BEMP-MH13", "C8": "BEMP-MH14", "C10": "BEMP-MH15", "GR1": "BEMP-MH16",
        "GR2": "BEMP-MH17", "KR4": "BEMP-MH18",
    }
    project_14 = {
        "BEMP-MH1", "BEMP-MH2", "BEMP-MH3", "BEMP-MH4", "BEMP-MH5", "BEMP-MH6",
        "BEMP-MH8", "BEMP-MH9", "BEMP-MH10", "BEMP-MH11", "BEMP-MH13",
        "BEMP-MH14", "BEMP-MH15", "BEMP-MH17",
    }

    df["canonical_site"] = df["Site"].map(code_to_bemp)
    df = df[df["canonical_site"].isin(project_14)].copy()
    n_matched14 = len(df)

    # Exclude explicit DO instrument error / bottom-hit flags
    bad_comment = df["Comment"].fillna("").str.contains(r'Error|hit bottom|"0\.0"', case=False, regex=True)
    df = df[~bad_comment].copy()
    df = df.dropna(subset=["Date", "depth_m", "do_pct"]).copy()
    df = df[(df["depth_m"] >= 0.0) & (df["depth_m"] <= 60.0) & (df["do_pct"] >= 0.0) & (df["do_pct"] <= 160.0)].copy()
    df.loc[(df["do_mgl"] < 0.0) | (df["do_mgl"] > 20.0), "do_mgl"] = np.nan
    df.loc[(df["sal_ppt"] < 0.0) | (df["sal_ppt"] > 40.0), "sal_ppt"] = np.nan
    df.loc[(df["temp_c"] < 4.0) | (df["temp_c"] > 30.0), "temp_c"] = np.nan
    n_clean_obs = len(df)

    df["Time_str"] = df["Time"].astype(str)
    df = df.drop_duplicates(subset=["canonical_site", "Date", "Time_str", "depth_m", "do_pct"]).copy()
    n_dedup = len(df)

    df["date"] = df["Date"].dt.normalize()
    df["year"] = df["date"].dt.year
    df["month"] = df["date"].dt.month
    df["depth_stratum"] = assign_depth_stratum(df["depth_m"])
    df["lat"] = df["canonical_site"].map(lambda c: coord_lookup.get(c, (np.nan, np.nan))[0])
    df["lon"] = df["canonical_site"].map(lambda c: coord_lookup.get(c, (np.nan, np.nan))[1])
    return df, {
        "raw_all_sites": n_raw,
        "matched_14_sites": n_matched14,
        "qc_clean": n_clean_obs,
        "dedup": n_dedup,
        "dropped_14": n_matched14 - n_dedup,
    }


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
    return df, {"raw": n_raw, "non_null": n_non_null, "in_range": n_range, "dedup": n_dedup, "dropped": n_raw - n_dedup}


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

    def parse_code(s: str) -> str:
        s = str(s)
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

    df["site_code"] = df["Site"].map(parse_code)
    df = df.rename(columns={"Site": "site_name", "Latitude": "lat", "Longitude": "lon", "Depth": "depth_m"})
    df["date"] = df["Date_Time"].dt.normalize()
    df["year"] = df["Date_Time"].dt.year
    df["month"] = df["Date_Time"].dt.month
    df["depth_stratum"] = assign_depth_stratum(df["depth_m"])

    coord_lookup: dict[str, tuple[float, float]] = {}
    for _, row in df[["site_code", "lat", "lon"]].drop_duplicates().iterrows():
        coord_lookup[row["site_code"]] = (float(row["lat"]), float(row["lon"]))
    for epa_c, bemp_c in {"WH1": "BEMP-MH11", "WH2": "BEMP-MH10", "WHN": "BEMP-MH9", "GR2": "BEMP-MH17"}.items():
        if bemp_c in coord_lookup:
            coord_lookup[epa_c] = coord_lookup[bemp_c]

    return df, {"raw": n_raw, "non_null": n_non_null, "in_range": n_range, "dedup": n_dedup, "dropped": n_raw - n_dedup}, coord_lookup


def ingest_logger_archive(sonde_clean: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Ingest all 6 high-frequency logger workbooks from Request_for_Information.zip."""
    logger_specs = [
        ("WHA2", "MH_WHA"),
        ("WHA", "MH_WHA"),
        ("NearFarm", "MH_TableHead"),
        ("Kelly", "MH_SwanBasin"),
        ("King River", "MH_SwanBasin"),
        ("Gordon River", "MH_WHA"),
    ]
    monthly_parts = []
    daily_parts = []

    with zipfile.ZipFile(LOGGER_ZIP) as zf:
        for name in sorted(zf.namelist()):
            if not name.endswith(".xlsx") or "locations" in name.lower():
                continue
            fname = Path(name).name
            site_tag, zone = next((k, z) for k, z in logger_specs
                                  if re.search(rf"_{re.escape(k)}(?:_| |\.)", fname, re.I))
            with zf.open(name) as fh:
                xl = pd.ExcelFile(io.BytesIO(fh.read()))
                for sh in xl.sheet_names:
                    dl = pd.read_excel(xl, sheet_name=sh)
                    dcols = [c for c in dl.columns if "date" in str(c).lower()]
                    if not dcols:
                        continue
                    dcol = dcols[0]
                    tcols = [c for c in dl.columns if "temp" in str(c).lower()]
                    docols = [
                        c for c in dl.columns
                        if c != dcol and c != "time" and "temp" not in str(c).lower() and "sal" not in str(c).lower()
                    ]
                    if not docols:
                        continue
                    docol = docols[0]
                    tcol = tcols[0] if tcols else None

                    # NearFarm 10 m has two clocks. The column named Date Time
                    # interchanges month and day in part of its Excel cells.
                    # The native Excel 'time' series has a regular 15 min cadence.
                    if site_tag == "NearFarm" and sh == "10m":
                        dl["dt"] = pd.to_datetime(dl["time"], errors="raise").dt.round("s")
                        assert dl["dt"].diff().dropna().eq(pd.Timedelta(minutes=15)).all()
                    else:
                        dl["dt"] = pd.to_datetime(dl[dcol], errors="coerce")
                    dl["do_mgl"] = pd.to_numeric(dl[docol], errors="coerce")
                    dl["temp_c"] = pd.to_numeric(dl[tcol], errors="coerce") if tcol else np.nan
                    dl = dl.dropna(subset=["dt", "do_mgl"]).copy()
                    dl = dl[(dl["do_mgl"] >= 0.0) & (dl["do_mgl"] <= 20.0)].copy()
                    if dl.empty:
                        continue

                    dl["year"] = dl["dt"].dt.year
                    dl["month"] = dl["dt"].dt.month
                    dl["date"] = dl["dt"].dt.normalize()
                    sh_low = sh.lower()
                    if "10m" in sh_low:
                        d_band = "5-15m"
                    elif sh_low in ("20m", "25m", "35m"):
                        d_band = ">15m"
                    elif sh_low == "kelly" or site_tag == "Gordon River":
                        # Kelly's instrument is at 3 m. Gordon River site depth is 4 m.
                        d_band = "0-5m"
                    else:
                        # The 6 m King site straddles 5 m. Top/bottom depths
                        # are not given, so exclude it from matched depth contrasts.
                        d_band = "unknown"

                    g = dl.groupby(["year", "month"], as_index=False).agg(
                        do_mgl_median=("do_mgl", "median"),
                        do_mgl_q10=("do_mgl", lambda x: float(np.percentile(x, 10))),
                        do_mgl_q90=("do_mgl", lambda x: float(np.percentile(x, 90))),
                        temp_c_median=("temp_c", "median"),
                        n_obs=("do_mgl", "count"),
                        frac_below_2mgl=("do_mgl", lambda x: float(np.mean(x < 2.0))),
                        frac_below_4mgl=("do_mgl", lambda x: float(np.mean(x < 4.0))),
                    )
                    g["site"] = site_tag
                    g["zone"] = zone
                    g["depth_label"] = sh
                    g["depth_stratum"] = d_band
                    monthly_parts.append(g)

                    if sh_low == "10m":
                        daily = dl.groupby(["date"], as_index=False).agg(
                            logger_do_mgl_median=("do_mgl", "median"),
                            logger_do_mgl_q10=("do_mgl", lambda x: float(np.percentile(x, 10))),
                            logger_do_mgl_q90=("do_mgl", lambda x: float(np.percentile(x, 90))),
                            logger_n_obs=("do_mgl", "count"),
                        )
                        daily["site"] = site_tag
                        daily["zone"] = zone
                        daily["depth_label"] = sh
                        daily["depth_stratum"] = d_band
                        daily_parts.append(daily)

    logger_monthly = pd.concat(monthly_parts, ignore_index=True)
    assert set(logger_monthly.site) == {k for k, _ in logger_specs}
    assert not logger_monthly.duplicated(["site", "depth_label", "year", "month"]).any()
    nf = logger_monthly.query("site == 'NearFarm' and depth_label == '10m'")
    assert list(zip(nf.year, nf.month)) == [(m.year, m.month) for m in pd.period_range("2023-09", "2024-03", freq="M")]
    for c in ["do_mgl_median", "do_mgl_q10", "do_mgl_q90", "temp_c_median", "frac_below_2mgl", "frac_below_4mgl"]:
        logger_monthly[c] = logger_monthly[c].round(3)
    logger_monthly = logger_monthly[
        ["site", "zone", "depth_label", "depth_stratum", "year", "month",
         "do_mgl_median", "do_mgl_q10", "do_mgl_q90", "temp_c_median",
         "n_obs", "frac_below_2mgl", "frac_below_4mgl"]
    ].sort_values(["site", "depth_label", "year", "month"])

    # Pair logger monthly & same-day profiles against BEMP sonde cast profiles
    sonde_zm = sonde_clean.groupby(["zone", "year", "month", "date", "depth_stratum", "canonical_site"], as_index=False)["do_mgl"].median()
    prof_zm = sonde_zm.groupby(["zone", "year", "month", "depth_stratum"], as_index=False).agg(
        profile_zone_mgl_median=("do_mgl", "median"),
        profile_n_sites=("canonical_site", "nunique"),
    )
    diag_mo = logger_monthly[logger_monthly["depth_stratum"].isin(["5-15m", ">15m"])].merge(
        prof_zm, on=["zone", "year", "month", "depth_stratum"], how="inner"
    )
    diag_mo["comparison_type"] = "zone_month_median"
    diag_mo["date"] = pd.NaT
    diag_mo["diff_logger_minus_profile_mgl"] = (diag_mo["do_mgl_median"] - diag_mo["profile_zone_mgl_median"]).round(3)

    # Same-day WHA cast comparisons on overlapping dates (e.g. 2019-04-27 WH2/WHN @ 9-11m vs WHA 10m logger)
    daily_all = pd.concat(daily_parts, ignore_index=True)
    s_d10 = sonde_clean[(sonde_clean["depth_m"] >= 9.0) & (sonde_clean["depth_m"] <= 11.0)].groupby(
        ["zone", "date"], as_index=False
    ).agg(profile_zone_mgl_median=("do_mgl", "median"), profile_n_sites=("canonical_site", "nunique"))
    s_d10["depth_label"] = "10m"
    same_day = daily_all.merge(s_d10, on=["zone", "date", "depth_label"], how="inner")
    same_day["year"] = same_day["date"].dt.year
    same_day["month"] = same_day["date"].dt.month
    same_day["comparison_type"] = "same_day_9_11m_cast"
    same_day["do_mgl_median"] = same_day["logger_do_mgl_median"].round(3)
    same_day["do_mgl_q10"] = same_day["logger_do_mgl_q10"].round(3)
    same_day["do_mgl_q90"] = same_day["logger_do_mgl_q90"].round(3)
    same_day["n_obs"] = same_day["logger_n_obs"]
    same_day["diff_logger_minus_profile_mgl"] = (same_day["do_mgl_median"] - same_day["profile_zone_mgl_median"]).round(3)

    diag_cols = [
        "comparison_type", "site", "zone", "depth_label", "depth_stratum",
        "year", "month", "date", "do_mgl_median", "do_mgl_q10", "do_mgl_q90",
        "profile_zone_mgl_median", "profile_n_sites", "diff_logger_minus_profile_mgl", "n_obs",
    ]
    diag_df = pd.concat([diag_mo[diag_cols], same_day[diag_cols]], ignore_index=True)
    diag_df["date"] = diag_df["date"].apply(lambda d: "" if pd.isna(d) else str(d.date()))
    diag_df = diag_df.sort_values(["comparison_type", "site", "depth_label", "year", "month", "date"])
    return logger_monthly, diag_df


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    temp_df, qc_temp, coord_lookup = load_temp_data()
    bemp_df, qc_bemp = load_bemp_do()
    for _, r in bemp_df[["site_code", "lat", "lon"]].drop_duplicates().iterrows():
        coord_lookup.setdefault(r["site_code"], (float(r["lat"]), float(r["lon"])))

    sonde_df, qc_sonde = load_aug2024_sonde(coord_lookup)
    epa_df, qc_epa = load_epa_do(coord_lookup)

    epa_to_bemp = {"WH1": "BEMP-MH11", "WH2": "BEMP-MH10", "WHN": "BEMP-MH9", "GR2": "BEMP-MH17"}
    epa_df["canonical_site"] = epa_df["site_code"].map(lambda c: epa_to_bemp.get(c, c))
    bemp_df["canonical_site"] = bemp_df["site_code"]
    temp_df["canonical_site"] = temp_df["site_code"]

    for frame in (bemp_df, epa_df, temp_df, sonde_df):
        mapped = frame.apply(lambda r: assign_zone_from_coords(r["lat"], r["canonical_site"]), axis=1)
        frame["zone"] = [m[0] for m in mapped]
        frame["mapping_basis"] = [m[1] for m in mapped]

    # Verify Aug 2024 sonde coverage invariants (154/154 months Oct 2011-Jul 2024, 14/14 stations, 1,386 zone x mo x depth)
    sonde_ym = set(zip(sonde_df["year"], sonde_df["month"]))
    expected_154 = set((p.year, p.month) for p in pd.period_range("2011-10", "2024-07", freq="M"))
    assert sonde_ym == expected_154, f"Missing sonde months: {expected_154 - sonde_ym}"
    assert sonde_df["canonical_site"].nunique() == 14
    sonde_zmd = sonde_df[["zone", "year", "month", "depth_stratum"]].drop_duplicates()
    assert len(sonde_zmd) == 1386, f"Expected 1,386 zone x month x depth cells, got {len(sonde_zmd)}"
    assert (2021, 8) in sonde_ym and (2021, 9) in sonde_ym and ((sonde_df["year"] == 2023) & (sonde_df["month"] == 5)).any()

    # Profile-level medians (site x date x depth_stratum)
    temp_prof = temp_df.groupby(["canonical_site", "date", "depth_stratum"], as_index=False)["temp_c"].median()
    sonde_prof = sonde_df.groupby(
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False
    ).agg(
        do_sonde_pct=("do_pct", "median"),
        do_sonde_mgl=("do_mgl", "median"),
        sal_sonde_ppt=("sal_ppt", "median"),
        temp_sonde_c=("temp_c", "median"),
        n_obs=("do_pct", "count"),
    )

    bemp_prof = bemp_df.groupby(
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False
    ).agg(do_bemp_mgl=("do_mgl", "median"), n_obs=("do_mgl", "count"))
    bemp_prof = bemp_prof.merge(temp_prof, on=["canonical_site", "date", "depth_stratum"], how="left")
    clim_t = temp_prof.assign(month=pd.to_datetime(temp_prof["date"]).dt.month).groupby(["month", "depth_stratum"])["temp_c"].median()
    miss_t = bemp_prof["temp_c"].isna()
    if miss_t.any():
        bemp_prof.loc[miss_t, "temp_c"] = [
            clim_t.get((m, ds), 14.5) for m, ds in zip(bemp_prof.loc[miss_t, "month"], bemp_prof.loc[miss_t, "depth_stratum"])
        ]

    # Calibrate zone x depth effective salinity (PSU) & conversion uncertainty SD directly against Aug 2024 sonde profiles!
    ov_sonde = bemp_prof.merge(
        sonde_prof[["canonical_site", "date", "depth_stratum", "do_sonde_pct", "sal_sonde_ppt", "temp_sonde_c"]],
        on=["canonical_site", "date", "depth_stratum"],
        how="inner",
    ).dropna(subset=["do_bemp_mgl", "do_sonde_pct", "temp_c"])

    zone_depth_sal: dict[tuple[str, str], float] = {}
    zone_depth_se: dict[tuple[str, str], float] = {}
    for z in ["MH_TableHead", "MH_SwanBasin", "MH_WHA"]:
        for ds in ["0-5m", "5-15m", ">15m"]:
            sub = ov_sonde[(ov_sonde["zone"] == z) & (ov_sonde["depth_stratum"] == ds)]
            s_est = float(sub["sal_sonde_ppt"].median())
            pred = 100.0 * sub["do_bemp_mgl"].to_numpy() / benson_krause_do_sat_mgl(sub["temp_c"].to_numpy(), s_est)
            rmse = float(np.sqrt(np.mean((pred - sub["do_sonde_pct"].to_numpy()) ** 2)))
            zone_depth_sal[(z, ds)] = s_est
            zone_depth_se[(z, ds)] = rmse

    bemp_prof["sal_ref_psu"] = [zone_depth_sal[(z, ds)] for z, ds in zip(bemp_prof["zone"], bemp_prof["depth_stratum"])]
    bemp_prof["conv_se_pct"] = [zone_depth_se[(z, ds)] for z, ds in zip(bemp_prof["zone"], bemp_prof["depth_stratum"])]
    bemp_prof["do_bemp_pct_est"] = (
        100.0 * bemp_prof["do_bemp_mgl"] / benson_krause_do_sat_mgl(bemp_prof["temp_c"].to_numpy(), bemp_prof["sal_ref_psu"].to_numpy())
    ).clip(0.0, 140.0)

    epa_prof = epa_df.groupby(
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False
    ).agg(do_epa_pct=("do_pct", "median"), do_epa_mgl=("do_mgl", "median"), n_obs=("date", "count"))

    # QC Diagnostic check: EPA 2022 vs 2024 Cool diagnostic (note EPA 150426 matches >+25/+32 pp)
    sub2224 = epa_prof[epa_prof["do_epa_pct"].notna() & epa_prof["year"].isin([2022, 2024]) & epa_prof["month"].isin([5, 6, 7, 8, 9, 10])]
    sm2224 = sub2224.groupby(["canonical_site", "year", "month", "depth_stratum"], as_index=False)["do_epa_pct"].median()
    piv = sm2224.pivot(index=["canonical_site", "month", "depth_stratum"], columns="year", values="do_epa_pct").dropna()
    piv["diff"] = piv[2024] - piv[2022]
    assert (piv.xs(">15m", level="depth_stratum")["diff"] > 0).all()

    # --- 1. Emit site mapping ---
    site_rows = []
    seen = set()
    for ds_name, fr in [("BEMP_DO", bemp_df), ("BEMP_SONDE_AUG24", sonde_df), ("EPA_DO", epa_df), ("BEMP_EPA_TEMP", temp_df)]:
        g = fr.groupby(["canonical_site", "zone", "mapping_basis"], as_index=False).agg(
            latitude=("lat", "first"), longitude=("lon", "first"),
            min_date=("date", "min"), max_date=("date", "max"),
            max_depth_m=("depth_m", "max"), n_obs=("depth_m", "count"),
        )
        for _, r in g.iterrows():
            key = (ds_name, r["canonical_site"])
            if key in seen:
                continue
            seen.add(key)
            site_rows.append({
                "dataset": ds_name,
                "site_code": r["canonical_site"],
                "canonical_site": r["canonical_site"],
                "site_name": r["canonical_site"],
                "zone": r["zone"],
                "latitude": round(float(r["latitude"]), 6) if pd.notna(r["latitude"]) else "",
                "longitude": round(float(r["longitude"]), 6) if pd.notna(r["longitude"]) else "",
                "min_date": str(r["min_date"].date()),
                "max_date": str(r["max_date"].date()),
                "max_depth_m": round(float(r["max_depth_m"]), 2),
                "n_obs": int(r["n_obs"]),
                "mapping_basis": r["mapping_basis"],
            })
    pd.DataFrame(site_rows).sort_values(["dataset", "zone", "site_code"]).to_csv(DATA_DIR / "epa-bemp-site-mapping.csv", index=False)

    # --- 2. Emit upgraded monthly DO summary (Sonde % sat primary Oct 2011-Jul 2024!) ---
    def q25(s):
        v = s.dropna()
        return float(np.percentile(v, 25)) if len(v) else np.nan
    def q75(s):
        v = s.dropna()
        return float(np.percentile(v, 75)) if len(v) else np.nan

    def agg_do_zone(sub_sonde: pd.DataFrame, sub_epa: pd.DataFrame, sub_bemp: pd.DataFrame, zone_label: str) -> pd.DataFrame:
        sg = sub_sonde.groupby(["year", "month", "depth_stratum"], as_index=False).agg(
            do_sonde_pct_median=("do_sonde_pct", "median"),
            do_sonde_pct_iqr=("do_sonde_pct", lambda s: q75(s) - q25(s)),
            sal_sonde_ppt_median=("sal_sonde_ppt", "median"),
            n_profiles_sonde=("canonical_site", "count"),
            n_sites_sonde=("canonical_site", "nunique"),
        )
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
            conv_se_pct=("conv_se_pct", "median"),
            n_profiles_bemp=("canonical_site", "count"),
            n_sites_bemp=("canonical_site", "nunique"),
        )
        m = sg.merge(eg, on=["year", "month", "depth_stratum"], how="outer")
        m = m.merge(bg, on=["year", "month", "depth_stratum"], how="outer")
        m["zone"] = zone_label
        return m

    zones_do = [agg_do_zone(sonde_prof, epa_prof, bemp_prof, "Harbour_All")]
    for z in ["MH_TableHead", "MH_SwanBasin", "MH_WHA"]:
        zones_do.append(agg_do_zone(
            sonde_prof[sonde_prof["zone"] == z],
            epa_prof[epa_prof["zone"] == z],
            bemp_prof[bemp_prof["zone"] == z],
            z,
        ))
    do_monthly = pd.concat(zones_do, ignore_index=True)

    # Primary saturation precedence:
    # 1) Direct Aug 2024 BEMP Sonde ODOsat (%) wherever observed (Oct 2011 - Jul 2024, 154/154 months!)
    # 2) Direct EPA % sat (1993 - Sep 2011, and WHA Aug 2024 - Mar 2026)
    # 3) Zone x depth salinity-calibrated Benson-Krause BEMP conversion (post-Jul 2024 non-WHA)
    has_sonde = do_monthly["do_sonde_pct_median"].notna()
    has_epa = do_monthly["do_epa_pct_median"].notna()
    has_bemp = do_monthly["do_bemp_pct_est_median"].notna()
    use_epa = (~has_sonde) & has_epa & ((do_monthly["zone"] == "MH_WHA") | (~has_bemp) | (do_monthly["n_sites_epa"].fillna(0) >= do_monthly["n_sites_bemp"].fillna(0)))

    do_monthly["do_pct_fused"] = np.where(
        has_sonde, do_monthly["do_sonde_pct_median"],
        np.where(use_epa, do_monthly["do_epa_pct_median"], do_monthly["do_bemp_pct_est_median"])
    )
    do_monthly["do_pct_conversion_se"] = np.where(
        has_sonde | use_epa, 0.0, do_monthly["conv_se_pct"].fillna(2.5)
    )
    do_monthly["primary_sat_source"] = np.where(
        has_sonde, "direct_sonde_odosat_aug2024",
        np.where(use_epa, "direct_epa_pct_150426",
                 np.where(has_bemp, "bemp_bk_zone_depth_calibrated", "missing"))
    )
    do_monthly["data_tier"] = np.where(
        has_sonde, "empirical_sonde_direct",
        np.where(use_epa, "empirical_epa_direct",
                 np.where(has_bemp, "empirical_bemp_bk_zone_calibrated", "gap_missing"))
    )
    for col in ["n_profiles_sonde", "n_sites_sonde", "n_profiles_epa", "n_sites_epa", "n_profiles_bemp", "n_sites_bemp"]:
        do_monthly[col] = do_monthly[col].fillna(0).astype(int)
    for col in ["do_pct_fused", "do_pct_conversion_se", "do_sonde_pct_median", "do_sonde_pct_iqr", "sal_sonde_ppt_median",
                "do_epa_pct_median", "do_epa_pct_iqr", "do_epa_mgl_median",
                "do_bemp_mgl_median", "do_bemp_mgl_iqr", "do_bemp_pct_est_median"]:
        do_monthly[col] = do_monthly[col].round(3)

    do_cols = [
        "zone", "year", "month", "depth_stratum",
        "do_pct_fused", "do_pct_conversion_se", "primary_sat_source",
        "do_sonde_pct_median", "do_sonde_pct_iqr", "sal_sonde_ppt_median",
        "do_epa_pct_median", "do_epa_pct_iqr", "do_epa_mgl_median",
        "do_bemp_mgl_median", "do_bemp_mgl_iqr", "do_bemp_pct_est_median",
        "n_profiles_sonde", "n_sites_sonde", "n_profiles_epa", "n_sites_epa", "n_profiles_bemp", "n_sites_bemp", "data_tier",
    ]
    do_monthly = do_monthly[do_cols].sort_values(["zone", "year", "month", "depth_stratum"])
    do_monthly.to_csv(DATA_DIR / "historical-do-monthly.csv", index=False)

    # --- 3. Emit monthly water temperature summary (merging sonde temp + water-temp book) ---
    s_temp = sonde_prof.dropna(subset=["temp_sonde_c"]).rename(columns={"temp_sonde_c": "temp_c"})[
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum", "temp_c"]
    ]
    w_temp = temp_df.groupby(["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False)["temp_c"].median()
    t_comb = pd.concat([w_temp, s_temp], ignore_index=True).groupby(
        ["canonical_site", "zone", "year", "month", "date", "depth_stratum"], as_index=False
    )["temp_c"].median()

    t_parts = []
    for z in ["Harbour_All", "MH_TableHead", "MH_SwanBasin", "MH_WHA"]:
        sub = t_comb if z == "Harbour_All" else t_comb[t_comb["zone"] == z]
        tg = sub.groupby(["year", "month", "depth_stratum"], as_index=False).agg(
            temp_c_median=("temp_c", "median"),
            temp_c_q25=("temp_c", q25),
            temp_c_q75=("temp_c", q75),
            n_profiles=("canonical_site", "count"),
            n_sites=("canonical_site", "nunique"),
        )
        tg["temp_c_iqr"] = (tg["temp_c_q75"] - tg["temp_c_q25"]).round(3)
        tg["temp_c_median"] = tg["temp_c_median"].round(3)
        tg["zone"] = z
        tg["data_tier"] = "empirical_bemp_epa_sonde_temp"
        t_parts.append(tg[["zone", "year", "month", "depth_stratum", "temp_c_median", "temp_c_iqr", "n_profiles", "n_sites", "data_tier"]])
    temp_monthly = pd.concat(t_parts, ignore_index=True).sort_values(["zone", "year", "month", "depth_stratum"])
    temp_monthly.to_csv(DATA_DIR / "historical-temp-monthly.csv", index=False)

    # --- 4. Emit monthly forcing grid Oct 2011 - Dec 2025 (historical-forcing-monthly-2011-2025.csv) ---
    # Complete balanced grid over (4 zones x 171 months x 3 strata = 2,052 rows)
    grid_rows = []
    ym_grid = pd.period_range("2011-10", "2025-12", freq="M")
    for z in ["Harbour_All", "MH_TableHead", "MH_SwanBasin", "MH_WHA"]:
        for per in ym_grid:
            for ds in ["0-5m", "5-15m", ">15m"]:
                grid_rows.append({"zone": z, "year": per.year, "month": per.month, "depth_stratum": ds})
    mf = pd.DataFrame(grid_rows).merge(
        do_monthly[["zone", "year", "month", "depth_stratum", "do_pct_fused", "do_pct_conversion_se", "primary_sat_source", "data_tier"]],
        on=["zone", "year", "month", "depth_stratum"],
        how="left",
    ).merge(
        temp_monthly[["zone", "year", "month", "depth_stratum", "temp_c_median"]],
        on=["zone", "year", "month", "depth_stratum"],
        how="left",
    )
    # Fill any rare missing temp in Dec 2025 using Harbour_All / zone-month climatology
    t_clim = temp_monthly.groupby(["zone", "month", "depth_stratum"])["temp_c_median"].median().to_dict()
    for i, r in mf[mf["temp_c_median"].isna()].iterrows():
        mf.at[i, "temp_c_median"] = round(float(t_clim.get((r["zone"], r["month"], r["depth_stratum"]), 14.5)), 3)

    # Proxy rates interpolated between operating milestones (Ross et al. 2026).
    # Historical DO already reflects any exposure, so these are annotations.
    def monthly_mhop_tpd(yr: int, mo: int) -> float:
        if yr == 2024 and mo == 2:
            return 0.18 # Stage 1 Feb 20-27 ~0.75 t/d over 8/29 days
        if yr == 2024 and mo == 4:
            return 0.72 # Stage 2 Apr 17-30 ~1.5 t/d average over 14/30 days
        if yr == 2024 and mo == 5:
            return 2.15 # Stage 2 May 1-28 rising to 3.0 t/d
        if yr == 2024 and mo == 8:
            return 1.60 # August storm-aborted 3-wk trial 2.0-3.0 t/d
        if yr == 2024 and mo == 10:
            return 2.08 # Stage 3 start Oct 15-31 ~3.8 t/d over 17/31 days
        if yr == 2024 and mo in (11, 12):
            return 3.80 # Stage 3 Nov-Dec continuous ~3.8 t/d
        if yr == 2025 and mo in (1, 2, 3, 4):
            return 0.75 # Intermittent Jan-Apr ops (incl. April 2-wk 25m wheel trial)
        if yr == 2025 and mo in (5, 6):
            return 0.50 # Intermittent pre-stabilisation
        if yr == 2025 and mo == 7:
            return 3.05 # Stabilised 5 Jul 2025 at ~3.5 t/d (27/31 days continuous)
        if yr == 2025 and mo >= 8:
            return 3.50 # Continuous ~3.5 t/d Aug-Dec 2025
        return 0.0

    mf["mhop_injected_tpd"] = [monthly_mhop_tpd(int(y), int(m)) for y, m in zip(mf["year"], mf["month"])]
    mf["gillnet_mort_annual"] = np.where(
        (mf["year"] < 2023) | ((mf["year"] == 2023) & (mf["month"] < 11)), 0.02,
        np.where((mf["year"] == 2023) | ((mf["year"] == 2024) & (mf["month"] < 11)), 0.01, 0.002)
    )
    mf["acute_event_flag"] = np.where((mf["year"] == 2019) & (mf["month"].isin([1, 2, 3, 4])), "2019_telemetry_warm_event", "none")
    mf.to_csv(DATA_DIR / "historical-forcing-monthly-2011-2025.csv", index=False)

    # --- 5. Emit deterministic idempotent data/historical-forcing-2005-2025.csv from immutable skeleton ---
    frc = base_forcing_skeleton()
    sonde_s = sonde_prof.rename(columns={"do_sonde_pct": "pct_val"})[["canonical_site", "date", "year", "month", "depth_stratum", "pct_val"]].copy()
    sonde_s["do_bemp_mgl"] = sonde_prof["do_sonde_mgl"]
    bemp_s = bemp_prof.rename(columns={"do_bemp_pct_est": "pct_val"})[["canonical_site", "date", "year", "month", "depth_stratum", "pct_val", "do_bemp_mgl"]]
    epa_s = epa_prof.rename(columns={"do_epa_pct": "pct_val"})[["canonical_site", "date", "year", "month", "depth_stratum", "pct_val"]].copy()
    epa_s["do_bemp_mgl"] = np.nan

    # Precedence per (canonical_site, date, depth_stratum): sonde > bemp_bk > epa_only
    sonde_keys = set(zip(sonde_s["canonical_site"], sonde_s["date"], sonde_s["depth_stratum"]))
    bemp_only = bemp_s[[(c, d, s) not in sonde_keys for c, d, s in zip(bemp_s["canonical_site"], bemp_s["date"], bemp_s["depth_stratum"])]]
    cov_keys = sonde_keys | set(zip(bemp_only["canonical_site"], bemp_only["date"], bemp_only["depth_stratum"]))
    epa_only = epa_s[[(c, d, s) not in cov_keys for c, d, s in zip(epa_s["canonical_site"], epa_s["date"], epa_s["depth_stratum"])]]
    all_prof = pd.concat([sonde_s, bemp_only, epa_only], ignore_index=True)

    all_prof["wy"] = [water_year_season(y, m)[0] for y, m in zip(all_prof["year"], all_prof["month"])]
    all_prof["seas"] = [water_year_season(y, m)[1] for y, m in zip(all_prof["year"], all_prof["month"])]
    t_comb["wy"] = [water_year_season(y, m)[0] for y, m in zip(t_comb["year"], t_comb["month"])]
    t_comb["seas"] = [water_year_season(y, m)[1] for y, m in zip(t_comb["year"], t_comb["month"])]

    site_seas = all_prof.groupby(["wy", "seas", "depth_stratum", "canonical_site"], as_index=False).agg(
        pct_site=("pct_val", "median"), mgl_site=("do_bemp_mgl", "median"), n_prof=("pct_val", "count")
    )
    harb_seas = site_seas.groupby(["wy", "seas", "depth_stratum"], as_index=False).agg(
        pct_med=("pct_site", "median"), mgl_med=("mgl_site", "median"), n_profiles=("n_prof", "sum")
    )
    temp_seas = t_comb.groupby(["wy", "seas", "depth_stratum", "canonical_site"], as_index=False)["temp_c"].median().groupby(
        ["wy", "seas", "depth_stratum"], as_index=False
    )["temp_c"].median()

    do_lk = {(int(r["wy"]), str(r["seas"]), str(r["depth_stratum"])): r for _, r in harb_seas.iterrows()}
    tp_lk = {(int(r["wy"]), str(r["seas"]), str(r["depth_stratum"])): float(r["temp_c"]) for _, r in temp_seas.iterrows()}

    extra_cols = {k: [] for k in [
        "do_emp_shallow_pct", "do_emp_mid_pct", "do_emp_deep_pct",
        "do_bemp_mid_mgl", "do_bemp_deep_mgl", "temp_emp_deep_c",
        "n_do_profiles_mid", "n_do_profiles_deep", "do_data_tier", "temp_data_tier",
    ]}
    for idx, row in frc.iterrows():
        yr, seas = int(row["year"]), str(row["season"])
        r_sh, r_md, r_dp = do_lk.get((yr, seas, "0-5m")), do_lk.get((yr, seas, "5-15m")), do_lk.get((yr, seas, ">15m"))
        t_dp = tp_lk.get((yr, seas, ">15m"))
        sh_v = round(float(r_sh["pct_med"]), 2) if r_sh is not None else np.nan
        md_v = round(float(r_md["pct_med"]), 2) if r_md is not None else np.nan
        dp_v = round(float(r_dp["pct_med"]), 2) if r_dp is not None else np.nan
        mgl_m = round(float(r_md["mgl_med"]), 3) if r_md is not None and pd.notna(r_md["mgl_med"]) else np.nan
        mgl_d = round(float(r_dp["mgl_med"]), 3) if r_dp is not None and pd.notna(r_dp["mgl_med"]) else np.nan
        n_pm = int(r_md["n_profiles"]) if r_md is not None else 0
        n_pd = int(r_dp["n_profiles"]) if r_dp is not None else 0

        extra_cols["do_emp_shallow_pct"].append(sh_v)
        extra_cols["do_emp_mid_pct"].append(md_v)
        extra_cols["do_emp_deep_pct"].append(dp_v)
        extra_cols["do_bemp_mid_mgl"].append(mgl_m)
        extra_cols["do_bemp_deep_mgl"].append(mgl_d)
        extra_cols["temp_emp_deep_c"].append(round(t_dp, 2) if t_dp is not None else np.nan)
        extra_cols["n_do_profiles_mid"].append(n_pm)
        extra_cols["n_do_profiles_deep"].append(n_pd)

        if pd.notna(md_v) and pd.notna(dp_v):
            frc.at[idx, "do_regime_mid_pct"] = md_v
            frc.at[idx, "do_regime_deep_pct"] = dp_v
            do_tier = "empirical_sonde_bemp" if (yr >= 2012 or (yr == 2011 and seas == "cool")) else "empirical_epa_sparse"
        else:
            do_tier = "reconstructed_proxy_gap"
        extra_cols["do_data_tier"].append(do_tier)
        if t_dp is not None:
            frc.at[idx, "temp_anomaly_c"] = round(t_dp - 15.0, 3)
            extra_cols["temp_data_tier"].append("empirical_bemp_epa_sonde_temp")
        else:
            extra_cols["temp_data_tier"].append("reconstructed_proxy_gap")
        if yr >= 2024:
            months = pd.period_range(row["period_start"], periods=6, freq="M")
            rates = [monthly_mhop_tpd(m.year, m.month) for m in months]
            days = [calendar.monthrange(m.year, m.month)[1] for m in months]
            frc.at[idx, "mhop_injected_tpd"] = round(float(np.average(rates, weights=days)), 4)
            frc.at[idx, "notes"] = f"{row['notes']} | MHOP day-weighted monthly proxy, intermittent output uncertain"
        frc.at[idx, "data_tier"] = ("empirical_reported" if "empirical" in do_tier else "reconstructed_proxy") + ";policy_milestone_dated"
        frc.at[idx, "source"] = "EPA Tasmania Aug 2024 Sonde & 2025-2026 REMI; Ross et al. (2026); NRE Tas (2024); Woolley et al. (2026)"

    for k, vals in extra_cols.items():
        frc[k] = vals
    frc.to_csv(FORCING_CSV, index=False)

    # --- 6. Ingest 6 logger strings & emit logger-vs-profile diagnostics ---
    logger_monthly, logger_diag = ingest_logger_archive(sonde_df)
    logger_monthly.to_csv(DATA_DIR / "historical-logger-monthly.csv", index=False)
    logger_diag.to_csv(DATA_DIR / "logger-vs-profile-diagnostics.csv", index=False)

    print("=== PHASE 3C.1 EMPIRICAL INGESTION SUMMARY ===")
    print("QC Aug 2024 Sonde (14 stations, Oct11-Jul24):", qc_sonde)
    print("Zone x depth calibrated salinities (PSU):", {k: round(v, 2) for k, v in zone_depth_sal.items()})
    print("Zone x depth Benson-Krause conversion RMSE (% sat):", {k: round(v, 2) for k, v in zone_depth_se.items()})
    print("Monthly forcing rows:", len(mf), "| Logger monthly rows:", len(logger_monthly), "| Logger-profile diag rows:", len(logger_diag))
    print("File sizes (KB):", {p.name: round(p.stat().st_size / 1024, 1) for p in [
        DATA_DIR / "epa-bemp-site-mapping.csv",
        DATA_DIR / "historical-do-monthly.csv",
        DATA_DIR / "historical-temp-monthly.csv",
        FORCING_CSV,
        DATA_DIR / "historical-forcing-monthly-2011-2025.csv",
        DATA_DIR / "historical-logger-monthly.csv",
        DATA_DIR / "logger-vs-profile-diagnostics.csv",
    ]})


if __name__ == "__main__":
    main()
