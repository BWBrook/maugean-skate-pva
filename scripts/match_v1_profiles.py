#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5", "pandas==3.1.2", "openpyxl==3.1.5"]
# ///
"""Check the monthly aggregates and compare depths at the same monitoring stations.

Uses the checksum-pinned sonde workbook only. No download, locations or
individual readings in the output. Run with --export to save the tables.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd

from check_public_sources import check
from ingest_epa_bemp_data import BEMP_SONDE_AUG24_XLSX, load_aug2024_sonde

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
OUT = ROOT / "docs" / "evidence" / "v1-oxygen"
KEYS = ["year", "month", "zone", "depth_stratum"]


def load():
    with (DATA / "source-manifest.csv").open() as src:
        (manifest,) = [r for r in csv.DictReader(src) if r["role"] == "sonde"]
    assert manifest["filename"] == BEMP_SONDE_AUG24_XLSX.name
    check(BEMP_SONDE_AUG24_XLSX, manifest["sha256"])
    stations = pd.read_csv(DATA / "epa-bemp-site-mapping.csv")
    stations = stations.query("dataset == 'BEMP_SONDE_AUG24'").set_index("canonical_site")
    assert stations.index.is_unique and len(stations) == 14
    # The public station table already provides the V1 zone for each code.
    raw, _ = load_aug2024_sonde({})
    raw["zone"] = raw.canonical_site.map(stations.zone)
    assert not raw.zone.isna().any() and len(raw) == 145349
    raw = raw.query("2012 <= year <= 2023").copy()
    # Reproduce every published zone x depth value from individual casts.
    casts = raw.groupby(KEYS + ["canonical_site", "date"]).do_pct.median()
    summary = casts.groupby(KEYS).median().sort_index()
    recorded = pd.read_csv(DATA / "historical-forcing-monthly-2011-2025.csv")
    target = recorded.query("2012 <= year <= 2023 and zone != 'Harbour_All'").set_index(KEYS)
    assert len(target) == 144 * 9 and target.index.is_unique
    assert target.primary_sat_source.eq("direct_sonde_odosat_aug2024").all()
    assert target.mhop_injected_tpd.eq(0).all()
    assert summary.index.equals(target.sort_index().index)
    err = abs(summary - target.do_pct_fused).max()
    print(f"Checked {len(target)} zone-month values across three layers. Max gap {err:.6g} pp.")
    assert err < 5.001e-4 and (summary.round(3) == target.sort_index().do_pct_fused).all()
    return raw, stations


def matched(raw, stations, deep, broad=False, monthly=False):
    """Median in two fixed depth bands, then median of the same stations at each depth."""
    sites = stations.index[stations.max_depth_m >= deep + 1]
    assert len(sites) == 6 and set(stations.zone[sites]) == set(stations.zone)
    a = raw[raw.canonical_site.isin(sites)]
    bands = {}
    for name, depth, label in [("mid", 10, "5-15m"), ("deep", deep, ">15m")]:
        mask = a.depth_stratum == label if broad else a.depth_m.between(depth - 1, depth + 1)
        bands[name] = a[mask].groupby(["date", "zone", "canonical_site"]).do_pct.median()
    paired = pd.concat(bands, axis=1).dropna()
    if monthly:
        records = paired.reset_index()
        records["date"] = records.date.dt.to_period("M").dt.start_time
        paired = records.groupby(["date", "zone", "canonical_site"]).median()
    # Retain dates or months with all six stations at both depths.
    by_date = paired.groupby("date").size()
    complete = paired[paired.index.get_level_values("date").isin(by_date.index[by_date == len(sites)])]
    assert not complete.empty and len(complete) == len(sites) * (by_date == len(sites)).sum()
    zone = complete.groupby(["date", "zone"]).agg(
        mid_pct=("mid", "median"), deep_pct=("deep", "median"), n_sites=("mid", "size")
    ).reset_index()
    assert zone.groupby("date").size().eq(3).all()
    assert zone.groupby("zone").n_sites.nunique().eq(1).all()
    zone["n_mid"] = zone.pop("n_sites")
    zone["n_deep"] = zone.n_mid
    zone["band"] = "layers" if broad else f"10m_{deep}m"
    zone["period"] = "month" if monthly else "day"
    print(f"{zone.band.iat[0]}, {len(sites)} fixed stations, {len(zone)//3} complete {zone.period.iat[0]}s, "
          f"{zone.date.dt.to_period('M').nunique()} months.")
    return zone


def all_stations(raw, days):
    # Retain all available stations at each depth on the same dates.
    # The difference from the six-station broad layers isolates coverage.
    a = raw[raw.date.isin(days) & (raw.depth_m > 5)]
    casts = a.groupby(["date", "zone", "depth_stratum", "canonical_site"]).do_pct.median()
    grouped = casts.groupby(["date", "zone", "depth_stratum"])
    stats = pd.concat([grouped.median().unstack(), grouped.size().unstack()], axis=1)
    assert list(stats.columns) == ["5-15m", ">15m"] * 2
    stats.columns = ["mid_pct", "deep_pct", "n_mid", "n_deep"]
    assert len(stats) == 3 * len(days) and stats.notna().all().all()
    return stats.reset_index().assign(band="available", period="day")


def support_panels(raw, stations):
    """Separate station weighting, daily pairing and the fixed-site filter."""
    sample = raw[(raw.year >= 2014) & (raw.depth_m > 5)]
    by = ["date", "zone", "canonical_site", "depth_stratum"]
    cast = sample.groupby(by).do_pct.median().unstack()
    cast = cast.rename(columns={"5-15m": "mid_pct", ">15m": "deep_pct"}).reset_index()
    cast["period"] = cast.date.dt.to_period("M").dt.start_time
    fields = ["mid_pct", "deep_pct"]

    def aggregate(frame, panel, pooled=False):
        if not pooled:
            frame = frame.groupby(["period", "zone", "canonical_site"])[fields].median().reset_index()
        grouped = frame.groupby(["period", "zone"])[fields]
        n = grouped.count().rename(columns={"mid_pct": "n_mid", "deep_pct": "n_deep"})
        out = pd.concat([grouped.median(), n], axis=1).reset_index().rename(columns={"period": "date"})
        assert out[fields].notna().all().all() and out.date.nunique() == 120
        assert out.groupby("zone").size().eq(120).all()
        return out.assign(panel=panel)

    paired = cast.dropna(subset=fields)
    sites = stations.index[stations.max_depth_m >= 21]
    complete = paired[paired.canonical_site.isin(sites)]
    table = sorted(stations.loc[sites].query("zone == 'MH_TableHead'").index,
                   key=lambda code: int(code.split("MH")[1]))
    assert len(table) == 4
    panels = [aggregate(cast, "pooled", pooled=True),
              aggregate(cast, "station"), aggregate(paired, "paired"),
              aggregate(complete, "fixed")]
    for i, site in enumerate(table, 1):
        panels.append(aggregate(complete[complete.canonical_site == site], f"th{i}"))
    support = pd.concat(panels, ignore_index=True)
    assert len(support) == 1920 and not support.duplicated(["panel", "date", "zone"]).any()
    print("Available station months per layer")
    print(support.groupby(["panel", "zone"])[["n_mid", "n_deep"]].sum())
    return support


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", action="store_true")
    args = parser.parse_args()
    raw, stations = load()
    result = pd.concat([matched(raw, stations, d, broad=b, monthly=m) for m in (False, True)
                        for d, b in [(20, True), (20, False), (25, False)]], ignore_index=True)
    days = result[result.period == "day"].date.unique()
    result = pd.concat([result, all_stations(raw, days)], ignore_index=True)
    assert np.isfinite(result[["mid_pct", "deep_pct"]]).all().all()
    support = support_panels(raw, stations)
    for frame, name in [(result, "matched-profiles"), (support, "sampling-support")]:
        output = frame.to_csv(index=False, date_format="%Y-%m-%d", float_format="%.6f")
        path = OUT / f"{name}.csv"
        if args.export:
            OUT.mkdir(exist_ok=True, parents=True)
            if not path.exists():
                path.write_text(output)
        if not path.exists() or output != path.read_text():
            raise ValueError(f"Missing or changed public table for {name}")


if __name__ == "__main__":
    main()
