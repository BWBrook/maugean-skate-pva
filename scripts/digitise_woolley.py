#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = ["numpy==2.5.5"]
# ///
"""Recover public binned summaries from Woolley, Moreno & Semmens (2026).

Use uv run scripts/digitise_woolley.py after placing the original monitoring
report in data-raw/epa/. Requires Poppler. No images are distributed.
"""
import csv
import hashlib
from pathlib import Path
import subprocess
import tempfile
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PDF = ROOT / "data-raw/epa/woolley_2026_monitoring.pdf"
DATA = ROOT / "data"
YEARS = [2014, 2021, 2022, 2023, 2024, 2025]
TOTALS = [163, 45, 25, 57, 102, 105]
SEX_N = [(72, 89), (19, 25), (12, 12), (31, 19), (52, 47), (48, 56)]
JUV_N = [30, 1, 6, 10, 11, 8]
# Printed percentages in Figure 8, WHA and Table Head respectively.
PCT = np.array([(9, 68), (18, 71), (52, 24), (39, 53), (46, 51), (44, 45)])


def ppm(raw):
    header, shape, maxval, pixels = raw.split(b"\n", 3)
    assert header == b"P6" and maxval == b"255"
    width, height = map(int, shape.split())
    return np.frombuffer(pixels, np.uint8).reshape(height, width, 3)


def length_rows():
    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory) / "bars"
        subprocess.run(["pdfimages", "-f", "13", "-l", "13", PDF, prefix], check=True)
        chart = ppm(prefix.with_name("bars-000.ppm").read_bytes())
    assert chart.shape == (667, 1024, 3)
    # Rasters have a common TL axis (200 at x=79, 800 at x=827)
    # and 9.8 pixels per count. Sample the interior of each unit of
    # each overlapping bar, using a majority to withstand mean lines.
    centres = np.arange(200, 871, 10)
    x = np.rint(79 + 1.246 * (centres - 200)).astype(int)
    zero = [88.5, 196, 303.5, 410.5, 517.5, 624.5]
    for i, year in enumerate(YEARS):
        y = np.rint(zero[i] - 9.8 * (np.arange(1, 9) - .5)).astype(int)
        box = chart[y[:, None, None, None] + np.arange(-2, 3)[:, None],
                    x[None, :, None, None] + np.arange(-3, 4)]
        overlap = (box == [125, 189, 189]).all(axis=-1)
        unknown, possible = [], []
        for sex, colour, total in zip("FM", [[251, 186, 182], [127, 223, 225]], SEX_N[i]):
            visible = (((box == colour).all(axis=-1) | overlap).sum((2, 3)) > 15)
            assert (np.diff(visible.astype(int), axis=0) <= 0).all()
            counts = visible.sum(axis=0)
            missing = total - counts.sum()
            unknown.append(missing)
            for centre, count in zip(centres, counts):
                if count:
                    yield [year, sex, centre, count, "visible_10mm_bar"]
            if missing:
                yield [year, sex, "", missing, "unlocated_in_figure"]
            possible.append([counts[centres < 600].sum(), counts[centres <= 600].sum()])
        # The 600 mm bar straddles the paper's strict cutoff. Preserve the
        # printed juvenile percentage, without assigning fish to either side.
        assert unknown == [0, {2014: 9, 2025: 18}.get(year, 0)]
        lo, hi = np.sum(possible, axis=0)
        assert lo <= JUV_N[i] <= hi + sum(unknown)


def spatial_counts():
    raw = subprocess.check_output(["pdftoppm", "-f", "21", "-l", "21", "-singlefile",
                                   "-scale-to", "4040", PDF])
    panel = ppm(raw)
    x = []
    for i in reversed(range(6)):
        y = round((281.5 + i * 112) * 4040 / 2260)
        r, g, b = np.moveaxis(panel[y-4:y+5], -1, 0)
        centres = []
        for mask in [(r < 90) & (g > 119) & (b > 117), (r > 220) & (g < 150) & (b < 150)]:
            dots = np.flatnonzero(mask.sum(axis=0) >= 6)
            # Ignore isolated pixels from the percentage labels.
            runs = np.split(dots, np.where(np.diff(dots) > 1)[0] + 1)
            points = [run for run in runs if 10 <= len(run) <= 15]
            assert len(points) == 1
            centres.append(points[0].mean())
        x.append(centres)
    # Fit the horizontal scale using only labels with a unique integer
    # solution in 2021–23 and 2025. Keep 2014 and 2024 out of calibration.
    anchors = [1, 2, 3, 5]
    denom = np.array(TOTALS)[:, None]
    candidates = np.rint(PCT * denom / 100)
    for i in anchors:
        for pct in PCT[i]:
            assert np.sum(np.rint(100 * np.arange(TOTALS[i]+1) / TOTALS[i]) == pct) == 1
    scale, offset = np.polyfit((candidates / denom)[anchors].ravel(), np.array(x)[anchors].ravel(), 1)
    inferred = (np.array(x) - offset) / scale * denom
    result = np.rint(inferred).astype(int)
    assert np.max(abs(inferred - result)) < .15
    assert np.array_equal(np.rint(result * 100 / denom), PCT)
    return result


def seasonal_rows():
    """Figure 9. Locate the dot and both ends of each SE bar separately."""
    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory) / "season"
        subprocess.run(["pdfimages", "-f", "22", "-l", "22", PDF, prefix], check=True)
        chart = ppm(prefix.with_name("season-000.ppm").read_bytes())
    assert chart.shape == (924, 1025, 3)
    ticks = np.flatnonzero((chart[:, 41:44, 0] < 160).sum(1) >= 2)
    assert len(ticks) == 10 and (ticks[5:] - ticks[:5] == 443).all()
    black = (chart == 0).all(2)
    xs = np.array([[90, 166, 242, 319], [417, 493, 569, 645], [744, 820, 896, 972]])
    seasons = ["Summer", "Autumn", "Winter", "Spring"]
    for i, year in enumerate(YEARS):
        off = 443 * (i // 3)
        slope, zero = np.polyfit(ticks[:5] + off, [.4, .3, .2, .1, 0], 1)
        for season, x in zip(seasons, xs[i % 3]):
            ink = black[:, x-33:x+34].sum(1)
            ends = np.flatnonzero(ink[off+38:off+433] > 58) + off + 38
            if not len(ends):
                continue
            assert len(ends) == 2
            top, bottom = ends
            dot = np.flatnonzero(ink[top+1:bottom] >= 3) + top + 1
            assert len(dot) == 5 and abs(dot.mean() - ends.mean()) <= .5
            mean = zero + slope * dot.mean()
            se = -slope * (bottom - top) / 2
            yield [year, season, round(mean, 3), round(se, 3), "diagnostic_only_same_catches"]


def main():
    assert hashlib.sha256(PDF.read_bytes()).hexdigest() == "66252538fc330459e35d445b7a62b220502d215e40063a48acbef2948d106b43"
    bars = list(length_rows())
    counts = spatial_counts()
    seasonal = list(seasonal_rows())
    with (DATA / "historical-survey-effort.csv").open() as f:
        expected = [(int(s["year"]), season) for s in csv.DictReader(f)
                    for season in s["seasons_sampled_list"].split(";")]
    assert len(seasonal) == 19 and [(r[0], r[1]) for r in seasonal] == expected
    with (DATA / "historical-observations.csv").open() as f:
        obs = list(csv.DictReader(f))
    assert [int(row["year"]) for row in obs] == YEARS
    for i, row in enumerate(obs):
        assert int(row["length_sample_n"]) == sum(SEX_N[i])
        assert int(row["juveniles_lt600mm_n"]) == JUV_N[i]
        assert int(row["spatial_catch_total"]) == TOTALS[i]
        row.pop("sb_raw_catch_share", None)
        row["wha_raw_catch_share"], row["th_raw_catch_share"] = PCT[i] / 100
        row["wha_n_fig8"], row["th_n_fig8"] = counts[i]
        row["other_n_fig8"] = TOTALS[i] - sum(counts[i])
        row["female_n_fig2"], row["male_n_fig2"] = SEX_N[i]
        row["notes"] = ("Fig. 8 counts digitised. Other includes any sites outside TH/WHA. "
                        "Juvenile n from Fig. 2 percentage and sex totals.")
    for name, columns, rows in [
        ("historical-length-bins.csv", ["year", "sex", "bin_centre_mm", "count", "status"], bars),
        ("historical-seasonal-cpue.csv", ["year", "season", "mean_net_hour", "se_net_hour", "status"], seasonal),
        ("historical-observations.csv", obs[0].keys(), [row.values() for row in obs])
    ]:
        with (DATA / name).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(columns)
            writer.writerows(rows)
    print("Figure 8 WHA/TH", counts.tolist())
    print("Figure 2 unallocated", [row for row in bars if not row[2]])


if __name__ == "__main__":
    main()
