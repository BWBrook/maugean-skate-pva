#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///
"""Read the two histograms in Moreno et al. (2020), Fig. 5.

No images retained. Use the manifest version of FRDC 2016-068 and
Poppler's pdfimages. The two panels have different depth bins.
"""
import argparse
import csv
import io
from pathlib import Path
from statistics import median
import subprocess
import tempfile

from check_public_sources import RAW, ROOT, check

OUT = ROOT / "docs/evidence/v1-oxygen"


def pixels(path, width, height):
    header, shape, scale, raster = path.read_bytes().split(b"\n", 3)
    assert header == b"P6" and scale == b"255"
    assert shape == f"{width} {height}".encode() and len(raster) == 3 * width * height

    def rgb(x, y):
        i = 3 * (width * y + x)
        return raster[i:i + 3]

    return rgb


def tows(rgb, radius, threshold):
    # The vertical tick marks for 0, 20, 40, 60 tows fall at rows
    # 234, 166, 99, 31. Fit them without using any reported totals.
    ticks = [y for y in range(10, 240) if sum(rgb(22, y)) / 3 < 125]
    assert ticks == [31, 99, 166, 234]
    step = sum((i - 1.5) * t for i, t in enumerate(ticks)) / (5 * 20)
    base = sum(ticks) / 4 + 30 * step
    # The x ticks span 0 to 50 metres. Bars are centred at 2, 4, ... 50 m.
    for j in range(1, 26):
        x = round(29.4 + 9.48 * j)
        strip = range(x - radius, x + radius + 1)
        light = [median(sum(rgb(u, y)) / 3 for u in strip) for y in range(234)]
        edges = [y for y in range(4, 233) if light[y] < threshold
                 and light[y] == min(light[y - 1:y + 2])]
        # The blue fill of the lower segment indicates a positive tow.
        blue = median(rgb(u, 232)[2] - rgb(u, 232)[0] for u in strip)
        assert blue < 35 or blue > 45
        if not edges:
            assert blue < 35
            yield (2 * j, 0, 0)
            continue
        height = (base - edges[0]) / step
        hits = 0
        if blue > 45:
            line = min(y for y in edges if y > edges[0] + 1)
            hits = (base - line) / step
        assert max(abs(height - round(height)), abs(hits - round(hits))) < .35
        assert 0 <= hits <= height
        yield (2 * j, round(height), round(hits))


def cases(rgb, radius, threshold):
    # Tick marks for 0, 10, 20, 30, 40 eggs are at 202, 155, 107, 60, 12.
    # Panel B has centres 2.5 metres apart, unlike the tows in panel A.
    ticks = [y for y in range(8, 206) if sum(rgb(19, y)) / 3 < 160]
    assert ticks == [12, 60, 107, 155, 202]
    for j in range(1, 17):
        x = round(28 + 13.87 * j)
        strip = range(x - radius, x + radius + 1)
        first = next((y for y in range(8, 202)
                      if median(rgb(u, y)[0] - rgb(u, y)[2] for u in strip) > threshold), 202)
        height = (ticks[-1] - first) * 40 / (ticks[-1] - ticks[0])
        assert abs(height - round(height)) < .38
        yield (2.5 * j, round(height))


def verify(name, header, rows, export):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    path = OUT / name
    if export and not path.exists():
        path.write_text(out.getvalue())
    if path.read_text() != out.getvalue():
        raise ValueError(f"Different digitisation for {name}")


def main(export):
    with (ROOT / "data/source-manifest.csv").open() as file:
        (row,) = [r for r in csv.DictReader(file) if r["role"] == "telemetry"]
    pdf = RAW / row["filename"]
    check(pdf, row["sha256"])
    with tempfile.TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "fig5"
        subprocess.run(["pdfimages", "-f", "34", "-l", "34", pdf, prefix], check=True)
        a = pixels(Path(tmp) / "fig5-000.ppm", 330, 270)
        b = pixels(Path(tmp) / "fig5-002.ppm", 290, 238)
    t = list(tows(a, 2, 176))
    e = list(cases(b, 2, 50))
    for radius in (1, 2, 3):
        for cutoff in (171, 176, 181, 185):
            assert list(tows(a, radius, cutoff)) == t
        for cutoff in (40, 50, 60, 70):
            assert list(cases(b, radius, cutoff)) == e
    n, positive = sum(r[1] for r in t), sum(r[2] for r in t)
    count = sum(r[1] for r in e)
    print(f"Fig. 5A shows {positive}/{n} positive tows. Text gives 50/275.")
    print(f"Fig. 5B shows {count} eggs and cases. Text gives 99.")
    assert (positive, n, count) == (50, 272, 97)
    verify("egg-depth-tows.csv", ["bin_centre_m", "tows", "positive_tows"], t, export)
    verify("egg-depth-cases.csv", ["bin_centre_m", "eggs_and_cases"], e, export)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", action="store_true", help="Create missing summary CSV files")
    main(parser.parse_args().export)
