"""Reproduce the measured and author-model series of Li et al., Fig. 2a–b."""
import argparse
import csv
import hashlib
import io
import math
from pathlib import Path

import tempfile
from urllib.request import urlopen

DATA = Path("data/ev01")
LEGACY = Path("build/ev01")
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12219010.1/41467_2025_60607_MOESM3_ESM.rar"


MEMBER = "Source Data/Figure 2 a-b.xlsx"
RAR = "15b966b21072ac698201196ba4f41fe51370dfc036a137144e4ff51ae65b798d"
XLSX = "033c60351d43dc505f8de74bdf672f5bc96225d173c0d3a79acb7ebee5d82fb1"
# Gap in nm and counts of measured I, model I, measured FN and model FN.
COUNTS = {5:(93,129,23,37), 10:(99,81,23,46), 15:(89,104,19,53), 20:(99,122,23,55),
          25:(94,135,23,61), 30:(97,147,22,65), 50:(99,179,22,73), 80:(101,210,24,77)}


def checked(data, expected):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError("Source checksum differs from the verified Li et al. release")
    return data


def workbook(path):
    import openpyxl
    data = path.read_bytes()
    if data.startswith(b"Rar!"):
        import libarchive
        with libarchive.memory_reader(checked(data, RAR)) as archive:
            for entry in archive:
                if entry.pathname == MEMBER:
                    data = b"".join(entry.get_blocks())
                    break
            else:
                raise ValueError(MEMBER)
    return openpyxl.load_workbook(io.BytesIO(checked(data, XLSX)), data_only=True)["Sheet1"]


def number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"Expected finite number, found {value!r}")
    return value


def fn(v, current):
    # Fig. 2 uses V and nA. Changing to amperes would shift y by -9 ln(10).
    if v <= 0 or current is None or current <= 0:
        return None, None
    return 1/v, math.log(current) - 2*math.log(v)


def match(points, x, y):
    # FN columns are packed independently. Match by rounded 1/V, never by row.
    hits = [p for p in points if p["x"] is not None and abs(p["x"]-x) <= 5.1e-6]
    if len(hits) != 1 or abs(hits[0]["y"]-y) > 6e-6 or hits[0]["published"]:
        raise ValueError(f"Unmatched, duplicate or inconsistent FN point {x}, {y}")
    hits[0].update(published=True, source_x=x, source_y=y)


def import_sheet(sheet):
    headers = [c.value for c in sheet[1]]
    starts = [i for i, h in enumerate(headers) if h == "Vm"]
    if len(starts) != len(COUNTS):
        raise ValueError("Unexpected gap count")
    curves = {}
    for start, (gap, counts) in zip(starts, COUNTS.items()):
        tag = f"(d={gap}nm)"
        expected = ["Vm", "Im"+tag, "VMG-eff", "IMG"+tag, "1/Vm", "Ln(Im/Vm^2)"+tag,
                    "1/VMG-eff", "Ln(IMG/VMG-eff^2)"+tag]
        if headers[start:start+8] != expected:
            raise ValueError(f"Unexpected columns for {gap} nm")
        for model, kind in enumerate(("measured", "author_MG")):
            col = start+1+2*model
            points = []
            for row in range(2, 2+(counts[1] if model else 101)):
                v = number(sheet.cell(row, col).value)
                value = sheet.cell(row, col+1).value
                current = None if value == "--" and not model else number(value)
                if v < 0 or (points and v <= points[-1]["voltage_v"]):
                    raise ValueError(f"Voltage order at row {row}")
                x, y = fn(v, current)
                points.append(dict(gap_nm=gap, series=kind, source_row=row, voltage_v=v,
                                   current_na=current, current_a=None if current is None else current*1e-9,
                                   x=x, y=y, published=False, source_x=None, source_y=None))
            if sum(p["current_na"] is not None for p in points) != counts[model]:
                raise ValueError("Unexpected current count")
            for row in range(2, 2+counts[2+model]):
                match(points, number(sheet.cell(row, col+4).value), number(sheet.cell(row, col+5).value))
            curves[gap, kind] = points
    return curves


def crossing(points, level):
    for a, b in zip(points, points[1:]):
        lo, hi = a["current_na"], b["current_na"]
        if lo is not None and hi is not None and lo < level <= hi:
            return a["voltage_v"]+(level-lo)*(b["voltage_v"]-a["voltage_v"])/(hi-lo)
    raise ValueError("Missing current bracket")


def save(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def plots(out, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    colors = ["#17365c","#c14232","#177f7c","#8840a3","#b06509","#486eb2","#497526","#9a315b"]
    for transform in (False, True):
        fig, axes = plt.subplots(2, 1, figsize=(9, 8), layout="constrained")
        fig.suptitle("Li et al. (2025)   /   W tip, R = 4 nm   ·   "+("FN coordinates" if transform else "Current vs voltage"),
                     fontsize=15, weight="bold")
        for i, (gap, color) in enumerate(zip(COUNTS, colors)):
            ax = axes[i//4]
            for kind in ("author_MG", "measured"):
                pts = curves[gap, kind]
                if transform:
                    pts = [p for p in pts if p["published"]]
                x, y = ("x", "y") if transform else ("voltage_v", "current_na")
                measured = kind == "measured"
                ax.plot([p[x] for p in pts], [p[y] for p in pts], color=color, lw=1.6,
                        ls="-" if measured else ":", marker="o" if measured else None,
                        ms=2.6, label=f"{gap} nm" if measured else "_")
        for ax in axes:
            handles = ax.get_legend_handles_labels()[0]
            handles += [Line2D([], [], color="#333", ls=ls, label=name)
                        for ls, name in [("-", "Measured"), (":", "Authors’ MG")]]
            ax.legend(handles=handles, ncol=3, loc="upper right" if transform else "upper left", frameon=False)
            ax.grid(alpha=.18)
            if transform:
                ax.set(xlabel="Inverse voltage (1/V)", ylabel="ln(I / V²)   [nA, V]", ylim=(-8.2, -.5))
            else:
                ax.set(xlabel="Voltage (V)", ylabel="Current (nA)", ylim=(-4, 145))
        fig.savefig(out/("fn.png" if transform else "iv.png"), dpi=165)
        plt.close(fig)


def cache_source(source=None):
    """Keep verified inputs outside the disposable fpm build tree."""
    DATA.mkdir(parents=True, exist_ok=True)
    if source is None or source == LEGACY/"li.rar":
        for candidate in (DATA/"li.rar", DATA/"li.xlsx", LEGACY/"li.rar"):
            if candidate.is_file():
                source = candidate
                break
        else:
            source = None
    if source is None:
        print("EV-01: downloading Li et al. source data")
        with urlopen(URL, timeout=60) as response:
            data = checked(response.read(2_000_000), RAR)
    else:
        data = source.read_bytes()
        checked(data, RAR if data.startswith(b"Rar!") else XLSX)
    dest = DATA/("li.rar" if data.startswith(b"Rar!") else "li.xlsx")
    if dest != source:
        with tempfile.TemporaryDirectory(dir=DATA) as tmp:
            staged = Path(tmp)/dest.name
            staged.write_bytes(data)
            staged.replace(dest)
    return dest


def import_points(source=None):
    curves = import_sheet(workbook(cache_source(source)))
    records = [p for points in curves.values() for p in points]
    with tempfile.TemporaryDirectory(dir=DATA) as tmp:
        staged = Path(tmp)/"points.csv"
        save(staged, records)
        staged.replace(DATA/"points.csv")
    return curves, records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, help="Original RAR or unmodified Figure 2 a-b.xlsx")
    parser.add_argument("--output", type=Path, default=Path("build/ev01"))
    args = parser.parse_args()
    curves, records = import_points(args.source)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    summary = []
    for gap in COUNTS:
        pts = curves[gap, "measured"]
        summary.append(dict(gap_nm=gap, measured=sum(p["current_na"] is not None for p in pts),
                            fn_points=sum(p["published"] for p in pts),
                            **{f"v_at_{n}na":round(crossing(pts,n),4) for n in (2,10,50)}))
    save(out/"summary.csv", summary)
    for k in ("x", "y"):
        print(k, "maximum absolute difference", max(abs(p[k]-p["source_"+k]) for p in records if p["published"]))
    plots(out, curves)


if __name__ == "__main__":
    main()
