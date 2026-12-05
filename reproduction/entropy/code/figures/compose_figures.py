#!/usr/bin/env python3
"""Compose Figures 6 and 7 with the typography and scale of Figure 5.

The empirical curves, error bars and confidence limits are preserved vector
graphics. Their old text is replaced by Tinos text and STIX math. The analytic
bounds are plotted from the included numeric table. All three figures have the
same 543.6-point source width and placement width in the manuscript.
"""
from __future__ import annotations
import argparse
import csv
from pathlib import Path
import re
import tempfile
import fitz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PANELS = ROOT / "data/figure_panels"
WIDTH = 543.6
TITLE, LABEL, TICK, LEGEND = 9.4, 9.7, 8.5, 8.0
font_manager.fontManager.addfont(Path(__file__).parent / "fonts/Tinos-Regular.ttf")
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Tinos"],
    "mathtext.fontset": "stix", "font.size": LABEL,
    "axes.labelsize": LABEL, "axes.titlesize": TITLE,
    "xtick.labelsize": TICK, "ytick.labelsize": TICK,
    "legend.fontsize": LEGEND, "pdf.fonttype": 42,
})

def save_pdf(document, destination):
    document.set_metadata({})
    document.save(destination, garbage=4, deflate=True, clean=True, no_new_id=True)

def text_canvas(width, height):
    figure = plt.figure(figsize=(width / 72, height / 72))
    figure.patch.set_alpha(0)
    return figure

def put(figure, x, y, value, size=LABEL, **kwargs):
    """Text coordinates are in PDF points from the top-left, at the baseline."""
    width, height = figure.get_size_inches() * 72
    return figure.text(x / width, 1-y / height, value, fontsize=size,
                       ha=kwargs.pop("ha", "left"),
                       va=kwargs.pop("va", "baseline"), **kwargs)

def add_canvas(page, figure, temporary, name):
    path = Path(temporary) / name
    figure.savefig(path, transparent=True,
                   metadata={"CreationDate": None, "ModDate": None})
    plt.close(figure)
    with fitz.open(path) as text_document:
        page.show_pdf_page(page.rect, text_document, 0)

def graphic_panel(path):
    document = fitz.open(path)
    page = document[0]
    text = page.get_text("dict")
    page.add_redact_annot(page.rect, fill=None)
    page.apply_redactions(images=0, graphics=0, text=0)
    page.clean_contents()
    return document, text

def style_entropy_bounds(document):
    """Restyle the preserved vector panel without changing any path coordinates.

    The source PDF is hash-pinned in SOURCE_DATA_SHA256.json. Counted edits
    affect only its three shaded regions and the bound curves and samples.
    Error bars, endpoint markers, axes and the dotted reference are retained.
    """
    page = document[0]
    content = page.read_contents().decode("ascii")

    def replace(pattern, replacement, expected):
        nonlocal content
        content, count = re.subn(pattern, replacement, content)
        if count != expected:
            raise ValueError(f"Unexpected source-panel styling: {pattern!r}: {count}")

    # Keep the original opacity and overlapping regions, with neutral fills.
    number = r"[0-9.]+"
    replace(r"/A3 gs " + number + " " + number + " " + number + r" rg",
            "/A3 gs .5 .5 .5 rg", 3)
    # All original dashed bound curves and their legend samples are upper bounds.
    for dash, count in (("[3.885 1.68]0 d", 3),
                        ("[4.07 1.76]0 d", 4),
                        ("[4.255 1.84]0 d", 1)):
        replace(re.escape(dash), "[]0 d", count)
    # Lower bounds include the three conversion-output curves in panel (b).
    for width, count in (("1.15", 6), ("1.1", 3)):
        replace(re.escape(f"RG 2 J 1 j {width} w"),
                f"RG [4 1.8]0 d 0 J 1 j {width} w", count)
    # Local graphics-state changes leave the adjacent triangle marker intact.
    for start in ("54.075 370.89189", "477.63627 373.24"):
        replace(re.escape(start) + r" m [^SQ]+ S",
                lambda match: "q [4 1.8]0 d 0 J " + match.group() + " Q", 1)
    streams = page.get_contents()
    if len(streams) != 1:
        raise ValueError("The cleaned source panel must have one content stream.")
    document.update_stream(streams[0], content.encode("ascii"))

def common_legend(figure, y):
    handles = [plt.Line2D([], [], color=color, lw=1.25)
               for color in ("#1f77b4", "#ff7f0e", "#2ca02c")]
    figure.legend(handles, ["Stripe", "Spot", "Labyrinth"], loc="center",
                  bbox_to_anchor=(.5, 1-y/(figure.get_figheight()*72)),
                  ncol=3, frameon=False, handlelength=2.0,
                  columnspacing=2.4, borderaxespad=0)

def initial_and_registers(temporary):
    document, original = graphic_panel(PANELS / "entropy_initial_and_registers.pdf")
    style_entropy_bounds(document)
    page = document[0]
    # Replace the old top legend, including its retained vector line samples.
    page.draw_rect(fitz.Rect(0, 0, WIDTH, 24), color=None, fill=(1, 1, 1))
    figure = text_canvas(WIDTH, 230)
    for block in original["blocks"]:
        for line in block.get("lines", []):
            if line["dir"] != (1.0, 0.0):
                continue
            spans = line["spans"]
            value = "".join(span["text"] for span in spans)
            if value == "10−3":
                put(figure, 55.1, 212.3, r"$10^{-3}$", TICK, ha="center")
                continue
            try:
                float(value)
            except ValueError:
                if value in {"Lower", "Upper"}:
                    x, y = spans[0]["origin"]
                    put(figure, x, y-.3*(spans[0]["size"]-LEGEND), value, LEGEND)
                continue
            x0, _, x1, _ = line["bbox"]
            y = spans[0]["origin"][1] - .3*(spans[0]["size"]-TICK)
            if spans[0]["origin"][0] < 40 or 290 < spans[0]["origin"][0] < 305:
                put(figure, x1, y, value, TICK, ha="right")
            else:
                put(figure, (x0+x1)/2, y, value, TICK, ha="center")
    put(figure, 38.88, 36.64, "(a) Initial system entropy bounds", TITLE)
    put(figure, 298.08, 36.64, "(b) Registers and conversion output", TITLE)
    put(figure, 19.5, 127.5, r"Bounds on $s_S/M$", rotation=90, va="center", ha="center")
    put(figure, 282, 85.3, "Bounds on\n"+r"$s_E/M$", rotation=90,
        va="center", ha="center", linespacing=1.05)
    put(figure, 282, 168.0, "Lower bound on\n"+r"$s_{B_{\mathrm{conv}}}/M$",
        rotation=90, va="center", ha="center", linespacing=1.05)
    put(figure, 151, 226.0, r"$t$", ha="center")
    put(figure, 415.5, 226.0, r"$t$", ha="center")
    common_legend(figure, 13)
    add_canvas(page, figure, temporary, "ab_text.pdf")
    return document

def output_bounds(temporary):
    with (ROOT / "data/full_generator_bounds/curve.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    t = np.array([float(r["time"]) for r in rows])
    lower = np.array([float(r["lower_L_nats_per_cell"]) for r in rows])
    upper = np.array([float(r["upper_common_nats_per_cell"]) for r in rows])
    i400, i1200 = list(t).index(400), list(t).index(1200)
    assert lower[i1200]-upper[i400] >= .57
    path = Path(temporary) / "output_bounds.pdf"
    figure, ax = plt.subplots(figsize=(7.55, 2.30))
    figure.subplots_adjust(left=.085, right=.965, top=.81, bottom=.23)
    ax.fill_between(t, lower, upper, color="#e0e0e0")
    ax.plot(t, upper, color="#333333", lw=1.3, ls="-", label="Common upper bound")
    ax.plot(t, lower, color="#333333", lw=1.3, ls="--", label="Common lower bound")
    ax.plot(400, upper[i400], "v", color="#252525", ms=5)
    ax.plot(1200, lower[i1200], "^", color="#252525", ms=5, clip_on=False)
    ax.hlines([upper[i400], lower[i1200]], 400, 1200,
              colors="#555555", linestyles="dotted", linewidths=.8)
    ax.set(xlim=(0, 1200), ylim=(0, max(upper)*1.06),
           xticks=[0, 400, 800, 1200],
           xlabel=r"$t$", ylabel=r"Bounds on $s_{B_i}/M$")
    put(figure, 38.88, 17.5, "(c) Leakage and repair outputs", TITLE)
    ax.legend(loc="upper left", frameon=False)
    ax.tick_params(direction="in", length=3)
    figure.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(figure)
    return fitz.open(path)

def common_times(temporary):
    document = fitz.open()
    page = document.new_page(width=WIDTH, height=252)
    figure = text_canvas(WIDTH, 252)
    common_legend(figure, 13)
    for index, name in enumerate(("entropy_classicalization.pdf", "entropy_persistence.pdf")):
        panel, _ = graphic_panel(PANELS / name)
        old_left = (43.7760009765625, 40.98289489746094)[index]
        old_right = (175.2198028564453, 172.42669677734375)[index]
        old_top, old_bottom = 25.950408935546875, 131.27200317382812
        new_left = (46.2, 327.4)[index]
        new_right = new_left + 204.0
        new_top, new_bottom = 50.0, 202.0
        sx = (new_right-new_left)/(old_right-old_left)
        sy = (new_bottom-new_top)/(old_bottom-old_top)
        # Preserve axes, ticks, curves, error bars and endpoint symbols as vectors.
        clip = fitz.Rect(old_left-3, old_top-1, old_right+1, old_bottom+3)
        target = fitz.Rect(new_left-3*sx, new_top-sy,
                           new_right+sx, new_bottom+3*sy)
        page.show_pdf_page(target, panel, 0, clip=clip, keep_proportion=False)
        title = ("(a) Classicalization bound", "(b) Spatial criteria")[index]
        put(figure, new_left-5, 37.3, title, TITLE)
        for tick in (100, 400, 800, 1200):
            x = new_left + (tick-100)/1100 * (new_right-new_left)
            put(figure, x, 214.0, str(tick), TICK, ha="center")
        put(figure, (new_left+new_right)/2, 227.0, r"$t$", ha="center")
        if index == 0:
            values = [("1", 32.99), ("0.5", 48.08), ("0.2", 68.02),
                      ("0.1", 83.11), ("0.05", 98.19),
                      ("0.02", 118.14), ("0.01", 133.23)]
            label = r"$q_U(t)$"
        else:
            values = [("1.00", 34.04), ("0.90", 67.47),
                      ("0.80", 100.91), ("0.70", 134.34)]
            label = "Fraction or probability"
        for value, baseline in values:
            # The original STIX tick baseline is 3.072 points below its tick.
            y = new_top + (baseline-3.072-old_top)*sy + 2.8
            put(figure, new_left-5.5, y, value, TICK, ha="right")
        put(figure, new_left-32, (new_top+new_bottom)/2, label,
            rotation=90, va="center", ha="center")
        panel.close()
    handles = [plt.Line2D([], [], color=".25", lw=1.1, ls=style)
               for style in ("-", "--")]
    figure.legend(handles, ["Fraction at each time", "Lower bound on persistence probability"],
                  loc="center", bbox_to_anchor=(.5, 1-242/252),
                  ncol=2, frameon=False, handlelength=2.4, columnspacing=3)
    add_canvas(page, figure, temporary, "common_time_text.pdf")
    return document

def compose(output):
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="qtp-figure-") as temporary:
        result = fitz.open()
        page = result.new_page(width=WIDTH, height=405.6)
        with initial_and_registers(temporary) as ab, output_bounds(temporary) as c:
            page.show_pdf_page(fitz.Rect(0, 0, WIDTH, 230), ab, 0)
            page.show_pdf_page(fitz.Rect(0, 240, WIDTH, 405.6), c, 0)
        save_pdf(result, output / "entropy_diagnostics.pdf")
        result.close()
        result = common_times(temporary)
        save_pdf(result, output / "entropy_common_times.pdf")
        result.close()
    for name in ("entropy_diagnostics.pdf", "entropy_common_times.pdf"):
        print(output / name)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    compose(parser.parse_args().output_dir.resolve())
