import argparse
import json
from math import log10
from pathlib import Path

from reportlab.graphics import renderPDF
from reportlab.graphics.shapes import Circle, Drawing, Line, Polygon, PolyLine, Rect, String
from reportlab.lib.colors import black, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

STROKES = (None, [5, 2], [2, 2], [7, 2, 1, 2])
MARKERS = ("circle", "square", "triangle")
FONT = "PlotFont"
WIDTH = 500


def configure_font(path):
    pdfmetrics.registerFont(TTFont(FONT, str(path)))


def label(drawing, x, y, text, size=10, anchor="start"):
    drawing.add(String(x, y, text, fontName=FONT, fontSize=size,
                       fillColor=black, textAnchor=anchor))


def tick_label(drawing, x, y, text, anchor):
    if not isinstance(text, tuple):
        label(drawing, x, y, text, anchor=anchor)
        return

    base, exponent = text
    base_width = pdfmetrics.stringWidth(base, FONT, 10)
    width = base_width + pdfmetrics.stringWidth(exponent, FONT, 7)
    left = x - width if anchor == "end" else x - width / 2
    label(drawing, left, y, base)
    label(drawing, left + base_width, y + 4, exponent, size=7)


def axes(height, x_limits, y_limits, x_ticks, y_ticks, x_title, y_title):
    drawing = Drawing(WIDTH, height)
    left, right = 53, WIDTH - 20
    bottom, top = 42, height - 47
    x0, x1 = x_limits
    y0, y1 = y_limits

    def x_coord(value):
        return left + (right - left) * (value - x0) / (x1 - x0)

    def y_coord(value):
        return bottom + (top - bottom) * (value - y0) / (y1 - y0)

    for tick, text in y_ticks:
        y = y_coord(tick)
        drawing.add(Line(left, y, right, y, strokeColor=black, strokeWidth=0.25, strokeDashArray=[0.5, 4]))
        tick_label(drawing, left - 7, y - 3, text, "end")
    for tick, text in x_ticks:
        x = x_coord(tick)
        drawing.add(Line(x, bottom, x, top, strokeColor=black, strokeWidth=0.25, strokeDashArray=[0.5, 4]))
        tick_label(drawing, x, bottom - 15, text, "middle")
    drawing.add(Line(left, bottom, right, bottom, strokeColor=black, strokeWidth=0.7))
    drawing.add(Line(left, bottom, left, top, strokeColor=black, strokeWidth=0.7))
    label(drawing, left, top + 9, y_title)
    label(drawing, right, 10, x_title, anchor="end")
    return drawing, x_coord, y_coord


def point_marker(drawing, x, y, shape, measured=True):
    style = {"fillColor": black if measured else white, "strokeColor": black,
             "strokeWidth": 0.8}
    r = 2.65
    if shape == "circle":
        mark = Circle(x, y, r, **style)
    elif shape == "square":
        mark = Rect(x - r, y - r, 2 * r, 2 * r, **style)
    else:
        mark = Polygon([x, y + r + 0.5, x - r - 0.5, y - r, x + r + 0.5, y - r], **style)
    drawing.add(mark)


def line_series(drawing, points, dash=None, marker=None):
    drawing.add(PolyLine(points, strokeColor=black, strokeWidth=0.95, strokeDashArray=dash))
    if marker:
        for x, y in points:
            point_marker(drawing, x, y, marker)


def legend(drawing, names, with_markers=False):
    for index, (x, name) in enumerate(names):
        y = drawing.height - 15
        drawing.add(Line(x, y + 3, x + 22, y + 3, strokeColor=black,
                         strokeWidth=0.95, strokeDashArray=STROKES[index]))
        if with_markers:
            point_marker(drawing, x + 11, y + 3, MARKERS[index])
        label(drawing, x + 27, y, name)


def power_ticks(powers):
    return [(power, ("10", str(power).replace("-", "−"))) for power in powers]


def time_chart(data, sparse=False):
    if sparse:
        x_limits, y_limits = (2.8, 15.4), (-4.5, 10.3)
        x_ticks, y_ticks = (3, 5, 7, 9, 12, 15), (-4, -2, 0, 2, 4, 6, 8, 10)
    else:
        x_limits, y_limits = (1.93, 5.09), (-6.1, 2.4)
        x_ticks, y_ticks = (2, 3, 4, 5), (-6, -5, -4, -3, -2, -1, 0, 1, 2)
    drawing, x, y = axes(208 if sparse else 213, x_limits, y_limits,
                         power_ticks(x_ticks), power_ticks(y_ticks), "Модуль b", "Время, с")
    legend(drawing, ((54, "Наивная"), (154, "Быстрая степень"), (286, "Итеративная")),
           with_markers=True)
    source = data["sparse_times" if sparse else "full_times"]
    for (name, rows), dash, marker in zip(source.items(), STROKES, MARKERS):
        measured = [row for row in rows if row["status"] == "measured"]
        estimated = [row for row in rows if row["status"] == "estimated"]
        if name == "count_naive":
            estimated = [{"b": 10**5, "estimate_seconds": data["full_naive_projection"]}]
        measured_points = [(x(log10(row["b"])), y(log10(row["seconds"]))) for row in measured]
        line_series(drawing, measured_points, dash, marker)
        if estimated:
            estimate_points = [(x(log10(row["b"])), y(log10(row["estimate_seconds"])))
                               for row in estimated]
            line_series(drawing, [measured_points[-1], *estimate_points], [1, 3])
            for px, py in estimate_points:
                point_marker(drawing, px, py, marker, measured=False)
    return drawing


def histogram(data):
    counts = data["full_analysis"]["histogram"]
    drawing, x, y = axes(169, (-1, 51), (-0.14, 4.8), [(n, str(n)) for n in range(0, 51, 5)],
                         power_ticks(range(5)), "Число решений N", "Количество точек (лог. шкала)")
    for value, count in counts.items():
        center = x(int(value))
        width = (x(1) - x(0)) * 0.82
        drawing.add(Rect(center - width / 2, y(-0.14), width, y(log10(count)) - y(-0.14),
                         fillColor=black, strokeColor=None))
    return drawing


def change_chart(data):
    rows = data["full_analysis"]["fractions"]
    drawing, x, y = axes(187, (1.8, 50.5), (0, 100), [(n, str(n)) for n in (2, 10, 20, 30, 40, 50)],
                         [(n, f"{n}%") for n in range(0, 101, 20)],
                         "Модуль b", "Доля точек с изменением N")
    legend(drawing, ((54, "Любое"), (158, "Только a ± 1"), (264, "Только b ± 1"), (372, "Только c ± 1")))
    for key, dash in zip(("any", "a", "b", "c"), STROKES):
        line_series(drawing, [(x(row["b"]), y(100 * row["counts"].get(key, 0) / row["total"]))
                              for row in rows], dash)
    return drawing


def main():
    parser = argparse.ArgumentParser(description="Render the four lab 1 graphs as PDF files.")
    parser.add_argument("results", type=Path)
    parser.add_argument("--font", type=Path,
                        default=Path("/System/Library/Fonts/Supplemental/Times New Roman.ttf"))
    parser.add_argument("--output-dir", type=Path, default=Path("plots"))
    args = parser.parse_args()
    configure_font(args.font)
    data = json.loads(args.results.read_text(encoding="utf-8"))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    graphs = {
        "full_time": time_chart(data),
        "sparse_time": time_chart(data, sparse=True),
        "histogram": histogram(data),
        "change_share": change_chart(data),
    }
    for name, drawing in graphs.items():
        renderPDF.drawToFile(drawing, str(args.output_dir / f"{name}.pdf"), autoSize=True)


if __name__ == "__main__":
    main()
