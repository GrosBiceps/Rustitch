"""Rustitch logo, final: icon (Ferris holding an antibody assembled from peptides, over a mass spectrum)
+ banners whose text is converted to paths (Inter, OFL) with a contrast halo, so they read on any background."""
import pathlib
import re
import sys

from matplotlib.font_manager import FontProperties
from matplotlib.path import Path
from matplotlib.textpath import TextPath

HERE = pathlib.Path(__file__).parent
EXTRA_BOLD = FontProperties(fname=str(HERE / "font" / "Inter-ExtraBold.ttf"))
SEMI_BOLD = FontProperties(fname=str(HERE / "font" / "Inter-SemiBold.ttf"))
TAG = "Antibody assembly from de novo peptides, in Rust"


def icon_inner(source_html: pathlib.Path, dark: bool) -> str:
    """Icon artwork (0..512) taken from the SVG kit: body of buildIconInnerMarkup(), colours substituted."""
    html = source_html.read_text(encoding="utf-8")
    body = re.search(r"function buildIconInnerMarkup.*?return `(.*?)`;", html, flags=re.S).group(1)
    colours = {
        "specBaseline": "#3B82F6",
        "specMajor": "#3B82F6" if dark else "#2563EB",
        "specMinor": "#60A5FA" if dark else "#93C5FD",
        "cardShadowOpacity": "0.32" if dark else "0.11",
    }
    for k, v in colours.items():
        body = body.replace("${" + k + "}", v)
    assert "${" not in body
    # ids must be unique when two variants share a page: suffix them
    suffix = "-d" if dark else "-l"
    return re.sub(r'id="([^"]+)"', lambda m: f'id="{m.group(1)}{suffix}"', body)


def text_path(s: str, x: float, y: float, size: float, prop: FontProperties, tracking: float = 0.0) -> tuple[str, float]:
    """SVG path data of a string (baseline at y) laid out with the font's own advances, plus `tracking` em
    between letters; returns the path and the end x."""
    def path_of(t, x0):
        tp = TextPath((0, 0), t, size=size, prop=prop)
        out, codes, verts, i = [], tp.codes, tp.vertices, 0
        while i < len(codes):
            c = codes[i]
            if c == Path.MOVETO:
                out.append(f"M{x0 + verts[i][0]:.1f} {y - verts[i][1]:.1f}"); i += 1
            elif c == Path.LINETO:
                out.append(f"L{x0 + verts[i][0]:.1f} {y - verts[i][1]:.1f}"); i += 1
            elif c == Path.CURVE3:
                (a, b), (c2, d) = verts[i], verts[i + 1]
                out.append(f"Q{x0 + a:.1f} {y - b:.1f} {x0 + c2:.1f} {y - d:.1f}"); i += 2
            elif c == Path.CURVE4:
                out.append("C" + " ".join(f"{x0 + px:.1f} {y - py:.1f}" for px, py in verts[i:i + 3])); i += 3
            elif c == Path.CLOSEPOLY:
                out.append("Z"); i += 1
            else:
                i += 1
        return "".join(out)

    def advance(t):
        # advance of t = width of (t + "|") minus width of "|", both measured from the same origin
        return TextPath((0, 0), t + "|", size=size, prop=prop).get_extents().x1 - TextPath((0, 0), "|", size=size, prop=prop).get_extents().x1

    parts = []
    for i, ch in enumerate(s):
        if ch != " ":
            parts.append(path_of(ch, x + advance(s[:i]) + i * tracking * size if i else x))
    return "".join(parts), x + advance(s) + len(s) * tracking * size


def banner(src: pathlib.Path, dark: bool) -> str:
    ru, st, tag = ("#F05228", "#F1F5F9", "#9AA8B8") if dark else ("#E4401B", "#1E293B", "#475569")
    halo = "#0D1117" if dark else "#FFFFFF"   # colour of the background this variant is made for
    d_ru, x1 = text_path("Ru", 360, 192, 132, EXTRA_BOLD, 0.012)
    d_st, x2 = text_path("stitch", x1, 192, 132, EXTRA_BOLD, 0.012)
    d_tag, tag_end = text_path(TAG, 364, 250, 28, SEMI_BOLD, 0.02)
    h = f'stroke="{halo}" stroke-linejoin="round" paint-order="stroke"'
    text = (f'<path d="{d_ru}" fill="{ru}" {h} stroke-width="10"/>'
            f'<path d="{d_st}" fill="{st}" {h} stroke-width="10"/>'
            f'<path d="{d_tag}" fill="{tag}" {h} stroke-width="3.5"/>')
    width = int(max(x2, tag_end) + 40)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} 320" width="{width}" height="320" role="img" '
            f'aria-label="Rustitch, antibody assembly from de novo peptides, in Rust"><title>Rustitch</title>'
            f'<g transform="translate(42 22) scale(0.54)">{icon_inner(src, dark)}</g>{text}</svg>\n')


def icon(src: pathlib.Path) -> str:
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512" width="512" height="512" role="img" aria-label="Rustitch">'
            f'<title>Rustitch</title>{icon_inner(src, False)}</svg>\n')


if __name__ == "__main__":
    src = pathlib.Path(sys.argv[1])
    out = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else HERE
    (out / "rustitch_icon.svg").write_text(icon(src), encoding="utf-8")
    (out / "rustitch_banner.svg").write_text(banner(src, False), encoding="utf-8")
    (out / "rustitch_banner_dark.svg").write_text(banner(src, True), encoding="utf-8")
    print("ok")
