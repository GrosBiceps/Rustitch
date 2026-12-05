"""Rustitch logo concepts (immunoglobulin themed). Each concept: square icon + wide banner, pure SVG paths."""
import math
import pathlib

from matplotlib.font_manager import FontProperties
from matplotlib.path import Path
from matplotlib.textpath import TextPath

OUT = pathlib.Path(__file__).parent
FONT = FontProperties(family="DejaVu Sans", weight="bold")

INK = "#23272E"
V = "#EBA5B5"   # variable domain (pink, as in the V(D)J diagram)
D = "#F2C14E"   # diversity (yellow)
J = "#4FB3A0"   # joining (teal)
C = "#8EA4C8"   # constant domain (slate blue)
RUST = "#E8471F"
RUST_DARK = "#A62E0E"
THREAD = "#D8382B"


def text_d(s, x, y, size, spacing=0.0):
    """Path data for a string, baseline at (x, y)."""
    out = []
    cx = x
    for ch in s:
        if ch == " ":
            cx += size * 0.32 + spacing * size
            continue
        tp = TextPath((0, 0), ch, size=size, prop=FONT)
        codes, verts = tp.codes, tp.vertices
        i = 0
        while i < len(codes):
            c = codes[i]
            if c == Path.MOVETO:
                out.append(f"M{cx + verts[i][0]:.1f} {y - verts[i][1]:.1f}"); i += 1
            elif c == Path.LINETO:
                out.append(f"L{cx + verts[i][0]:.1f} {y - verts[i][1]:.1f}"); i += 1
            elif c == Path.CURVE3:
                (a, b), (c2, d) = verts[i], verts[i + 1]
                out.append(f"Q{cx + a:.1f} {y - b:.1f} {cx + c2:.1f} {y - d:.1f}"); i += 2
            elif c == Path.CURVE4:
                out.append("C" + " ".join(f"{cx + px:.1f} {y - py:.1f}" for px, py in verts[i:i + 3])); i += 3
            elif c == Path.CLOSEPOLY:
                out.append("Z"); i += 1
            else:
                i += 1
        adv = TextPath((0, 0), ch + "|", size=size, prop=FONT).get_extents().width - TextPath((0, 0), "|", size=size, prop=FONT).get_extents().width
        cx += adv + spacing * size
    return "".join(out), cx


def text_width(s, size, spacing=0.0):
    return text_d(s, 0, 0, size, spacing)[1]


# ---------------------------------------------------------------- shapes
def claw(px, py, r, toward, gap=56, fill=RUST):
    """A crab pincer: a disc with an open wedge pointing to angle `toward` (degrees, 0 = right, 90 = up)."""
    pts = []
    a0 = toward + gap / 2
    for k in range(0, 33):
        a = math.radians(a0 + k * (360 - gap) / 32)
        pts.append((px + r * math.cos(a), py - r * math.sin(a)))
    inner = (px + 0.15 * r * math.cos(math.radians(toward)), py - 0.15 * r * math.sin(math.radians(toward)))
    d = f"M{inner[0]:.1f} {inner[1]:.1f}" + "".join(f"L{x:.1f} {y:.1f}" for x, y in pts) + "Z"
    return f'<path d="{d}" fill="{fill}"/>'


def crab_body(cx, cy, s, smile=True):
    """Ferris-like body: spiky top, soft bottom, eyes, smile."""
    rx, ry, n = 80 * s, 50 * s, 11
    pts = []
    for i in range(2 * n + 1):
        t = math.pi - i * math.pi / (2 * n)
        rr = 1.0 if i % 2 == 0 else 1.2
        pts.append((cx + rx * rr * math.cos(t), cy - ry * rr * math.sin(t)))
    d = f"M{pts[0][0]:.1f} {pts[0][1]:.1f}" + "".join(f"L{x:.1f} {y:.1f}" for x, y in pts[1:])
    d += f" Q{cx + rx * 1.02:.1f} {cy + ry * 0.8:.1f} {cx:.1f} {cy + ry * 0.74:.1f} Q{cx - rx * 1.02:.1f} {cy + ry * 0.8:.1f} {pts[0][0]:.1f} {pts[0][1]:.1f}Z"
    out = [f'<path d="{d}" fill="{RUST}" stroke="{RUST}" stroke-width="{3 * s:.1f}" stroke-linejoin="round"/>']
    for side in (-1, 1):
        ex, ey = cx + side * 22 * s, cy - 6 * s
        out.append(f'<ellipse cx="{ex:.1f}" cy="{ey:.1f}" rx="{11 * s:.1f}" ry="{14 * s:.1f}" fill="#111"/>')
        out.append(f'<circle cx="{ex - 3 * s:.1f}" cy="{ey - 5 * s:.1f}" r="{4 * s:.1f}" fill="#fff"/>')
    if smile:
        out.append(f'<path d="M{cx - 10 * s:.1f} {cy + 18 * s:.1f} Q{cx:.1f} {cy + 26 * s:.1f} {cx + 10 * s:.1f} {cy + 18 * s:.1f}" fill="none" stroke="#111" stroke-width="{4 * s:.1f}" stroke-linecap="round"/>')
    return "\n".join(out)


def crab_legs(cx, cy, s):
    out = []
    for side in (-1, 1):
        for k, (dx, dy) in enumerate([(66, 12), (78, 28), (74, 44)]):
            x1, y1 = cx + side * 52 * s, cy + (6 + k * 10) * s
            x2, y2 = cx + side * (dx + 16) * s, cy + (dy + 30) * s
            out.append(f'<path d="M{x1:.1f} {y1:.1f} Q{cx + side * dx * s:.1f} {cy + dy * s:.1f} {x2:.1f} {y2:.1f}" fill="none" stroke="{RUST_DARK}" stroke-width="{9 * s:.1f}" stroke-linecap="round"/>')
    return "\n".join(out)


def crab(cx, cy, s, arms="up", hold=None):
    """Full crab. arms='up' raises both claws."""
    out = [crab_legs(cx, cy, s)]
    for side in (-1, 1):
        ax, ay = cx + side * 58 * s, cy - 4 * s
        px, py = cx + side * 92 * s, cy - 58 * s
        out.append(f'<path d="M{ax:.1f} {ay:.1f} Q{cx + side * 100 * s:.1f} {cy - 8 * s:.1f} {px:.1f} {py:.1f}" fill="none" stroke="{RUST}" stroke-width="{12 * s:.1f}" stroke-linecap="round"/>')
        out.append(claw(px, py - 8 * s, 20 * s, 90 - side * 20))
    out.append(crab_body(cx, cy, s))
    return "\n".join(out)


def chain(x0, y0, angle, length, w, segs, thread_at=()):
    """A capsule-shaped Ig chain starting at (x0, y0) going toward `angle` (degrees, 90 = up).
    segs = [(fraction_end, colour), ...] from the start; the end is rounded."""
    out = [f'<g transform="translate({x0:.1f} {y0:.1f}) rotate({90 - angle:.1f})">']
    start = 0.0
    rects = []
    for frac, col in segs:
        y1, y2 = -frac * length, -start * length
        rects.append((y1, y2, col))
        start = frac
    # last (tip) segment drawn first with round end, the others drawn over it
    y1, y2, col = rects[-1]
    out.append(f'<rect x="{-w / 2:.1f}" y="{y1:.1f}" width="{w:.1f}" height="{y2 - y1 + w:.1f}" rx="{w / 2:.1f}" fill="{col}"/>')
    for y1, y2, col in rects[:-1]:
        out.append(f'<rect x="{-w / 2:.1f}" y="{y1:.1f}" width="{w:.1f}" height="{y2 - y1:.1f}" fill="{col}"/>')
    out.append(f'<rect x="{-w / 2:.1f}" y="{-length:.1f}" width="{w:.1f}" height="{length + w / 2:.1f}" rx="{w / 2:.1f}" fill="none" stroke="{INK}" stroke-width="2.4"/>')
    for frac in thread_at:  # stitched seam across the junction
        yy = -frac * length
        out.append(f'<line x1="{-w / 2 - 4:.1f}" y1="{yy:.1f}" x2="{w / 2 + 4:.1f}" y2="{yy:.1f}" stroke="{THREAD}" stroke-width="3" stroke-dasharray="4 3" stroke-linecap="round"/>')
    out.append("</g>")
    return "".join(out)


def antibody(cx, hy, s, stitched=True):
    """IgG Y shape: two heavy chains (VH-D-JH-CH) and two light chains (VL-JL-CL). Hinge at (cx, hy)."""
    w, g = 15 * s, 3 * s
    arm, stem, ang = 92 * s, 78 * s, 36
    out = []
    # stems (Fc: constant domains of the heavy chains)
    for side in (-1, 1):
        x = cx + side * (w / 2 + g / 2)
        out.append(chain(x, hy - 4 * s, -90, stem, w, [(1.0, C)]))
    heavy = [(0.42, C), (0.52, J), (0.60, D), (1.0, V)]
    light = [(0.45, C), (0.56, J), (1.0, V)]
    seams = (0.42, 0.60) if stitched else ()
    for side in (-1, 1):
        a = 90 - side * ang
        # heavy chain: inner, starts at the hinge
        hx = cx + side * (w / 2 + g / 2)
        out.append(chain(hx, hy, a, arm, w, heavy, seams))
        # light chain: outer, parallel, shifted outwards
        nx, ny = math.cos(math.radians(a - 90 * side)), -math.sin(math.radians(a - 90 * side))
        lx, ly = hx + nx * (w + g) * side * side, hy + ny * (w + g)
        lx = hx + side * (w + g) * math.cos(math.radians(ang))
        ly = hy + (w + g) * math.sin(math.radians(ang)) + 10 * s
        out.append(chain(lx, ly, a, arm * 0.82, w, light, (0.45,) if stitched else ()))
    if stitched:  # hinge disulphide bonds drawn as two stitches
        for k in (0, 1):
            y = hy + (6 + k * 9) * s
            out.append(f'<line x1="{cx - w:.1f}" y1="{y:.1f}" x2="{cx + w:.1f}" y2="{y:.1f}" stroke="{THREAD}" stroke-width="3.2" stroke-linecap="round" stroke-dasharray="5 3"/>')
    return "\n".join(out)


def needle(x1, y1, x2, y2, s):
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#7D8790" stroke-width="{5 * s:.1f}" stroke-linecap="round"/>'
            f'<circle cx="{x1 + (x2 - x1) * 0.1:.1f}" cy="{y1 + (y2 - y1) * 0.1:.1f}" r="{1.6 * s:.1f}" fill="#fff"/>')


# ---------------------------------------------------------------- concepts
def wordmark(x, y, size, ink, tagline=None, tag_ink=None):
    d1, x1 = text_d("Ru", x, y, size, -0.01)
    d2, x2 = text_d("stitch", x1, y, size, -0.01)
    out = f'<path d="{d1}" fill="{RUST}"/><path d="{d2}" fill="{ink}"/>'
    if tagline:
        dt, _ = text_d(tagline, x + 2, y + size * 0.42, size * 0.17, 0.02)
        out += f'<path d="{dt}" fill="{tag_ink}"/>'
    return out, x2


def svg(w, h, body, bg=None):
    b = f'<rect width="{w}" height="{h}" fill="{bg}"/>' if bg else ""
    return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" role="img" aria-label="Rustitch"><title>Rustitch</title>{b}{body}</svg>'


TAG = "Antibody assembly from de novo peptides, in Rust"


def concept_A():
    """A: the stitched Y. Ferris sews the antibody chains together."""
    def mark(ox, oy, s):
        ab = antibody(ox + 96 * s, oy + 118 * s, s)
        cr = crab(ox + 190 * s, oy + 214 * s, 0.42 * s)
        nd = needle(ox + 222 * s, oy + 168 * s, ox + 244 * s, oy + 140 * s, s)
        th = f'<path d="M{ox + 224 * s:.1f} {oy + 166 * s:.1f} Q{ox + 160 * s:.1f} {oy + 190 * s:.1f} {ox + 104 * s:.1f} {oy + 136 * s:.1f}" fill="none" stroke="{THREAD}" stroke-width="{3 * s:.1f}" stroke-dasharray="{6 * s:.1f} {4 * s:.1f}" stroke-linecap="round"/>'
        return ab + th + cr + nd
    icon = svg(256, 256, mark(0, 0, 1))
    wm, _ = wordmark(300, 168, 112, INK, TAG, "#5B6672")
    banner = svg(1100, 260, mark(10, 0, 1) + wm)
    return icon, banner


def concept_B():
    """B: the crab IS the antibody. Raised arms = Fab arms with pink V tips, body = Fc."""
    def mark(ox, oy, s):
        cx, cy = ox + 128 * s, oy + 178 * s
        out = [crab_legs(cx, cy, 0.9 * s)]
        for side in (-1, 1):
            a = 90 - side * 34
            base_x, base_y = cx + side * 30 * s, cy - 22 * s
            out.append(chain(base_x, base_y, a, 118 * s, 20 * s, [(0.5, RUST), (0.62, J), (1.0, V)], (0.5,)))
            tip_x = base_x + 118 * s * math.cos(math.radians(a))
            tip_y = base_y - 118 * s * math.sin(math.radians(a))
            out.append(claw(tip_x, tip_y, 19 * s, 90 - side * 15, fill=V))
            out.append(f'<circle cx="{tip_x:.1f}" cy="{tip_y:.1f}" r="{19 * s:.1f}" fill="none" stroke="{INK}" stroke-width="0"/>')
        out.append(crab_body(cx, cy, 0.9 * s))
        return "\n".join(out)
    icon = svg(256, 256, mark(0, 0, 1))
    wm, _ = wordmark(290, 168, 112, INK, TAG, "#5B6672")
    banner = svg(1100, 260, mark(10, 0, 1) + wm)
    return icon, banner


def concept_C():
    """C: Ferris holds up an antibody sign (like the community 'Ferris holding X' art)."""
    def mark(ox, oy, s):
        sx, sy = ox + 150 * s, oy + 82 * s
        sign = (f'<g transform="rotate(-12 {sx:.1f} {sy:.1f})">'
                f'<rect x="{sx - 62 * s:.1f}" y="{sy - 62 * s:.1f}" width="{124 * s:.1f}" height="{124 * s:.1f}" rx="{18 * s:.1f}" fill="#F7F4EE" stroke="{INK}" stroke-width="{3 * s:.1f}"/>'
                f'{antibody(sx, sy + 4 * s, 0.5 * s)}</g>')
        cr = crab(ox + 112 * s, oy + 196 * s, 0.62 * s)
        return sign + cr
    icon = svg(256, 256, mark(0, 0, 1))
    wm, _ = wordmark(290, 168, 112, INK, TAG, "#5B6672")
    banner = svg(1100, 260, mark(10, 0, 1) + wm)
    return icon, banner


def concept_D():
    """D: the name as a rearranged locus: [Ru] V · [st] D · [itch] J, joined by red stitches; Ferris on the strand."""
    def locus(ox, oy, size, labels, small=False):
        cols = [V, D, J]
        out = []
        x = ox
        boxes = []
        for lab, col in zip(labels, cols):
            tw = text_width(lab, size, -0.01) if lab else size * 0.6
            pad = size * 0.22
            boxes.append((x, tw + 2 * pad, col, lab, pad))
            x += tw + 2 * pad + size * 0.16
        end = x - size * 0.16
        h = size * 1.12
        out.append(f'<line x1="{ox - size * 0.5:.1f}" y1="{oy:.1f}" x2="{end + size * 0.5:.1f}" y2="{oy:.1f}" stroke="{INK}" stroke-width="{size * 0.07:.1f}" stroke-linecap="round"/>')
        for i, (bx, bw, col, lab, pad) in enumerate(boxes):
            out.append(f'<rect x="{bx:.1f}" y="{oy - h / 2:.1f}" width="{bw:.1f}" height="{h:.1f}" rx="{size * 0.08:.1f}" fill="{col}" stroke="{INK}" stroke-width="{size * 0.05:.1f}"/>')
            if lab:
                d, _ = text_d(lab, bx + pad, oy + size * 0.36, size, -0.01)
                out.append(f'<path d="{d}" fill="{INK}"/>')
            if i:
                gx = bx - size * 0.08
                out.append(f'<line x1="{gx - size * 0.1:.1f}" y1="{oy:.1f}" x2="{gx + size * 0.1:.1f}" y2="{oy:.1f}" stroke="{THREAD}" stroke-width="{size * 0.1:.1f}" stroke-linecap="round"/>')
                for k in (-1, 1):
                    out.append(f'<line x1="{gx:.1f}" y1="{oy + k * h * 0.62:.1f}" x2="{gx:.1f}" y2="{oy + k * h * 0.3:.1f}" stroke="{THREAD}" stroke-width="{size * 0.05:.1f}" stroke-dasharray="{size * 0.06:.1f} {size * 0.05:.1f}" stroke-linecap="round"/>')
        return "\n".join(out), end
    # icon: three empty segments V D J + Ferris sitting on the D segment
    body, end = locus(28, 186, 56, ["V", "D", "J"])
    icon = svg(256, 256, body + crab(128, 112, 0.5))
    body, end = locus(70, 150, 104, ["Ru", "st", "itch"])
    tg, _ = text_d(TAG, 72, 236, 19, 0.02)
    banner = svg(1100, 260, body + crab(end + 92, 140, 0.55) + f'<path d="{tg}" fill="#5B6672"/>')
    return icon, banner


if __name__ == "__main__":
    rows = []
    for name, fn, title in [("A", concept_A, "A · Le Y recousu"), ("B", concept_B, "B · Le crabe-anticorps"),
                            ("C", concept_C, "C · Ferris brandit un anticorps"), ("D", concept_D, "D · Le nom en locus V-D-J")]:
        icon, banner = fn()
        (OUT / f"{name}_icon.svg").write_text(icon, encoding="utf-8")
        (OUT / f"{name}_banner.svg").write_text(banner, encoding="utf-8")
        rows.append(f'<div class="row"><h2>{title}</h2><div class="r"><img src="{name}_icon.svg" width="200" class="w">'
                    f'<img src="{name}_icon.svg" width="40" class="w"><img src="{name}_banner.svg" width="620" class="w"></div></div>')
    css = ("body{margin:0;padding:12px;background:#e6e8eb;font:600 15px Segoe UI}"
           ".row{margin-bottom:10px}.r{display:flex;gap:10px;align-items:center}.w{background:#fff;padding:6px;border-radius:6px}h2{font-size:15px;margin:4px 0}")
    (OUT / "preview.html").write_text(f"<html><head><style>{css}</style></head><body>{''.join(rows)}</body></html>", encoding="utf-8")
    print("ok")
