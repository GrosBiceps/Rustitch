"""Rustitch logo, final direction F: Ferris holds up an antibody assembled from de novo peptides, over a mass spectrum."""
import math
import pathlib
import random

from concepts import INK, RUST, RUST_DARK, THREAD, TAG, claw, crab_body, crab_legs, svg, text_d

OUT = pathlib.Path(__file__).parent

V = "#E0708C"      # variable region
J = "#25A08A"      # joining region
C = "#5E80BC"      # constant region
SIL = "#E4EAF3"    # pale antibody silhouette behind the peptides
BOARD = "#FBFAF6"
MS = "#3E7BD0"


def rot(px, py, cx, cy, deg):
    a = math.radians(deg)
    dx, dy = px - cx, py - cy
    return cx + dx * math.cos(a) - dy * math.sin(a), cy + dx * math.sin(a) + dy * math.cos(a)


def peaks(x0, base, heights, step, w, color, sw):
    out = []
    for i, h in enumerate(heights):
        x = x0 + i * step
        out.append(f'<path d="M{x - w:.1f} {base:.1f} C{x - w * 0.2:.1f} {base:.1f} {x - w * 0.28:.1f} {base - h:.1f} {x:.1f} {base - h:.1f} '
                   f'C{x + w * 0.28:.1f} {base - h:.1f} {x + w * 0.2:.1f} {base:.1f} {x + w:.1f} {base:.1f}Z" fill="{color}"/>')
    out.append(f'<line x1="{x0 - step * 0.7:.1f}" y1="{base:.1f}" x2="{x0 + (len(heights) - 0.3) * step:.1f}" y2="{base:.1f}" stroke="{color}" stroke-width="{sw:.1f}" stroke-linecap="round"/>')
    return "\n".join(out)


def peptide_y(cx, cy, s, seed=21):
    """Antibody Y: pale silhouette + tiled peptide bars coloured by region (V tip, J, C) + red stitch at the hinge."""
    rnd = random.Random(seed)
    arm_len, stem_len, ang = 84 * s, 64 * s, 35
    h, gap = 9.5 * s, 3.2 * s
    lanes_arm, lanes_stem = (-1, 0, 1), (-0.5, 0.5)
    width_arm = len(lanes_arm) * h + (len(lanes_arm) - 1) * gap + 8 * s
    width_stem = len(lanes_stem) * h + (len(lanes_stem) - 1) * gap + 8 * s
    out = []
    # silhouette
    for side in (-1, 1):
        out.append(f'<g transform="translate({cx:.1f} {cy:.1f}) rotate({side * ang})">'
                   f'<rect x="{-width_arm / 2:.1f}" y="{-arm_len - 4 * s:.1f}" width="{width_arm:.1f}" height="{arm_len + width_arm / 2:.1f}" rx="{width_arm / 2:.1f}" fill="{SIL}"/></g>')
    out.append(f'<rect x="{cx - width_stem / 2:.1f}" y="{cy - 4 * s:.1f}" width="{width_stem:.1f}" height="{stem_len + 8 * s:.1f}" rx="{width_stem / 2:.1f}" fill="{SIL}"/>')

    def lane(rotate, length, offset, colfn, start=0.0):
        t = start + rnd.uniform(0.0, 0.08)
        g = [f'<g transform="translate({cx:.1f} {cy:.1f}) rotate({rotate:.1f})">']
        while t < 0.97:
            ln = min(rnd.uniform(0.2, 0.36), 1.0 - t)
            if ln < 0.08:
                break
            g.append(f'<rect x="{offset - h / 2:.1f}" y="{-(t + ln) * length:.1f}" width="{h:.1f}" height="{ln * length:.1f}" rx="{h / 2:.1f}" fill="{colfn(t + ln / 2)}"/>')
            t += ln + rnd.uniform(0.05, 0.09)
        g.append("</g>")
        return "".join(g)

    arm_col = lambda f: V if f > 0.6 else (J if f > 0.44 else C)
    for side in (-1, 1):
        for o in lanes_arm:
            out.append(lane(side * ang, arm_len, o * (h + gap), arm_col, start=0.12))
    for o in lanes_stem:
        out.append(lane(180, stem_len, o * (h + gap), lambda f: C, start=0.06))
    # hinge stitches (the disulphide bonds, drawn as two red cross-stitches)
    for k in (0, 1):
        y = cy + (2 + k * 11) * s
        out.append(f'<path d="M{cx - 9 * s:.1f} {y - 4 * s:.1f} L{cx + 9 * s:.1f} {y + 4 * s:.1f} M{cx - 9 * s:.1f} {y + 4 * s:.1f} L{cx + 9 * s:.1f} {y - 4 * s:.1f}" '
                   f'stroke="{THREAD}" stroke-width="{3.4 * s:.1f}" stroke-linecap="round"/>')
    return "\n".join(out)


def mark(ox, oy, s, spectrum_color=MS):
    """The full emblem in a 256 x 256 box (scaled by s)."""
    P = lambda x, y: (ox + x * s, oy + y * s)
    out = []
    # spectrum along the bottom
    bx, by = P(26, 238)
    out.append(peaks(bx, by, [22, 54, 30, 78, 40, 96, 34, 62, 26, 44, 18], 20.5 * s, 4.6 * s, spectrum_color, 3.2 * s))
    # crab legs and body
    cx, cy = P(128, 204)
    cs = 0.66 * s
    out.append(crab_legs(cx, cy, cs))
    out.append(crab_body(cx, cy, cs))
    # the board, tilted
    sx, sy = P(128, 84)
    half, tilt = 60 * s, -7
    board = (f'<g transform="rotate({tilt} {sx:.1f} {sy:.1f})">'
             f'<rect x="{sx - half + 4 * s:.1f}" y="{sy - half + 6 * s:.1f}" width="{2 * half:.1f}" height="{2 * half:.1f}" rx="{18 * s:.1f}" fill="{INK}" opacity="0.16"/>'
             f'<rect x="{sx - half:.1f}" y="{sy - half:.1f}" width="{2 * half:.1f}" height="{2 * half:.1f}" rx="{18 * s:.1f}" fill="{BOARD}" stroke="{INK}" stroke-width="{3.6 * s:.1f}"/>'
             f'{peptide_y(sx, sy - 2 * s, 0.6 * s)}</g>')
    # arms go behind the board, claws grip its lower corners in front
    corners = [rot(sx - half + 10 * s, sy + half - 6 * s, sx, sy, tilt), rot(sx + half - 10 * s, sy + half - 6 * s, sx, sy, tilt)]
    for side, (kx, ky) in zip((-1, 1), corners):
        ax, ay = cx + side * 46 * s, cy - 14 * s
        out.append(f'<path d="M{ax:.1f} {ay:.1f} Q{ax + side * 26 * s:.1f} {(ay + ky) / 2 + 8 * s:.1f} {kx + side * 10 * s:.1f} {ky + 16 * s:.1f}" '
                   f'fill="none" stroke="{RUST}" stroke-width="{11 * s:.1f}" stroke-linecap="round"/>')
    out.append(board)
    for side, (kx, ky) in zip((-1, 1), corners):
        # pincer opening towards the board edge, so the edge sits between the two fingers
        # claw sits just outside the corner, its open pincer pointing diagonally at the corner (gripping it)
        ccx, ccy = kx + side * 9 * s, ky + 11 * s
        out.append(claw(ccx, ccy, 17 * s, 90 + side * 45 + (0 if side < 0 else 0) if side > 0 else 45, gap=70))
    return "\n".join(out)


def wordmark(x, y, size, ink, tag_ink):
    from concepts import text_d as td
    d1, x1 = td("Ru", x, y, size, -0.01)
    d2, x2 = td("stitch", x1, y, size, -0.01)
    dt, _ = td(TAG, x + 3, y + size * 0.44, size * 0.175, 0.02)
    return f'<path d="{d1}" fill="{RUST}"/><path d="{d2}" fill="{ink}"/><path d="{dt}" fill="{tag_ink}"/>'


if __name__ == "__main__":
    icon = svg(256, 256, mark(0, 0, 1))
    banner_light = svg(1060, 270, mark(14, 7, 1) + wordmark(300, 170, 116, INK, "#5B6672"))
    banner_dark = svg(1060, 270, mark(14, 7, 1, "#6FA0E6") + wordmark(300, 170, 116, "#EEF2F6", "#A9B4BF"))
    (OUT / "F2_icon.svg").write_text(icon, encoding="utf-8")
    (OUT / "F2_banner.svg").write_text(banner_light, encoding="utf-8")
    (OUT / "F2_banner_dark.svg").write_text(banner_dark, encoding="utf-8")
    css = ("body{margin:0;padding:12px;background:#e6e8eb;font:600 14px Segoe UI}.r{display:flex;gap:12px;align-items:center;margin-bottom:12px}"
           ".w{background:#fff;padding:8px;border-radius:8px}.k{background:#0d1117;padding:8px;border-radius:8px}")
    html = ('<div class="r"><img class="w" src="F2_icon.svg" width="256"><img class="k" src="F2_icon.svg" width="256">'
            '<img class="w" src="F2_icon.svg" width="64"><img class="w" src="F2_icon.svg" width="32"><img class="k" src="F2_icon.svg" width="32"></div>'
            '<div class="r"><img class="w" src="F2_banner.svg" width="760"></div>'
            '<div class="r"><img class="k" src="F2_banner_dark.svg" width="760"></div>')
    (OUT / "preview_f2.html").write_text(f"<html><head><style>{css}</style></head><body>{html}</body></html>", encoding="utf-8")
    print("ok")
