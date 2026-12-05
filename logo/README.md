<img src="rustitch_icon.svg" alt="Rustitch" width="96" align="right">

# Rustitch logo

Ferris, the Rust crab, holds up an antibody built only from short de novo peptides, above a mass spectrum.
The peptides are coloured by the region they land on (V pink, J green, C blue), and two red stitches mark the
hinge: Rustitch stitches de novo peptides into antibody chains on germline templates.

| File | Use |
|---|---|
| `rustitch_banner.svg` / `.png` | README header, light background |
| `rustitch_banner_dark.svg` / `.png` | README header, dark background |
| `rustitch_icon.svg` / `.png` (512 px) | avatar, favicon, slides |
| `rustitch_social_preview.png` (1280 x 640) | GitHub social preview (Settings > General > Social preview) |

Everything is plain SVG paths: no font is needed to display it. The text is Inter (SIL Open Font License),
converted to outlines. The README shows one banner per GitHub theme (`#gh-light-mode-only` /
`#gh-dark-mode-only`), which follows the GitHub theme setting rather than the operating system.

Regenerate: `python source/make_final.py source/rustitch_kit_logo_svg.html .` (needs matplotlib and the static
Inter ExtraBold and SemiBold files in `source/font/`, made from the Inter variable font with
`fontTools.varLib.instancer`). The icon artwork lives in `source/rustitch_kit_logo_svg.html`.

Ferris the crab is in the public domain (Karen Rustad Tölva, CC0). The logo itself is released under the MIT
license, like the rest of Rustitch.
