# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 Shahbaz Afzal and the XView contributors
"""Color palettes for plots with several curves. The lists follow the ones in Origin; Nature (NPG) follows the R package ggsci."""
from __future__ import annotations

import colorsys
import re

# name: colors. Palettes in GRADIENTS run smoothly from one end to the other.
PALETTES = {k: ["#" + c for c in v.split()] for k, v in {
    "Default": "1F5FA8 C4401F 009E73 CC79A7 8A6D00 56B4E9 5B3A8E 6B7280",
    "Nature (NPG)": "E64B35 4DBBD5 00A087 3C5488 F39B7F 8491B4 91D1C2 DC0000 7E6148 B09C85",
    "Classic": "000000 FF0000 00FF00 0000FF 00FFFF FF00FF FFFF00 808000 000080 800080 800000 008000 008080 0000A0 "
               "FF8000 8000FF FF0080 FFFFFF C0C0C0 808080 FFFF80 80FFFF FF80FF 404040",
    "Color4Line": "515151 F14040 1A6FDF 37AD6B B177DE CC9900 00CBCC 7D4E4E 8E8E00 FB6501 6699CC 6FB802",
    "Color4Bar": "FDC897 9DD79D C2B2D6 FFFFA2 9ABBF3 FEB8F9 B2B791 B6E4EB",
    "Candy": "EF0000 336699 FEC211 3BC371 666699 999999 FF6666 6699CC CC6600 009999 6B67BC 99867A CC3333 669999 CC9900",
    "Bold1": "E41A1C 377EB8 4DAF4A 984EA3 FF7F00 FFFF33 A65628 F781BF 999999",
    "Bold2": "1B9E77 D95F02 7570B3 E7298A 66A61E E6AB02 A6761D 666666",
    "Moderate2": "A6CEE3 1F78B4 B2DF8A 33A02C FB9A99 E31A1C FDBF6F FF7F00 CAB2D6 6A3D9A FFFF99 B15928",
    "Paired Color": "97D7F2 07AEE3 EAA5C2 DC4959 B3D49D 35B257 EDC194 F09137 BDBEDC 626FB3 F6EDAA F9E753",
    "Rainbow7": "FF0000 FF6600 FFEE00 00FF00 007DFF 4400FF 9900FF",
    "System Color List": "F00082 FA3C3C F08228 E6AF2D E6DC32 A0E632 00DC00 00D28C 00C8C8 00A0FF 1E3CFF 6E00DC A000C8",
    "Gray Scale": "000000 404040 808080 C0C0C0 FFFFFF",
    "Fire": "300000 8B0800 E51800 FF3E1C FF5B00 FF9000 FFC600 FFFF7D",
    "Viridis": "FDE724 B4DD2B 6BCD58 35B778 1E9C88 25828D 30678D 3D4989 472777 440154",
    "Plasma": "EFF821 FCC826 FA9D3A EC7853 D7566B BC3684 9B179E 7200A8 45029E 0C0786",
    "Inferno": "FCFEA4 F7D03B FB9906 ED6825 CE4346 A42C5F 781C6D 4A0B6A 1A0B41 000003",
    "Magma": "FBFCBF FEC88C FC9366 F0605D CC3E70 9E2E7E 711F81 440F75 170F3D 000003",
    "Pumpkin Patch": "613A00 BC5E00 FF9212 FFDA5B D8E76C 90BA48 488D24 006000",
    "BlueOrange": "01756D 019E93 25C6B8 B5E8D8 FED5A9 FE8E2C D36607 9C4900",
    "Warming": "08306B 08519C 2171B5 4292C6 6BAED6 9ECAE1 C6DBEF DEEBF7 FEE0D2 FCBBA1 FC9272 FB6A4A EF3B2C CB181D "
               "A50F15 67000D",
    "RedPurple": "43001C 95003E CA324C EB6046 F99655 FED993 D5ECBB 8ECFB0 57B1AB 397DB7 584A99 292247",
    "Maple": "15572C 6A892B B7B82A EAC429 EFAE28 F47827 FA5649 FF0025",
}.items()}
GRADIENTS = {"Rainbow7", "System Color List", "Gray Scale", "Fire", "Viridis", "Plasma", "Inferno", "Magma",
             "Pumpkin Patch", "BlueOrange", "Warming", "RedPurple", "Maple"}
LINE_STYLES = ["-", (0, (5, 1.5)), (0, (1.2, 1.2)), (0, (6, 1.5, 1.2, 1.5))]


def _rgb(c):
    return [int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)]


def _hex(rgb):
    return "#" + "".join(f"{round(255 * min(1, max(0, v))):02X}" for v in rgb)


def contrast_on_white(c):
    lin = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in _rgb(c)]
    return 1.05 / (0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2] + 0.05)


def curve_colors(colors, n, spread=False, reverse=False):
    """[(color, line style), ...] for n curves.

    spread: spaced evenly over the whole palette. Otherwise in list order, and when the
    colors run out they repeat with the next line style. Shades that would vanish on
    white paper are left out.
    """
    if spread and len(colors) > 1:
        rgb = [_rgb(c) for c in colors]
        fine = []
        for k in range(257):
            x = k / 256 * (len(rgb) - 1)
            i = min(int(x), len(rgb) - 2)
            fine.append(_hex([a + (b - a) * (x - i) for a, b in zip(rgb[i], rgb[i + 1])]))
        fine = [c for c in fine if contrast_on_white(c) >= 1.3] or fine
        if reverse:
            fine.reverse()
        return [(fine[round(i * (len(fine) - 1) / max(1, n - 1))], "-") for i in range(n)]
    use = [c for c in colors if contrast_on_white(c) >= 1.06] or ["#000000"]
    if reverse:
        use = use[::-1]
    return [(use[i % len(use)], LINE_STYLES[i // len(use) % len(LINE_STYLES)]) for i in range(n)]


def shades(c):
    """Two lighter, one middle and two darker versions, like the rows in Origin's color menu."""
    h, _, s = colorsys.rgb_to_hls(*_rgb(c))
    return [_hex(colorsys.hls_to_rgb(h, l, s)) for l in (0.87, 0.75, 0.58, 0.38, 0.25)]


def parse_colors(text):
    """Hex codes in any layout: '#FF0000, 00A087 ...'"""
    return ["#" + m.upper() for m in re.findall(r"(?<![0-9A-Fa-f])#?([0-9A-Fa-f]{6})(?![0-9A-Fa-f])", text)]
