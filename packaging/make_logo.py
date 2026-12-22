#!/usr/bin/env python3
"""Genera el logo de GenoTools (doble hélice de ADN): assets/logo/genotools.svg y genotools-256.png.

El SVG y el PNG salen de la misma geometría. Uso: python3 packaging/make_logo.py
"""
import math
from pathlib import Path
from PIL import Image, ImageDraw

OUT = Path(__file__).resolve().parent.parent / "assets" / "logo"
S = 512                      # lienzo del SVG
BG = "#0f4c75"               # fondo
STRAND_A = "#ffffff"
STRAND_B = "#6fd0ff"
RUNG = "#ffffff"
TILT = math.radians(-28)
TURNS = 1.75
AMP = 85.0
LENGTH = 200.0               # semilargo del eje de la hélice
W = 28.0                     # grosor de las hebras
N = 160                      # muestras por hebra
RUNGS = 11


def pt(t, phase):
    """Punto (x, y, profundidad) de la hebra en t∈[-1,1]."""
    a = TURNS * math.pi * (t + 1) + phase
    u, v = AMP * math.sin(a), LENGTH * t
    x = S / 2 + u * math.cos(TILT) - v * math.sin(TILT)
    y = S / 2 + u * math.sin(TILT) + v * math.cos(TILT)
    return x, y, math.cos(a)


def shapes():
    out = []  # (profundidad, tipo, datos)
    for k in range(RUNGS):
        t = -0.86 + 1.72 * k / (RUNGS - 1)
        x1, y1, d1 = pt(t, 0)
        x2, y2, _ = pt(t, math.pi)
        out.append((-2.0, "rung", (x1, y1, x2, y2)))
    for phase, color in ((0, STRAND_A), (math.pi, STRAND_B)):
        for i in range(N):
            t0, t1 = -1 + 2 * i / N, -1 + 2 * (i + 1) / N
            x0, y0, d0 = pt(t0, phase)
            x1, y1, d1 = pt(t1, phase)
            out.append(((d0 + d1) / 2, "seg", (x0, y0, x1, y1, color)))
    out.sort(key=lambda s: s[0])
    return out


def svg():
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {S} {S}">',
        f'<rect width="{S}" height="{S}" rx="112" fill="{BG}"/>',
        '<g stroke-linecap="round" fill="none">',
    ]
    for _, kind, d in shapes():
        if kind == "rung":
            parts.append(f'<line x1="{d[0]:.1f}" y1="{d[1]:.1f}" x2="{d[2]:.1f}" y2="{d[3]:.1f}" '
                         f'stroke="{RUNG}" stroke-opacity="0.55" stroke-width="{W * 0.38:.1f}"/>')
        else:
            parts.append(f'<line x1="{d[0]:.1f}" y1="{d[1]:.1f}" x2="{d[2]:.1f}" y2="{d[3]:.1f}" '
                         f'stroke="{d[4]}" stroke-width="{W:.1f}"/>')
    parts += ["</g>", "</svg>", ""]
    return "\n".join(parts)


def png(size=256, ss=4):
    k = size * ss / S
    img = Image.new("RGBA", (size * ss, size * ss), (0, 0, 0, 0))
    dr = ImageDraw.Draw(img, "RGBA")
    dr.rounded_rectangle([0, 0, size * ss - 1, size * ss - 1], radius=112 * k, fill=BG)

    def hexa(c, a=255):
        return tuple(int(c[i:i + 2], 16) for i in (1, 3, 5)) + (a,)

    def thick(x0, y0, x1, y1, w, col):
        dr.line([x0 * k, y0 * k, x1 * k, y1 * k], fill=col, width=round(w * k))
        r = w * k / 2
        for x, y in ((x0, y0), (x1, y1)):
            dr.ellipse([x * k - r, y * k - r, x * k + r, y * k + r], fill=col)

    for _, kind, d in shapes():
        if kind == "rung":
            # Se pinta en una capa aparte para que la opacidad no se acumule en los extremos.
            layer = Image.new("RGBA", img.size, (0, 0, 0, 0))
            ld = ImageDraw.Draw(layer, "RGBA")
            ld.line([d[0] * k, d[1] * k, d[2] * k, d[3] * k], fill=hexa(RUNG, 140), width=round(W * 0.38 * k))
            r = W * 0.19 * k
            for x, y in ((d[0], d[1]), (d[2], d[3])):
                ld.ellipse([x * k - r, y * k - r, x * k + r, y * k + r], fill=hexa(RUNG, 140))
            img = Image.alpha_composite(img, layer)
            dr = ImageDraw.Draw(img, "RGBA")
        else:
            thick(d[0], d[1], d[2], d[3], W, hexa(d[4]))
    return img.resize((size, size), Image.LANCZOS)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "genotools.svg").write_text(svg())
    png().save(OUT / "genotools-256.png")
    print("ok")
