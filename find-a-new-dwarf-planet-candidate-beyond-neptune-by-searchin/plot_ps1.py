"""Render a portable SVG directly from the archived measurements."""
from pathlib import Path
from html import escape
from verify_ps1 import read

ink, light, grid = '#12263c', '#516375', '#dae2ea'
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="980" height="454" viewBox="0 0 980 454">',
       '<title>Within-night motion in earlier Pan-STARRS images</title>',
       '<desc>MA352 peaks near predicted speed, with a much higher response than a stationary path. MG352 has a shallower peak.</desc>',
       '<rect width="980" height="454" fill="#ffffff"/>',
       '<g font-family="DejaVu Sans, Arial, sans-serif">']


def label(x, y, text, size=15, weight=400, color=light, anchor='start'):
    svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" '
               f'font-weight="{weight}" text-anchor="{anchor}">{escape(str(text))}</text>')


def line(x1, y1, x2, y2, color=grid, width=1, dash='none'):
    svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" '
               f'style="stroke:{color};stroke-width:{width};stroke-dasharray:{dash}"/>')


def x(k):
    return 87 + (k + 2.5) * 128


def y(v):
    return 347 - v * 163


label(32, 40, 'Which speed best aligns the images?', 26, 700, ink)
label(32, 70, 'Mean filtered response across the first and last exposure of each night', 17)
for v in [0, .5, 1, 1.5]:
    line(x(-2.5), y(v), x(2.5), y(v))
    label(73, y(v) + 5, f'{v:.1f}', 14, anchor='end')
for k in [-2, -1, 0, 1, 2]:
    line(x(k), y(1.5), x(k), y(0), '#909fb0' if abs(k) <= 1 else grid, 1, '4 5')
    label(x(k), 368, str(k).replace('-', '−'), 14, anchor='middle')
for k, text in [(-1, 'Reversed'), (0, 'Stationary'), (1, 'Predicted')]:
    label(x(k), 389, text, 14, 600, ink, 'middle')
label(407, 428, 'Displacement relative to the orbital prediction', 16, 600, ink, 'middle')
for i, (tag, color, count) in enumerate([('2025_MA352', '#006f78', 24), ('2025_MG352', '#a84a12', 21)]):
    data = [(float(r['scale']), float(r['all'])) for r in read(tag, 'speed')]
    pts = ' L '.join(f'{x(t):.2f},{y(v):.2f}' for t, v in data)
    svg.append(f'<path style="fill:none;stroke:{color};stroke-linejoin:round;stroke-width:3.5" d="M {pts}"/>')
    best, height = max(data, key=lambda p: p[1])
    svg.append(f'<circle cx="{x(best)}" cy="{y(height)}" r="5.5" fill="{color}" stroke="white" stroke-width="1.5"/>')
    top = 139 + 117 * i
    line(756, top - 6, 778, top - 6, color, 4)
    label(788, top, tag.replace('_', ' '), 18, 700, color)
    label(788, top + 26, f'{count} nights', 15)
    label(788, top + 50, f'Peak at {best:.2f}×', 15, 600, ink)
svg.append('</g></svg>')
Path('measurements/speed.svg').write_text('\n'.join(svg) + '\n')
