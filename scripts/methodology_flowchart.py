"""Methodology flowchart: 125-year rainfall trend, variability and resilience across Pakistan's 160 districts
(same visual style as Papers 4-10).
Run:  python methodology_flowchart.py          -> methodology_flowchart.png
      python methodology_flowchart.py --mono   -> methodology_flowchart_bw.png (IEEE document)"""
import sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Polygon

OUT = r'D:/Papers/Paper 18/methodology_flowchart.png'
plt.rcParams['font.family'] = 'Arial'
fig = plt.figure(figsize=(7.4, 9.9), dpi=600)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(136, 0); ax.axis('off')
INK = '#1f1f1f'
COL = dict(inp=('#e3eef9', '#2f6aa6'), proc=('#fdf1dc', '#c8862a'), dec=('#fbe3e3', '#b8383b'),
           integ=('#ece6f5', '#6c4a9e'), out=('#e5f2e1', '#3c8a3a'))


def box(x, y, w, h, kind, text, fs=7.8, bold=True):
    fc, ec = COL[kind]
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle='round,pad=0,rounding_size=1.6', fc=fc, ec=ec, lw=1.5))
    ax.text(x, y, text, ha='center', va='center', fontsize=fs, color=INK, fontweight='bold' if bold else 'normal', linespacing=1.22)


def inp(x, y, w, h, text, fs=7.8):
    fc, ec = COL['inp']; s = 2.0
    ax.add_patch(Polygon([[x - w / 2 + s, y - h / 2], [x + w / 2 + s, y - h / 2], [x + w / 2 - s, y + h / 2], [x - w / 2 - s, y + h / 2]],
                         closed=True, fc=fc, ec=ec, lw=1.5))
    ax.text(x, y, text, ha='center', va='center', fontsize=fs, color=INK, fontweight='bold', linespacing=1.22)


def diamond(x, y, w, h, text):
    fc, ec = COL['dec']
    ax.add_patch(Polygon([[x, y - h / 2], [x + w / 2, y], [x, y + h / 2], [x - w / 2, y]], closed=True, fc=fc, ec=ec, lw=1.5))
    ax.text(x, y, text, ha='center', va='center', fontsize=7.8, color=INK, fontweight='bold', linespacing=1.2)


def arrow(pts):
    xs, ys = zip(*pts)
    ax.plot(xs, ys, color='#444', lw=1.2, solid_capstyle='butt')
    ax.annotate('', xy=pts[-1], xytext=pts[-2], arrowprops=dict(arrowstyle='-|>', color='#444', lw=1.2, mutation_scale=10))


def label(x, y, t, **kw):
    ax.text(x, y, t, fontsize=7.8, style='italic', color='#444', **kw)


A, B, W = 26, 74, 45
if '--title' in sys.argv:   # journal artwork rules: no titles inside figures (title only for the IEEE design document)
    ax.text(50, 2.5, '125 years of rainfall across Pakistan\u2019s 160 districts (1901\u20132025)', ha='center', fontsize=9.8,
            fontweight='bold', color='#333')
ax.text(A, 7, 'Data and quality control', ha='center', fontsize=8.8, fontweight='bold', color='#555')
ax.text(B, 7, 'Trend, variability and resilience', ha='center', fontsize=8.8, fontweight='bold', color='#555')

# left: data and QC
inp(A, 16, W, 11, 'CRU TS 4.10 (pre + station count),\nGPCC v2022 (+ gauges), 1901\u20132025;\nCHIRPS, ERA5-Land, CPC, IMERG; GHCN-D')
box(A, 31, W, 8, 'proc', 'Area-weighted series for 160 districts;\nannual, JJAS, DJF, MAM, ON, Rabi')
diamond(A, 45, 28, 10, 'Gauge-supported\ndistrict-year?')
box(A, 60, W, 8, 'proc', 'Reliable-start year per district;\ntrends on all vs supported years')
box(A, 74, W, 8, 'proc', 'Homogeneity: Pettitt, SNHT, Buishand,\nvon Neumann (break if \u2265 2 agree)')
arrow([(A, 21.5), (A, 27)]); arrow([(A, 35), (A, 40)])
arrow([(A, 50), (A, 56)]); label(A + 1.5, 53.5, 'Yes / flag')
arrow([(A, 64), (A, 70)])
ax.plot([A - 14, 1.5, 1.5], [45, 45, 60], color='#444', lw=1.2)
arrow([(1.5, 60), (A - W / 2, 60)]); label(2.5, 43.5, 'No: mark\nunsupported', va='bottom')

# right: analysis
box(B, 16, W, 9, 'proc', 'Trends: MK, modified MK (Hamed\u2013Rao),\nSen slope, ITA; full period and\n1901\u201350 / 1951\u20132000 / 2001\u201325; FDR')
box(B, 31, W, 8, 'proc', 'Moving-window trend matrix\n(start \u00d7 end year, \u2265 30 years)')
box(B, 45, W, 8, 'proc', 'Variability: CV, PCI, SAI, wet/dry\nyears; 30-year running statistics')
box(B, 60, W, 9, 'proc', 'Rainfall Resilience Index: reliability,\nstability, evenness, recovery, trend\nsafety; change between sub-periods')
box(B, 74, W, 8, 'proc', 'Wavelet power and coherence with\nONI, DMI, PDO, AMO')
for y0, y1 in [(20.5, 27), (35, 41), (49, 55.5), (64.5, 70)]:
    arrow([(B, y0), (B, y1)])
ax.plot([A + W / 2, 50, 50], [74, 74, 16], color='#444', lw=1.2)
arrow([(50, 16), (B - W / 2, 16)])

# integration
ax.text(50, 84.5, 'Agreement, validation and decision layer', ha='center', fontsize=9.2, fontweight='bold', color='#555')
arrow([(A, 78), (A, 88)]); arrow([(B, 78), (B, 88)])
box(50, 93, 92, 10, 'integ', 'Dataset agreement (CRU vs GPCC; CHIRPS / ERA5-Land / CPC / IMERG since 1981); GHCN-D validation;\n'
    'block-bootstrap CIs; sensitivity to gauge screening, sub-period limits and index weights')
arrow([(50, 98), (50, 102)])
box(50, 107, 92, 9, 'integ', 'Decision layer: hazard × exposure × vulnerability → entropy-TOPSIS priority (Monte Carlo\n'
    'robustness); rainfall value-at-risk (PKR); adaptation-finance allocation test; CMIP6 outlook')
ax.plot([50, 50], [111.5, 115], color='#444', lw=1.2)
ax.plot([17, 83], [115, 115], color='#444', lw=1.2)
for x in (17, 50, 83):
    arrow([(x, 115), (x, 118.5)])
for x, t in [(17, 'District trends and\nresilience change,\n1901\u20132025'), (50, 'District priority\nlist and value-\nat-risk (PKR)'),
             (83, 'Allocation of\nadaptation finance\nand insurance')]:
    box(x, 125.5, 30, 12, 'out', t)

if '--mono' in sys.argv:  # black-and-white variant for IEEE-style documents
    from matplotlib.text import Annotation, Text
    from matplotlib.lines import Line2D
    from matplotlib.colors import to_hex
    GRAY = {COL['integ'][0]: '#e6e6e6', COL['out'][0]: '#f2f2f2'}
    for a in ax.get_children():
        if isinstance(a, Annotation):
            if a.arrow_patch is not None:
                a.arrow_patch.set_color('black')
        elif isinstance(a, Text):
            a.set_color('black')
        elif isinstance(a, Line2D):
            a.set_color('black')
        elif isinstance(a, (FancyBboxPatch, Polygon)):
            a.set_facecolor(GRAY.get(to_hex(a.get_facecolor()), '#ffffff')); a.set_edgecolor('black')
    OUT = OUT.replace('.png', '_bw.png')
fig.savefig(OUT, dpi=600, facecolor='white', bbox_inches='tight', pad_inches=0.05)
print('saved', OUT)
