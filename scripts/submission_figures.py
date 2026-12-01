"""Journal figure files for Environment Systems and Decisions (Springer artwork rules): manuscript numbering Fig1-Fig8,
combination art as RGB TIFF (LZW) at >= 600 dpi and <= 174 mm wide / <= 234 mm high, plus the vector PDF of each figure.
Supplementary figures go in ESM_1.pdf and are not supplied separately."""
import shutil, sys
from pathlib import Path
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
ROOT = Path(__file__).resolve().parents[1]; FIG = ROOT / 'outputs' / 'figures'; DST = ROOT / 'submission' / 'figures'
DST.mkdir(parents=True, exist_ok=True)
# manuscript number -> notebook figure file (order of first citation in the text)
MAP = {1: 'Fig8_methodology_flowchart', 2: 'Fig1_study_area_gauge_support', 3: 'Fig3_trend_maps_annual', 4: 'Fig4_moving_window_ITA',
       5: 'Fig2_climatology', 6: 'Fig5_resilience_index', 7: 'Fig6_decision_layer', 8: 'Fig7_future_outlook'}
MAXW, MAXH = 174 / 25.4, 234 / 25.4
for n, stem in MAP.items():
    src = ROOT / 'methodology_flowchart.png' if n == 1 else FIG / f'{stem}.png'
    im = Image.open(src).convert('RGB'); w, h = im.size
    dpi = max(600, w / MAXW, h / MAXH)            # print size fits 174 x 234 mm without resampling
    im.save(DST / f'Fig{n}.tif', compression='tiff_lzw', dpi=(dpi, dpi))
    shutil.copy(FIG / f'{stem}.pdf', DST / f'Fig{n}.pdf')
    print(f'Fig{n}.tif <- {src.name}: {w}x{h} px, {dpi:.0f} dpi, {w / dpi * 25.4:.0f} x {h / dpi * 25.4:.0f} mm')
