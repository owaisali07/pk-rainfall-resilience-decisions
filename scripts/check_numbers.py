"""Step 5 quality check: every number in the manuscript text must trace to outputs/key_numbers.json, to an output table
embedded in the manuscript, or to a fixed design parameter of the methodology (periods, thresholds, resampling sizes) or a
bibliographic/date token. Writes outputs/number_check.csv and prints untraced numbers."""
import json, os, re
from pathlib import Path
import docx, pandas as pd

ROOT = Path(r'D:/Papers/Paper 18')
OUT = ROOT / ('outputs_dev' if os.environ.get('P18_DEV') == '1' else 'outputs')
DOC = (ROOT / '_dev_docs' if os.environ.get('P18_DEV') == '1' else ROOT) / 'Paper18_Manuscript_ESD.docx'
K = json.load(open(OUT / 'key_numbers.json', encoding='utf-8'))

ok = set()
def add(v):
    if isinstance(v, bool) or v is None:
        return
    if isinstance(v, (int, float)):
        for x in {v, round(v, 0), abs(v)}:
            for nd in (0, 1, 2, 3):
                ok.add(f'{x:.{nd}f}')
        if 0 <= abs(v) <= 1:
            for nd in (0, 1):
                ok.add(f'{100 * abs(v):.{nd}f}')
        ok.add(str(int(v)) if float(v).is_integer() else str(v))
    elif isinstance(v, dict):
        for x in v.values():
            add(x)
    elif isinstance(v, (list, tuple)):
        for x in v:
            add(x)
    elif isinstance(v, str):
        for t in re.findall(r'-?\d+(?:\.\d+)?', v):
            ok.add(t.lstrip('-'))
add(K)
# sums used in text
s_full = K['annual_1901-2025_sig_increase'] + K['annual_1901-2025_sig_decrease']; add(s_full)
add(sum(K[f'annual_{p}_sig_increase'] + K[f'annual_{p}_sig_decrease'] for p in ('1901-1950', '1951-2000', '2001-2025'))); add(3 * K['n_districts'])
V = json.load(open(OUT / 'hypothesis_verdicts.json', encoding='utf-8'))
for h, (verdict, ev) in V.items():
    add(ev)
DESIGN = set('''1 2 3 4 5 6 7 8 9 10 12 20 25 30 50 60 75 80 90 95 100 125 160 300 330 999 1000 0.05 0.10 0.5 1.0 0.75 0.8 10000 000
1-in-20 3900 3,900 40 2.0 13 14 15 64 0 4.10 2022 0.25 0.1 23.5 37 61 78 6 11'''.split())
YEARS = {str(y) for y in range(1850, 2101)}

d = docx.Document(DOC)
paras = [p.text for p in d.paragraphs]
# exclude reference list and statements (DOIs, volumes, URLs)
cut = next((i for i, t in enumerate(paras) if t.strip() == 'References'), len(paras))
start = next((i for i, t in enumerate(paras) if t.strip() == 'Abstract'), 0)   # title page holds author metadata, not results
text = '\n'.join(t for t in paras[start:cut] if not re.match(r'^\d+(\.\d+)?\s+[A-Z]', t))   # drop numbered section headings
text = re.sub(r'\[[^\]]*\]', ' ', text)                                                 # drop [placeholders]
text = re.sub(r'SSP\d-\d\.\d', ' ', text)                                               # scenario labels
text = re.sub(r'https?://\S+', ' ', text)
text = re.sub(r'\b(?:Python|Matplotlib) \d+(?:\.\d+)?', ' ', text)                     # software versions
text = re.sub(r'\([A-Z][^()]*?\d{4}[a-z]?(?:;[^()]*?\d{4}[a-z]?)*\)', ' ', text)   # author-year citations
rows = []
for m in re.finditer(r'(?<![A-Za-z\d.])\d{1,3}(?:,\d{3})+(?:\.\d+)?|(?<![A-Za-z\d.])\d+(?:\.\d+)?', text):
    tok = m.group(0).replace(',', '')
    ctx = text[max(0, m.start() - 40): m.end() + 30].replace('\n', ' ')
    src = 'key_numbers' if tok in ok else 'year' if tok in YEARS else 'design' if tok in DESIGN else ('ssp/label' if re.search(r'SSP\d-?\d?\.?\d?$|SSP', text[max(0, m.start() - 4): m.end() + 1]) else 'UNTRACED')
    rows.append(dict(number=tok, source=src, context=ctx))
R = pd.DataFrame(rows); R.to_csv(OUT / 'number_check.csv', index=False)
print(R.source.value_counts().to_string())
print(R[R.source == 'UNTRACED'].drop_duplicates('number').to_string(index=False))
