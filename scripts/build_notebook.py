"""Assemble notebook_src/p00..p09 (jupytext percent format) into Paper18_Analysis.ipynb and optionally execute it.
Usage:  python build_notebook.py [--execute]"""
import subprocess, sys
from pathlib import Path

ROOT = Path(r'D:/Papers/Paper 18')
parts = sorted((ROOT / 'notebook_src').glob('p[0-9][0-9]_*.py'))
src = ROOT / 'notebook_src' / 'Paper18_Analysis.py'
src.write_text('\n\n'.join(p.read_text(encoding='utf-8') for p in parts), encoding='utf-8')
nb = ROOT / 'Paper18_Analysis.ipynb'
py = sys.executable
subprocess.run([py, '-m', 'jupytext', '--from', 'py:percent', '--to', 'ipynb', '--output', str(nb), str(src)], check=True)
print('built', nb, 'from', [p.name for p in parts])
if '--execute' in sys.argv:
    subprocess.run([py, '-m', 'jupyter', 'nbconvert', '--to', 'notebook', '--execute', '--inplace',
                    '--ExecutePreprocessor.timeout=-1', '--ExecutePreprocessor.kernel_name=python3', str(nb)], check=True)
    print('executed in place with outputs:', nb)
