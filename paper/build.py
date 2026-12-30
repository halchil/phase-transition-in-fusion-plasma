"""python -m paper.build : numbers -> LaTeX -> dist/*.pdf. Fails on undefined references, missing glyphs or LaTeX errors."""
import os, pathlib, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from . import numbers
R = pathlib.Path(__file__).resolve().parents[1]
DOCS = {'english/main': 'research_paper_en', 'japanese/main': 'research_paper_ja', 'japanese/summary': 'research_summary_ja', 'japanese/equations_guide': 'equation_guide_ja', 'japanese/sf_report': 'sf_application_report_ja'}
def one(k):
    d, n = (R/'paper'/k).parent, pathlib.Path(k).name; eng = '-lualatex' if d.name == 'japanese' else '-pdf'
    p = subprocess.run(['latexmk', '-g', eng, '-interaction=nonstopmode', '-halt-on-error', '-outdir=build', n+'.tex'], cwd=d, capture_output=True, env={**os.environ, 'BIBINPUTS': (R/'literature').as_posix()+';'}); f = d/'build'/(n+'.log'); log = f.read_text(encoding='utf8', errors='replace') if f.exists() else ''
    j = log.replace('\n', ''); bad = [x for x in re.findall(r'(?:LaTeX|Package natbib) Warning: [^.]*undefined', j)]+re.findall(r'Missing character: .{0,80}', log)
    over = [float(x) for x in re.findall(r'Overfull \\hbox \(([\d.]+)pt', log) if float(x) > 5]
    if p.returncode: bad.append('LaTeX error: '+'\n'.join(re.findall(r'^!.*(?:\n.*){3}', log, re.M)[:2]) or p.stdout.decode('utf8', 'replace')[-600:])
    if not p.returncode: (R/'dist').mkdir(exist_ok=True); shutil.copy(d/'build'/(n+'.pdf'), R/'dist'/(DOCS[k]+'.pdf'))
    return k, bad, over
if __name__ == '__main__':
    numbers.build(); ks = [k for k in DOCS if (R/'paper'/(k+'.tex')).exists() and (len(sys.argv) < 2 or any(a in k for a in sys.argv[1:]))]; fail = 0
    with ThreadPoolExecutor(5) as ex:
        for k, bad, over in ex.map(one, ks): print(k, 'OK' if not bad else bad[:6], 'overfull:', over); fail += bool(bad)
    sys.exit(fail)
