"""保存済みの結果を検査する:  python -m src.analysis.validate
実験の記録、データのハッシュ値、数値の健全性、論文の数値、結論の前提を調べる。1つでも失敗すれば終了コード1。"""
import csv, hashlib, json, math, pathlib, re
R = pathlib.Path(__file__).resolve().parents[2]; T = lambda n: json.loads((R/f'results/tables/{n}.json').read_text(encoding='utf8')); OUT = []
def check(name, ok, detail=''): OUT.append(bool(ok)); print('OK  ' if ok else 'FAIL', name, detail)
def finite(x): return all(map(finite, x.values() if isinstance(x, dict) else x)) if isinstance(x, (dict, list)) else not (isinstance(x, float) and (math.isnan(x) or math.isinf(x)))
def main():
    from experiments.run_all import code_hash
    from experiments.common import A, B
    from src.models import zero_d as z
    from paper import numbers
    m = json.loads((R/'results/run_manifest.json').read_text(encoding='utf8')); runs, h = m['runs'], code_hash()
    check('実験24件がすべて成功', len(runs) == 24 and all(r['status'] == 'ok' for r in runs.values()), f'{len(runs)}件')
    old = [k for k, r in runs.items() if r['code'] != h]; check('結果が現在のコードで計算されている', not old, ' '.join(old))
    check('full設定で計算されている', all(r['profile'] == 'full' for r in runs.values()))
    for r in csv.DictReader((R/'data/data_manifest.csv').open(encoding='utf8')):
        if re.fullmatch('[0-9a-f]{64}', r['sha256'] or ''):
            p = R/r['path']; check('データのハッシュ値: '+r['dataset_id'], p.exists() and hashlib.sha256(p.read_bytes()).hexdigest() == r['sha256'], '' if p.exists() else '未取得(scripts/fetch_data.ps1)')
    bad = [p.stem for p in (R/'results/tables').glob('exp*.json') if not finite(json.loads(p.read_text(encoding='utf8')))]; check('結果にNaN・無限大がない', not bad, ' '.join(bad))
    f = R/'results/tables/quoted_numbers.json'; before = f.read_text(encoding='utf8') if f.exists() else ''; numbers.build(); check('論文の数値が結果と一致(食い違えば更新済み。paper.buildを再実行)', before == f.read_text(encoding='utf8'))
    text = ''.join((R/p).read_text(encoding='utf8') for p in ('paper/english/main.tex', 'paper/japanese/main.tex', 'paper/japanese/summary.tex', 'paper/japanese/sf_report.tex')); N = set(json.loads(f.read_text(encoding='utf8'))); used = set(re.findall(r'\\N([A-Za-z]+)', text)); check('論文が使う数値マクロがすべて定義済み', used <= N, ' '.join(used-N))
    for nm, p in (('A', A), ('B', B)): c, s = z.cusp(p), T('exp05')[nm]; q = c if isinstance(c, dict) else c._asdict(); check(f'カスプの再計算(規約{nm})', abs(q['T']/s['T']-1) < 1e-3 and abs(q['Q']/s['Q']-1) < 1e-2, f"T={q['T']:.3f} keV, Q={q['Q']:.2f}")
    e = T('exp20'); check('双安定域に達した実験点がない', e['max_ntau_over_cusp'] < 1, f"最大 {e['max_ntau_over_cusp']:.2f}")
    s = [q for q in T('exp15')['size'] if q['kind'].startswith('transport')]; g = [q['lam'][1]*q['tauE'] for q in s]; check('拡散損失では固有値の間隔が大きさによらない', max(g)/min(g)-1 < 1e-3 if min(g) > 0 else abs(min(g)/max(g)-1) < 1e-3, f'{len(g)}通りの半径')
    r = T('exp24')['relax']; check('緩和時間が理論と一致(2つの定義とも)', max(abs(q[k]/q['theory_'+k]-1) for q in r for k in ('heating', 'loss')) < 5e-3)
    print(f'{sum(OUT)}/{len(OUT)} 合格'); raise SystemExit(not all(OUT))
if __name__ == '__main__': main()
