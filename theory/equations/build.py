"""python -m theory.equations.build : library.py -> equations.json / equations.md / web/public/data/equations.json"""
import ast, json, pathlib, re, textwrap
from .library import L
R = pathlib.Path(__file__).resolve().parents[2]
COMMON = [(r'n_e', 'n_e', '電子密度', 'm⁻³'), (r'f_\\alpha', r'f_\alpha', '加熱に占めるα加熱の割合', '無次元'), (r'(?<!_)\\alpha(?!\})', r'\alpha', '閉じ込めのパワー劣化指数', '無次元'), (r'S\(T|(?<![A-Za-z{])S\+', 'S(T)', '反応率の対数勾配', '無次元'), (r'\\tau_E', r'\tau_E', 'エネルギー閉じ込め時間', 's'), (r'p_\{\\rm aux\}', r'p_{\rm aux}', '外部加熱密度', 'W m⁻³'), (r'p_\\alpha', r'p_\alpha', 'α加熱密度', 'W m⁻³'), (r'p_\{\\rm br\}', r'p_{\rm br}', '制動放射損失密度', 'W m⁻³'), (r'\\sigma v', r'\langle\sigma v\rangle', '反応率係数', 'm³ s⁻¹'), (r'c_w', 'c_w', '温度から熱エネルギー密度への換算係数', 'J m⁻³ keV⁻¹'), (r'n_D', 'n_D,n_T', '重水素・三重水素の数密度', 'm⁻³'), (r'n_\{\\rm He\}', r'n_{\rm He}', 'ヘリウム灰の数密度', 'm⁻³'), (r'\\chi', r'\chi', '熱拡散率', 'm² s⁻¹'), (r'\\lambda', r'\lambda', '成長率(固有値)', 's⁻¹')]
MATH = [('Σn_jZ_j²/(n_eA_j)', r'\sum_jn_jZ_j^2/(n_eA_j)'), ('Σn_jZ_j²/n_e', r'\sum_jn_jZ_j^2/n_e'), ('(p_aux, T)', r'(p_{\rm aux},T)'), ('τ*_He/τ_E≈7.9', r'\tau_{\rm He}^*/\tau_E\approx7.9'), ('|λ₁|τ_E=4.72', r'|\lambda_1|\tau_E=4.72'), ('f_α=0.5', r'f_\alpha=0.5'), ('T_e=T_i', 'T_e=T_i'), ('τ_E', r'\tau_E'), ('τ₀', r'\tau_0'), ('θ≈T', r'\theta\approx T'), ('1/δ=0.334', r'1/\delta=0.334'), ('R_c=1.79', 'R_c=1.79'), ('L≤32', r'L\le32')]
GR = dict(zip('αβγσλχ', (r'\alpha', r'\beta', r'\gamma', r'\sigma', r'\lambda', r'\chi')))
def mathify(s):
    """本文に裸で書いた記号を $...$ に直す(α粒子・α加熱は語なので残す)"""
    o = []
    for x in re.split(r'(\$\$.*?\$\$|\$[^$]+\$)', s):
        if not x.startswith('$'):
            K = []; hold = lambda t: (K.append(t), f'\0{len(K)-1}\1')[1]
            for a, b in MATH: x = x.replace(a, hold(b)) if a in x else x
            x = re.sub(r'([αβγσλχ])(?!粒子|加熱)(=[\d.]+\d)?', lambda m: hold(GR[m[1]]+(m[2] or '')), x); x = re.sub(r'(?<![A-Za-z0-9_])([Qwa])(=\d+|≈0\.65)?(?![A-Za-z0-9_])', lambda m: hold(m[1]+(m[2] or '').replace('≈', r'\approx ')), x); x = re.sub('\0(\\d+)\1', lambda m: '$'+K[int(m[1])]+'$', x)
        o.append(x)
    return ''.join(o)
def complete(e):
    """式に現れるのに記号表にない共通記号を補う"""
    have = ' '.join(v['s'] for v in e['vars'])
    for pat, s, d, u in COMMON:
        if re.search(pat, e['tex']) and s not in have and not (e['id'] == 'slope' and s == 'S(T)') and not (s == 'n_D,n_T' and 'n_D' in have): e['vars'].append(dict(s=s, d=d, u=u))
    return e
def source(code):
    """'src/x.py: f(T), g' -> 実際の関数のソース"""
    if ':' not in code: return ''
    f, names = code.split(':', 1); p = R/f.strip()
    if not p.exists() or not f.startswith('src'): return ''
    t = p.read_text(encoding='utf8'); out = []
    want = re.findall(r'([A-Za-z_]\w*)(?:\.(\w+))?', re.sub(r'\([^)]*\)', '', names)); defs = {}
    for n in ast.walk(ast.parse(t)):
        if isinstance(n, (ast.FunctionDef, ast.ClassDef)): defs.setdefault(n.name, n)
    for a, b in want:
        n = defs.get(b or a)
        if n: s = ast.get_source_segment(t, n); out.append(textwrap.dedent(s) if len(s.splitlines()) < 45 else '\n'.join(s.splitlines()[:30])+'\n    ...')
    return '\n'.join(out)
SUP = str.maketrans('⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺', '0123456789-+')
def tx(s):
    """本文 -> LaTeX($...$ は保つ)"""
    o = []
    for x in re.split(r'(\$[^$]+\$)', s):
        if x.startswith('$'): o.append(x); continue
        x = re.sub(r'([\\&%#_{}])', lambda m: {'\\': r'\textbackslash{}'}.get(m[1], '\\'+m[1]), x); x = re.sub('[⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺]+', lambda m: '$^{'+m[0].translate(SUP)+'}$', x)
        for a, b in {'^(1/2)': '$^{1/2}$', '^(-1/2)': '$^{-1/2}$', '√': r'$\surd$', '₁': '$_1$', '₀': '$_0$', '₄': '$_4$', 'ⱼ': '$_j$', '²': '$^2$', '~': r'\textasciitilde{}'}.items(): x = x.replace(a, b)
        o.append(x)
    return ''.join(o)
INTRO = {'1': '出発点は、原子核どうしが反応する回数である。反応の回数が温度で急に増えることが、このあと出てくる不安定性、跳び移り、ヒステリシスのすべての原因になる。', '2': 'プラズマは絶えず冷えている。ここでは、熱の量、熱の逃げ方、出力の良さを定義する。$\\tau_E$ だけは第一原理から導けず、実験から決める量である。', '3': '加熱と損失をつなぐと、温度についての1本の微分方程式になる。その釣り合い点と安定性を調べる。', '4': '釣り合い点が生まれたり消えたりする条件を調べる。普遍的な標準形、臨界指数、ヒステリシスの法則はここから出る。', '5': '現実に近づけるため、電子とイオンの温度差、燃料の消費、He灰、閉じ込めの遷移を加える。変数が増えると、1変数では起こりえなかった振動が現れる。', '6': '揺らぎを入れると、状態は確率的に切り替わりうる。その頻度を計算する。', '7': '最後に空間の広がりを入れる。装置を大きくすると何が起こるかを調べ、分岐と相転移を区別する。'}
def guide():
    o = [r'''\documentclass[10.5pt,a4paper]{ltjsarticle}
\usepackage[haranoaji]{luatexja-preset}
\input{../preamble.tex}
\usepackage{fvextra}
\fvset{breaklines,breakanywhere,fontsize=\scriptsize,frame=single,rulecolor=\color{gray}}
\emergencystretch=3em
\title{数式の解説書\\\large 核融合の点火を、反応率から相転移の判定まで導く}
\author{}\date{2026年12月30日\\未査読}
\begin{document}\maketitle
この文書では、研究で使った'''+str(len(L))+r'''本の式を、使う順に導く。各式について、意味、記号、導出、仮定、使えない場合、実装を示す。コードは、計算に使った実物をそのまま載せた。

\paragraph{記号の約束} 温度は keV、密度は m$^{-3}$、それ以外はSI単位とする。温度の点は時間微分($\dot T$)、ダッシュは温度微分($S'$)を表す。
\paragraph{2つの規約} 放射による損失は二重に数えやすい。\textbf{規約A}では$\tau_E$を輸送だけの時間とし、制動放射を別に引く。\textbf{規約B}では$\tau_E$が全損失を表すとし、制動放射を引かない。どちらを使うかを式ごとに明記した。
\paragraph{全体の流れ} 反応率の対数勾配$S(T)$が温度とともに下がる。低温では加熱の増え方が損失に勝ち、高温では負ける。このため釣り合い点が複数生まれ、分岐とヒステリシスが起こる。最後に、これが統計力学の相転移かどうかを、大きさへの依存で判定する。
\tableofcontents
''']; g = None; bib = (R/'literature/references.bib').read_text(encoding='utf8')
    for e in L:
        if e['group'] != g: g = e['group']; o += [rf'\section{{{g[2:]}}}', INTRO[g[0]]]
        o += [rf"\subsection{{{e['name'].replace('α', 'α')}}}", r'\begin{equation}'+(e['tex'] if 'aligned' in e['tex'] else e['tex'])+r'\end{equation}', tx(e['meaning']), r'\begin{center}\small\begin{tabular}{@{}lp{0.52\linewidth}l@{}}\toprule 記号 & 意味 & 単位\\\midrule', *[f"${v['s']}$ & {tx(v['d'])} & {tx(v['u'])}\\\\" for v in e['vars']], r'\bottomrule\end{tabular}\end{center}', r'\paragraph{導出}\mbox{}\par']
        o += [r'\['+s[2:-2]+r'\]' if s.startswith('$$') else tx(s)+r'\par' for s in e['steps']]
        o += [r'\paragraph{仮定} '+tx(e['assume']), r'\paragraph{使えない場合} '+tx(e['limits']), r'\paragraph{確認したこと} '+tx(e['check'])]
        if e['refs']: o.append(r'\paragraph{文献} '+r'\cite{'+','.join(e['refs'])+'}')
        o.append(r'\paragraph{実装} '+r'\texttt{'+tx(e['code'])+'}')
        if e['src']: o.append('\\begin{Verbatim}\n'+e['src']+'\n\\end{Verbatim}')
    o.append(r'\bibliographystyle{unsrtnat}\bibliography{references}\end{document}'); (R/'paper/japanese/equations_guide.tex').write_text('\n\n'.join(o), encoding='utf8')
def main():
    for e in L:
        complete(e); e.update({k: mathify(e[k]) for k in ('meaning', 'assume', 'limits', 'check')}); e['steps'] = [mathify(s) for s in e['steps']]; [v.update(d=mathify(v['d'])) for v in e['vars']]
    for e in L: e['src'] = source(e['code'])
    guide(); s = json.dumps(L, ensure_ascii=False, indent=1); (R/'theory/equations/equations.json').write_text(s, encoding='utf8')
    w = R/'web/public/data'; w.mkdir(parents=True, exist_ok=True); (w/'equations.json').write_text(s, encoding='utf8')
    o = ['# 数式一覧', '', '`library.py` から自動生成。編集は `library.py` で行う。', '']; g = None
    for e in L:
        if e['group'] != g: g = e['group']; o += [f'## {g}', '']
        o += [f"### {e['name']}", '', f"$$\n{e['tex']}\n$$", '', e['meaning'], '', '| 記号 | 意味 | 単位 |', '|---|---|---|', *[f"| ${v['s']}$ | {v['d']} | {v['u']} |" for v in e['vars']], '', '**導出**', '']
        for t in e['steps']: o += [t, '']
        o += [f"**仮定**: {e['assume']}", '', f"**適用限界**: {e['limits']}", '', f"**コード**: `{e['code']}`", '', f"**確認**: {e['check']}", '', *([f"**文献**: {', '.join(e['refs'])}", ''] if e['refs'] else [])]
    (R/'theory/equations/equations.md').write_text('\n'.join(o), encoding='utf8'); print(len(L), 'equations')
if __name__ == '__main__': main()
