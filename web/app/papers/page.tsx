'use client';
import { useState } from 'react'; import { H1, Panel, Wait, useData } from '@/components/ui';
const D: [string, string][] = [['research_paper_ja', '論文(日本語)'], ['research_paper_en', '論文(英語)'], ['research_summary_ja', '研究結果の要約'], ['equation_guide_ja', '数式の解説書'], ['sf_application_report_ja', 'SF応用レポート(論文とは別)']];
const F: [string, string][] = [['fig01_reactivity', '反応率'], ['fig02_balance', 'パワーバランス'], ['fig05_phase_diagram', '相図'], ['fig09_bifurcation', '分岐図'], ['fig07_hysteresis', 'ヒステリシス'], ['fig10_eigen', '固有値'], ['fig11_slowing', '臨界減速'], ['fig13_escape', '確率的な切り替え'], ['fig14_spatial', '空間構造'], ['fig15_fss', 'サイズ依存性'], ['fig20_experiment', '実験との比較'], ['fig21_universal', '感度解析']];
export default function Page() {
  const [k, sk] = useState(D[0][0]), { d, err } = useData<any[]>('papers'), [q, sq] = useState(''), L = d?.filter((p) => (p.title + p.authors + p.journal).toLowerCase().includes(q.toLowerCase()));
  return <><H1 lead="いずれも未査読です。査読の模擬はAIが行ったもので、専門家の査読ではありません。">論文</H1>
    <div role="group" aria-label="文書を選ぶ" className="mb-4 flex flex-wrap gap-2">{D.map(([a, b]) => <button key={a} type="button" aria-pressed={k === a} onClick={() => sk(a)} className={`cursor-pointer rounded-md border px-4 py-2 text-sm ${k === a ? 'border-acc bg-[#16305a] font-semibold' : 'border-[#3a5380] text-mut'}`}>{b}</button>)}</div>
    <p className="mb-2"><a href={`/papers/${k}.pdf`} download>このPDFをダウンロード</a></p>
    <iframe key={k} src={`/papers/${k}.pdf`} title={D.find((x) => x[0] === k)![1]} className="h-[80vh] w-full rounded-lg border border-line bg-white" />
    <Panel className="mt-6" title="主な図"><ul className="grid gap-4 md:grid-cols-2">{F.map(([a, t]) => <li key={a}><a href={`/figures/${a}.svg`} className="block rounded bg-white p-2"><img src={`/figures/${a}.svg`} alt={t} loading="lazy" className="w-full" /></a><p className="mt-1 text-sm">{t}</p></li>)}</ul></Panel>
    <Panel className="mt-6" title="調べた文献">{L ? <><label className="mb-2 block text-sm"><span className="mb-1 block text-mut">題名・著者・雑誌名で探す</span><input type="search" value={q} onChange={(e) => sq(e.target.value)} /></label><div className="max-h-[32rem] overflow-auto"><table className="tbl"><thead><tr><th>文献</th><th>年</th><th>確認した範囲</th></tr></thead><tbody>{L.map((p) => <tr key={p.key}><td><a href={p.doi ? `https://doi.org/${p.doi}` : p.url}>{p.title}</a><br /><span className="text-mut">{p.journal}</span></td><td>{p.year}</td><td>{p.text_checked}</td></tr>)}</tbody></table></div></> : <Wait err={err} />}</Panel></>;
}
