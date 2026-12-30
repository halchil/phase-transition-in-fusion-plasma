'use client';
import { useState } from 'react'; import { H1, Rich, Select, Tex, Wait, useData } from '@/components/ui';
export default function Page() {
  const { d, err } = useData<any[]>('equations'), pp = useData<any[]>('papers').d, [g, sg] = useState('all'), [q, sq] = useState('');
  if (!d) return <><H1>数式</H1><Wait err={err} /></>;
  const G = [...new Set(d.map((e) => e.group))] as string[], L = d.filter((e) => (g === 'all' || e.group === g) && (e.name + e.meaning + e.vars.map((v: any) => v.d).join()).toLowerCase().includes(q.toLowerCase()));
  return <><H1 lead={`この研究で使った${d.length}本の式です。開くと、記号と単位、導出、仮定、使えない場合、対応するコードを確認できます。`}>数式</H1>
    <div className="mb-4 flex flex-wrap items-end gap-4"><Select label="分野" v={g} set={sg} opts={[['all', 'すべて'], ...G.map((x) => [x, x] as [string, string])]} /><label className="mb-3 text-sm"><span className="mb-1 block text-mut">名前や記号の意味で探す</span><input type="search" value={q} onChange={(e) => sq(e.target.value)} /></label></div>
    {!L.length && <p>当てはまる式はありません。</p>}
    <div className="space-y-3">{L.map((e) => <details key={e.id} id={e.id} className="rounded-lg border border-line bg-panel p-4"><summary className="cursor-pointer"><span className="font-semibold">{e.name}</span><span className="block"><Tex t={e.tex} block /></span><span className="block text-sm text-mut"><Rich s={e.meaning} /></span></summary>
      <div className="mt-4 space-y-4 border-t border-line pt-4"><div className="overflow-x-auto"><table className="tbl"><thead><tr><th>記号</th><th>意味</th><th>単位</th></tr></thead><tbody>{e.vars.map((v: any) => <tr key={v.s}><td><Tex t={v.s} /></td><td><Rich s={v.d} /></td><td>{v.u}</td></tr>)}</tbody></table></div>
        <section><h3 className="font-semibold">導出</h3>{e.steps.map((s: string, i: number) => <div key={i} className="my-2"><Rich s={s} /></div>)}</section>
        {[['仮定', e.assume], ['使えない場合', e.limits], ['確認したこと', e.check]].map(([a, b]) => <section key={a}><h3 className="font-semibold">{a}</h3><p><Rich s={b} /></p></section>)}
        <section><h3 className="font-semibold">コード</h3><code className="text-sm text-acc">{e.code}</code>{e.src && <pre className="mt-2 max-h-80 overflow-auto rounded border border-line bg-[#081225] p-3 text-xs leading-5"><code>{e.src}</code></pre>}</section>
        {e.refs.length > 0 && <section><h3 className="font-semibold">文献</h3><ul className="text-sm">{e.refs.map((r: string) => { const p = pp?.find((x) => x.key === r); return <li key={r}>{p ? <>{String(p.authors).split(/;|,| and /)[0]} ほか、<a href={p.doi ? `https://doi.org/${p.doi}` : p.url}>{p.title}</a>({p.year})</> : r}</li>; })}</ul></section>}</div></details>)}</div></>;
}
