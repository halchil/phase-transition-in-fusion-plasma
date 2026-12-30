'use client';
import { usePathname } from 'next/navigation';
const N = [['/', '研究の概要'], ['/simulator', 'プラズマ計算'], ['/phase', '相図'], ['/bifurcation', '分岐'], ['/critical', '臨界現象'], ['/spatial', '空間構造'], ['/experiments', '実験との比較'], ['/equations', '数式'], ['/papers', '論文']];
export default function Nav() {
  const p = usePathname().replace(/\/$/, '') || '/';
  return (
    <nav aria-label="主メニュー" className="border-line bg-panel lg:fixed lg:inset-y-0 lg:left-0 lg:w-48 lg:border-r lg:py-6 border-b">
      <p className="hidden px-5 pb-4 text-sm leading-6 text-mut lg:block">核融合の点火は<br />相転移か</p>
      <ul className="flex overflow-x-auto lg:block">
        {N.map(([h, t]) => <li key={h} className="shrink-0"><a href={h === '/' ? h : h + '/'} aria-current={p === h ? 'page' : undefined} className={`block px-5 py-3 text-sm no-underline lg:py-2 ${p === h ? 'bg-[#16305a] font-semibold text-white' : 'text-mut hover:text-white'}`}>{t}</a></li>)}
      </ul>
    </nav>
  );
}
