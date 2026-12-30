import './globals.css'; import 'katex/dist/katex.min.css'; import type { Metadata } from 'next'; import Nav from '@/components/Nav';
export const metadata: Metadata = { title: '核融合の点火は相転移か', description: '核融合プラズマの自己点火を分岐理論・統計物理・公開実験データで調べた数値研究(未査読)' };
export default function Root({ children }: { children: React.ReactNode }) {
  return <html lang="ja"><body><Nav /><main className="px-4 py-6 sm:px-8 lg:ml-48 lg:py-8"><div className="mx-auto max-w-6xl">{children}</div><footer className="mx-auto mt-12 max-w-6xl border-t border-line pt-4 text-sm text-mut">未査読の研究報告です。AIを使って作成しました。シミュレーションの結果は実験データではありません。</footer></main></body></html>;
}
