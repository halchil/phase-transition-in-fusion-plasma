import n from '@/public/data/numbers.json';
const N = n as Record<string, string>;
const R: [string, string, string][] = [
  ['点火は分岐として説明できる', `温度がある値を超えると、α粒子の加熱が損失を上回り、状態が跳び移る。これは「サドルノード分岐」で、Lawson条件の最小点と同じ場所にある。閉じ込め時間が一定なら約${Math.round(+N.TfoldA)} keVである。`, '/bifurcation'],
  ['ヒステリシスには端点がある', `加熱を上げ下げしたときに経路が変わるのは、閉じ込めが一定より良い場合だけである。端点での増倍率Qは、放射の扱いによって約${N.QcCISepmed}か約${N.QcCIInmed}になる。`, '/phase'],
  ['装置を大きくしても転移は鋭くならない', '相転移なら、系が大きいほど転移は鋭くなる。拡散で冷えるプラズマでは、大きさの違いは時間の単位の違いにすぎず、半径1 mから16 mまで同じ曲線になる。', '/critical'],
  ['今の実験では点火そのものを検証できない', `公表されたトカマクの記録は、4.3 keV以上ではヒステリシスの端点の${N.maxNtauHot}倍までしか届いていない。核融合を除くエネルギー収支は、MASTの${N.mastN}放電で確かめた。`, '/experiments']];
const V = [['モデル上、閉じ込めが端点より良い場合', '決定論的な分岐', '計算で確認'], ['端点より悪い場合(現在の全実験を含む)', '滑らかな変化', '計算で確認。実験と矛盾しない'], ['統計力学の意味での相転移', '支持する証拠なし', '相似則と数値計算'], ['実際の装置での点火', '判定できない', 'データがない']];
export default function Page() {
  return <>
    <header className="mb-10 max-w-3xl"><h1 className="text-3xl font-bold leading-snug sm:text-4xl">核融合の点火は、相転移なのか</h1>
      <p className="mt-4 text-lg">調べたモデルの範囲では、答えは「<strong className="text-acc">分岐だが、相転移ではない</strong>」です。</p>
      <p className="mt-2 text-mut">重水素と三重水素のプラズマが自分の熱で燃え続ける「自己点火」を、方程式の解析、数値計算、公開された実験データの3つから調べました。</p>
      <p className="mt-5 flex flex-wrap gap-3"><a href="/simulator/" className="rounded-md bg-acc px-5 py-2 font-semibold text-[#06203a] no-underline">プラズマを動かしてみる</a><a href="/papers/" className="rounded-md border border-[#3a5380] px-5 py-2 no-underline">論文を読む</a></p></header>
    <section className="mb-10"><h2 className="mb-4 text-xl font-semibold">分かったこと</h2><ul className="grid gap-x-10 gap-y-6 md:grid-cols-2">{R.map(([t, d, h]) => <li key={t} className="border-t border-line pt-3"><h3 className="font-semibold"><a href={`${h}/`}>{t}</a></h3><p className="mt-1 text-[0.95rem] text-mut">{d}</p></li>)}</ul></section>
    <section className="mb-10 overflow-x-auto"><h2 className="mb-3 text-xl font-semibold">条件ごとの判定</h2><table className="tbl"><thead><tr><th>条件</th><th>判定</th><th>根拠</th></tr></thead><tbody>{V.map((r) => <tr key={r[0]}>{r.map((c, i) => <td key={i} className={i === 1 ? 'font-semibold' : ''}>{c}</td>)}</tr>)}</tbody></table></section>
    <section className="mb-10 max-w-3xl"><h2 className="mb-2 text-xl font-semibold">点火の前に確かめられる予測</h2><p>外部加熱の10倍の出力(Q = 10)が出る10 keVのプラズマでは、温度の乱れが元に戻るまでの時間が、Qが小さいときの約{(+N.enhTenb).toFixed(1)}倍に延びます(閉じ込め時間を単位とし、劣化指数を0.69とした場合)。加熱を少し揺らして応答を測れば、この予測を反証できます。</p></section>
    <section className="max-w-3xl"><h2 className="mb-2 text-xl font-semibold">この研究の限界</h2><ul className="list-disc space-y-1 pl-5 text-mut"><li>磁場の不安定性、密度限界、シンクロトロン放射は計算に入っていません。</li><li>閉じ込め時間には経験則を使いました。燃焼プラズマでも成り立つかは未検証です。</li><li>分岐の位置を示す関係式は初等的で、すでに知られている可能性があります。世界初とは主張しません。</li><li>専門家の査読を受けていません。</li></ul></section></>;
}
