# データ辞書

`data/synthetic/` は空である。このプロジェクトに合成データはない。シミュレーション結果は `results/` に置き、実験データと混ぜない。

## MAST(`experimental/mast/<shot>.npz`)

| 変数 | 意味 | 単位 | 種別 |
|---|---|---|---|
| summary__time / equilibrium__time | 時刻 | s | 測定 |
| summary__ip | プラズマ電流 | A | 測定 |
| summary__line_average_n_e | 線平均電子密度 | m⁻³ | 測定(干渉計) |
| summary__power_nbi | 中性粒子ビームの入射パワー | W | 測定。突き抜けの補正なし |
| summary__power_ohm | ジュール加熱 | W | 推定(9点移動平均をかけて使用) |
| equilibrium__wmhd | 蓄積エネルギー | J | EFIT平衡再構成による推定。高速イオンを含む |

使用条件: 電流が最大値の80%を超える連続区間が80 ms以上、電流0.3 MA以上、密度10¹⁸–2×10²⁰ m⁻³、加熱50 kW以上、時刻0.1 s以降。2.5 ms間隔に線形補間する。除外した放電と理由は `results/tables/exp20.json` の `mast.rejected` にある。

## HDB5(使用した列)

| 列 | 使用名 | 単位 |
|---|---|---|
| TAUTH | 熱閉じ込め時間 tau | s |
| IP | Ip | MA(A から換算、絶対値) |
| BT | B | T(絶対値) |
| NEL | n | 10¹⁹ m⁻³ |
| PLTH | 熱的損失パワー P | MW |
| RGEO、AMIN、KAREA、MEFF | R、eps = a/R、kappa、M | m、無次元、無次元、amu |

欠損と非正の値を除いた(14件)。

## TCV L–Hデータベース(使用した列)

PLMW(損失パワー、MW)、NEL20(線平均密度、10²⁰ m⁻³)、BT(T)、SPLASMA(m²)、ILH(1 = L–H遷移)、SHOT、TIME。

## Wurzel–Hsuの表

Ti、Te は keV、ni、ne は m⁻³、tau は τ_E*(過渡項 dW/dt を引かない定義、s)、ntau は m⁻³ s、ntriple は keV m⁻³ s。値は各論文から集められたもので、本研究では一次文献までさかのぼっていない。
