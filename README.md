# phase-transition-in-fusion-plasma

核融合プラズマの自己点火は、統計力学の意味での相転移なのか、それともエネルギー収支の分岐なのか。文献、理論、数値計算、公開された実験データから調べた研究の一式です。

**結論:** 調べたモデルでは、点火は決定論的な分岐です。相転移を支持する結果は得られませんでした。点火に近い実験データがないため、現実の装置については判定できません。条件ごとの判定は[最終判定](reports/final_judgement.md)にあります。

> 未査読の研究報告です。作成にはAIを大幅に使いました。著者名と所属は記入していません。

## 読む順番

| 目的 | 文書 |
|---|---|
| 短く知る | [要約](dist/research_summary_ja.pdf) |
| 詳しく読む | [論文(日本語)](dist/research_paper_ja.pdf)、[論文(英語)](dist/research_paper_en.pdf) |
| 数式を順に追う | [数式の解説書](dist/equation_guide_ja.pdf) |
| 弱点を知る | [模擬査読](reviews/simulated_reviews.md)、[回答と修正](reviews/response_and_revisions.md)、[データの制約](reports/data_limitations.md) |
| 創作に使う | [SF応用レポート](dist/sf_application_report_ja.pdf) |
| 続きを研究する | [進捗と次の作業](PROGRESS.md)、[研究の記録](RESEARCH_LOG.md) |

## 動かす(Windows PowerShell)

Python 3.12、[uv](https://docs.astral.sh/uv/)、Node.js 22、TeX Live 2023以降(LuaLaTeX)が必要です。

| 順 | 処理 | コマンド |
|---|---|---|
| 1 | 依存関係のインストール | `scripts\install.ps1` |
| 2 | データの取得と前処理 | `scripts\fetch_data.ps1` |
| 3 | テスト | `scripts\test.ps1` |
| 4 | 簡易計算 | `scripts\run_quick.ps1` |
| 5 | 本計算と図の生成 | `scripts\run_full.ps1` |
| 6 | 結果の検査 | `scripts\validate.ps1` |
| 7 | 論文のPDF | `scripts\build_paper.ps1` |
| 8 | Webアプリの生成 | `scripts\build_web.ps1` |
| 9 | Webアプリの表示 | `scripts\run_web.ps1`(http://localhost:3000) |

- 計算は、途中で止めても同じコマンドで続きから再開します。
- 簡易計算は本計算の結果を上書きします。論文を作る前に本計算を実行してください。
- 実験データとの比較だけなら `scripts\compare_experiments.ps1` を使います。
- Webアプリは単体で動きます。計算用のAPIを使う場合だけ `scripts\run_api.ps1` を起動します。

## 構成

| フォルダー | 内容 |
|---|---|
| `src/` | 物理定数、反応率、7種類のモデル、データの読み込み、検査 |
| `experiments/` | 24件の数値実験 |
| `results/` | 図、数値、実行の記録(コードの版、時間、環境) |
| `theory/` | 仮定、導出、34本の数式 |
| `literature/` | 文献60件、研究ギャップ、新規性評価 |
| `data/` | 実験データと出典 |
| `paper/`、`dist/` | 論文のソースと完成したPDF |
| `web/`、`api/` | 可視化アプリと計算API |
| `reviews/`、`reports/` | 模擬査読、判定、実験との比較 |

## 実験データの出典

HDB5 v2.3(CC BY 4.0)、FAIR-MAST(CC BY-SA 4.0)、TCV L–Hデータベース(CC BY 4.0)、Wurzel & Hsuの表。詳細は[データの一覧](data/data_manifest.csv)にあります。
