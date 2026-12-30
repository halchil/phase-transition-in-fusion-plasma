# 設定

- `quick` / `full` の違いは、各実験の関数内で決めている(格子の細かさ、乱数の本数、計算時間)。
- 物理パラメータの既定値: `src/models/zero_d.py` の `P0`、`multi_d.py` の `P2`、`spatial.py` の `PS`、`lh.py` の `C`。
- 規約A・Bの定義: `experiments/common.py`。
- 乱数の種はコードに固定してある。実行の記録は `results/run_manifest.json`。
