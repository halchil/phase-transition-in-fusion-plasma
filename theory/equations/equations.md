# 数式一覧

`library.py` から自動生成。編集は `library.py` で行う。

## 1 核反応と加熱

### D–T反応率

$$
R=n_D n_T\langle\sigma v\rangle(T_i)
$$

単位体積・単位時間に起こるD–T反応の回数。

| 記号 | 意味 | 単位 |
|---|---|---|
| $R$ | 反応率密度 | m⁻³ s⁻¹ |
| $n_D,n_T$ | 重水素・三重水素の数密度 | m⁻³ |
| $\langle\sigma v\rangle$ | 反応率係数 | m³ s⁻¹ |

**導出**

相対速度 $v$ の粒子対が反応する頻度は、1個のTから見て $n_D\sigma(v)v$ である。

速度分布 $f_D,f_T$ で平均すると、反応率は次の二重積分になる。

$$R=\int\!\!\int f_D(\mathbf v_1)f_T(\mathbf v_2)\,\sigma(|\mathbf v_1-\mathbf v_2|)\,|\mathbf v_1-\mathbf v_2|\,\mathrm d^3v_1\mathrm d^3v_2$$

両者が同じ温度のMaxwell分布なら、重心運動が分離して積分でき、相対運動だけの平均 $\langle\sigma v\rangle(T_i)$ が残る。DとTは別種の粒子なので、同種粒子のときに必要な因子 $1/2$ は付かない。

**仮定**: DとTが同じ温度のMaxwell分布に従う。ビーム・ターゲット反応は含まない。

**適用限界**: NBI加熱の強いTFTRやJETの実験ではビーム反応が無視できず、この式だけでは過小評価になる。

**コード**: `src/models/zero_d.py: p_fusion(T, p) / E_FUS`

**確認**: 単位: m⁻³·m⁻³·m³s⁻¹ = m⁻³s⁻¹。

**文献**: Bosch1992

### 反応率係数(Bosch–Hale)

$$
\langle\sigma v\rangle=C_1\theta\sqrt{\frac{\xi}{m_rc^2T_i^3}}\,e^{-3\xi},\quad \xi=\Bigl(\frac{B_G^2}{4\theta}\Bigr)^{1/3}
$$

Maxwell平均した断面積×速度。クーロン障壁のトンネル確率と熱分布の裾の重なりで決まる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $T_i$ | イオン温度 | keV |
| $B_G$ | Gamow定数 34.3827 | √keV |
| $m_rc^2$ | 換算質量エネルギー 1124656 | keV |
| $C_1$ | 係数 1.17302×10⁻⁹ | cm³ s⁻¹(式全体) |
| $\theta$ | 補正温度 | keV |
| $\langle\sigma v\rangle$ | 反応率係数 | m³ s⁻¹ |

**導出**

断面積を $\sigma(E)=S(E)/(E\,e^{B_G/\sqrt E})$ と書く。$1/E$ は波長の2乗、指数はクーロン障壁の透過率である。

平均の被積分関数は $S(E)\exp(-E/T-B_G/\sqrt E)$ となる。指数の停留点 $E_0=(B_GT/2)^{2/3}$ がGamowピークである。

$$\frac{\mathrm d}{\mathrm dE}\Bigl(\frac ET+\frac{B_G}{\sqrt E}\Bigr)=0\;\Rightarrow\;\frac{E_0}{T}=\Bigl(\frac{B_G^2}{4T}\Bigr)^{1/3}=\xi$$

停留点での指数の値は $-3\xi$ である。ピーク周りをガウス積分すると、前因子 $\sqrt{\xi/T^3}$ が出る。

$S(E)$ が一定でない効果を、有理式の補正温度 $\theta(T)$ に押し込めたのがBosch–Haleの式である。係数は断面積データへの当てはめで決まる。

**仮定**: Maxwell分布。文献の適用範囲は 0.2–100 keV。

**適用限界**: 範囲外は計算しない(関数はNaNを返す)。高速イオン成分が多い場合は使えない。

**コード**: `src/physics/reactivity.py: sigmav(T)`

**確認**: 文献の表の4点と一致。断面積の直接積分とも1%以内で一致。

**文献**: Bosch1992

### 反応率の対数勾配

$$
S(T)=\frac{\mathrm d\ln\langle\sigma v\rangle}{\mathrm d\ln T}\simeq\xi-\frac23
$$

温度が1%上がると反応率が何%増えるか。この研究で最も重要な無次元関数。

| 記号 | 意味 | 単位 |
|---|---|---|
| $S$ | 対数勾配 | 無次元 |
| $\xi$ | Gamow因子($\theta\approx T$のとき) | 無次元 |
| $\langle\sigma v\rangle$ | 反応率係数 | m³ s⁻¹ |

**導出**

$\theta\simeq T$ とすると $\langle\sigma v\rangle\propto T^{-1/2}\xi^{1/2}e^{-3\xi}$、$\xi\propto T^{-1/3}$ である。

対数を取り $\ln T$ で微分する。

$$S=-\frac12-\frac16-3\frac{\mathrm d\xi}{\mathrm d\ln T}=-\frac23+\xi$$

$S$ は温度とともに単調に下がる。低温では加熱の増え方が損失の増え方に勝ち、高温では負ける。この交代が点火点と安定燃焼点を生む。

**仮定**: 右辺の近似は $S(E)$ 因子が一定のとき。計算ではBosch–Hale式を数値微分する。

**適用限界**: 近似式は共鳴のため高温で大きくずれる。定量計算には使わない。

**コード**: `src/physics/reactivity.py: log_slope(T)`

**確認**: 数値微分は4次中心差分。

**文献**: Bosch1992

### α加熱密度

$$
p_\alpha=f_{\rm dep}\,n_Dn_T\langle\sigma v\rangle E_\alpha,\qquad E_\alpha=3.5\,\mathrm{MeV}
$$

反応で生じたα粒子がプラズマを温めるパワー密度。

| 記号 | 意味 | 単位 |
|---|---|---|
| $p_\alpha$ | α加熱密度 | W m⁻³ |
| $f_{\rm dep}$ | プラズマ中に残るα粒子エネルギーの割合 | 無次元 |
| $E_\alpha$ | α粒子の生成エネルギー | J |
| $\langle\sigma v\rangle$ | 反応率係数 | m³ s⁻¹ |
| $n_D,n_T$ | 重水素・三重水素の数密度 | m⁻³ |

**導出**

反応の発生エネルギー17.6 MeVは、静止系での運動量保存により質量に反比例して分配される。

$$\frac{E_\alpha}{E_n}=\frac{m_n}{m_\alpha}\simeq\frac14\;\Rightarrow\;E_\alpha\simeq\frac{17.6}{5}=3.5\ \mathrm{MeV}$$

中性子は電荷がなく、磁場を抜けて逃げる。加熱に使えるのはα粒子の分だけなので、核融合出力の約1/5となる。

**仮定**: α粒子は生成した場所で瞬時に減速する(モデル1・2)。モデル3では減速の遅れを入れる。

**適用限界**: 高速イオン不安定性などでα粒子が失われると $f_{\rm dep}<1$ になる。

**コード**: `src/models/zero_d.py: p_alpha(T, p)`

**確認**: 単位: m⁻³s⁻¹·J = W m⁻³。

**文献**: Wurzel2022

## 2 損失と出力

### 熱エネルギー密度

$$
w=\frac32\Bigl(n_e+\sum_jn_j\Bigr)T\equiv c_wT
$$

電子とイオンの熱運動エネルギーの総和。

| 記号 | 意味 | 単位 |
|---|---|---|
| $w$ | 熱エネルギー密度 | J m⁻³ |
| $c_w$ | 温度から $w$ への換算係数 | J m⁻³ keV⁻¹ |
| $T$ | 温度($T_e=T_i$) | keV |
| $n_e$ | 電子密度 | m⁻³ |

**導出**

理想気体の自由度3から、粒子1個あたり $\frac32T$ となる。

純粋なD–Tでは $n_e=n_i=n$ なので $w=3nT$ である。

不純物とHeがあると、準中性 $n_e=n_D+n_T+2n_{\rm He}+Zn_Z$ のため、同じ $n_e$ で燃料が減る。

**仮定**: 等方的なMaxwell分布。高速α粒子のエネルギーは含めない。

**適用限界**: 高速イオン圧力が大きいと、測定される蓄積エネルギーより小さくなる。

**コード**: `src/models/zero_d.py: P0.cw`

**確認**: 単位: m⁻³·J = J m⁻³。

**文献**: Freidberg2015

### 制動放射

$$
p_{\rm br}=C_Bn_e^2Z_{\rm eff}T_e^{1/2},\quad C_B=5.34\times10^{-37}
$$

電子がイオンに曲げられるときに出すX線による損失。

| 記号 | 意味 | 単位 |
|---|---|---|
| $p_{\rm br}$ | 制動放射損失密度 | W m⁻³ |
| $C_B$ | 係数 | W m³ keV^(-1/2) |
| $Z_{\rm eff}$ | 有効電荷 $\sum_jn_jZ_j^2/n_e$ | 無次元 |
| $n_e$ | 電子密度 | m⁻³ |

**導出**

Larmorの公式より、放射パワーは加速度の2乗に比例する。電荷 $Ze$ のイオンから距離 $b$ を通る電子の加速度は $\sim Ze^2/(4\pi\epsilon_0m_eb^2)$ である。

衝突時間 $b/v$ をかけると、1回の放射は $\propto Z^2/(b^3v)$ となる。

衝突頻度 $n_jv\,2\pi b\,\mathrm db$ をかけて積分すると、下限 $b_{\min}\sim\hbar/(m_ev)$ で決まり、$\propto n_en_jZ^2v$ になる。

$v\propto T_e^{1/2}$ から温度依存性が出る。係数 $C_B$ は量子力学的なGaunt因子を含む文献値である。

**仮定**: 光学的に薄い。非相対論的電子。

**適用限界**: 数十keV以上では相対論補正が効く。重い不純物の線放射は別に必要で、本研究では扱わない。

**コード**: `src/models/zero_d.py: p_brem(T, p)`

**確認**: 理想点火温度4.30 keVを再現。

**文献**: Wurzel2022

### エネルギー閉じ込め時間

$$
\tau_E=\frac{w}{p_{\rm loss}},\qquad \tau_E=\tau_0\Bigl(\frac{P}{P_0}\Bigr)^{-\alpha}
$$

加熱を止めたとき熱が抜けていく目安の時間。経験的に、加熱を強めるほど短くなる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\tau_E$ | エネルギー閉じ込め時間 | s |
| $\alpha$ | パワー劣化指数 | 無次元 |
| $P$ | 正味加熱パワー密度 | W m⁻³ |
| $\tau_0,P_0$ | 基準値 | s, W m⁻³ |

**導出**

第1式は定義で、輸送の中身を1つの数に押し込める。

第2式は多数の装置のデータへの回帰で得た経験則である(IPB98(y,2)では $\alpha=0.69$)。定常では $P=w/\tau_E$ なので、$P$ を消去できる。

$$P^{1-\alpha}=\frac{w}{\tau_0P_0^{\alpha}}\;\Rightarrow\;P\propto T^{1/(1-\alpha)}$$

損失は $T$ の1乗より急に増える。$\alpha=0.69$ なら3.2乗である。

**仮定**: 第2式は経験則であり、第一原理から導いたものではない。密度などは固定。

**適用限界**: 装置内だけで見た $\alpha$ は0.34–0.90とばらつく。燃焼プラズマでの成立は未検証。

**コード**: `src/models/zero_d.py: tau_E(T, p)`

**確認**: 本研究の再解析では $\alpha=0.70$(95%区間 0.58–0.79)。

**文献**: ITERPB1999, Verdoolaege2021

### エネルギー増倍率

$$
Q=\frac{p_{\rm fus}}{p_{\rm aux}}=\frac{5}{f_{\rm dep}}\frac{f_\alpha}{1-f_\alpha},\quad f_\alpha=\frac{p_\alpha}{p_{\rm aux}+p_\alpha}
$$

外から入れた加熱の何倍の核融合出力が出るか。

| 記号 | 意味 | 単位 |
|---|---|---|
| $Q$ | プラズマのエネルギー増倍率 | 無次元 |
| $f_\alpha$ | 加熱に占めるα加熱の割合 | 無次元 |
| $p_{\rm aux}$ | 外部加熱密度 | W m⁻³ |
| $p_\alpha$ | α加熱密度 | W m⁻³ |

**導出**

$p_{\rm fus}\simeq5p_\alpha/f_{\rm dep}$ を定義に入れる。

$$Q=\frac{5}{f_{\rm dep}}\frac{p_\alpha}{p_{\rm aux}},\qquad \frac{p_\alpha}{p_{\rm aux}}=\frac{f_\alpha}{1-f_\alpha}$$

$Q=1$ が科学的ブレークイーブン、$Q=5$ で $f_\alpha=1/2$、点火は $Q\to\infty$ である。

**仮定**: 定常状態。

**適用限界**: 発電所としての正味出力には、加熱装置と発電の効率が別に必要である。レーザー核融合の「ターゲット利得」とは分母が違う。

**コード**: `src/models/zero_d.py: Q(T, p)`

**確認**: $Q=5$で $f_\alpha=0.5$。

**文献**: Wurzel2022

## 3 0次元の力学

### 0次元エネルギー収支

$$
c_w\frac{\mathrm dT}{\mathrm dt}=p_{\rm aux}+p_\alpha(T)-\frac{c_wT}{\tau_E}-p_{\rm br}(T)
$$

モデル1の基本方程式。入る熱と出る熱の差で温度が変わる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $T$ | 温度 | keV |
| $t$ | 時間 | s |
| $\tau_E$ | エネルギー閉じ込め時間 | s |
| $p_{\rm aux}$ | 外部加熱密度 | W m⁻³ |
| $p_\alpha$ | α加熱密度 | W m⁻³ |
| $p_{\rm br}$ | 制動放射損失密度 | W m⁻³ |
| $c_w$ | 温度から熱エネルギー密度への換算係数 | J m⁻³ keV⁻¹ |

**導出**

局所のエネルギー保存則 $\partial_tw+\nabla\cdot\mathbf q=p_{\rm source}-p_{\rm sink}$ をプラズマ体積で平均する。

熱流束の表面積分は輸送損失である。これを $w/\tau_E$ と置く(閉じ込め時間の定義)。

分布形状を固定し、密度を一定とすれば、残る変数は $T$ だけになる。

規約A: $\tau_E$ は輸送だけを表し、制動放射を別に引く。規約B: $\tau_E$ が全損失を表すので、制動放射を引かない。両方で引くと二重計上になる。

**仮定**: 一様または固定形状、$T_e=T_i$、密度一定、α粒子は即時減速。

**適用限界**: 分布形状や密度が変わる過渡現象、MHD不安定性は表せない。

**コード**: `src/models/zero_d.py: rhs(T, p), dTdt(T, p)`

**確認**: 数値解のエネルギー収支は相対誤差1.2×10⁻⁷で閉じる。

**文献**: Lawson1957, Wurzel2022

### Lawson条件と三重積

$$
n\tau_E=\frac{3T}{\frac14\langle\sigma v\rangle E_\alpha-C_BT^{1/2}}\qquad(p_{\rm aux}=0)
$$

外部加熱なしで定常燃焼が存在するために必要な密度×閉じ込め時間。

| 記号 | 意味 | 単位 |
|---|---|---|
| $n\tau_E$ | Lawsonパラメータ | m⁻³ s |
| $nT\tau_E$ | 三重積 | keV m⁻³ s |
| $p_{\rm aux}$ | 外部加熱密度 | W m⁻³ |
| $\langle\sigma v\rangle$ | 反応率係数 | m³ s⁻¹ |

**導出**

50:50の純D–Tで $p_{\rm aux}=0$、$\mathrm dT/\mathrm dt=0$ と置く。

$$\frac{n^2}{4}\langle\sigma v\rangle E_\alpha=\frac{3nT}{\tau_E}+C_Bn^2T^{1/2}$$

$n$ で割って $n\tau_E$ について解く。分母がゼロになる温度が理想点火温度4.3 keVで、それ以下ではどれだけ閉じ込めても点火しない。

$T$ をかけたものが三重積である。10–20 keVでは $\langle\sigma v\rangle\propto T^2$ に近いので、温度にあまり依存しない便利な指標になる。

**仮定**: 規約A、不純物なし、分布一様。

**適用限界**: 定常解の存在条件であり、安定性は何も言わない。分布形状を入れると値が変わる。

**コード**: `src/models/zero_d.py: ignition_tau(T, p), ignition_fold(p)`

**確認**: 最小値 1.56×10²⁰ s/m³(26 keV)は文献値1.6×10²⁰と一致。

**文献**: Lawson1957, Wurzel2022

### 定常曲線

$$
p_{\rm aux}=L(T)-p_\alpha(T),\qquad L(T)=c_wT/\tau_E+p_{\rm br}
$$

すべての固定点は、この1本の曲線上にある。

| 記号 | 意味 | 単位 |
|---|---|---|
| $L(T)$ | 定常に必要な加熱密度 | W m⁻³ |
| $\tau_E$ | エネルギー閉じ込め時間 | s |
| $p_{\rm aux}$ | 外部加熱密度 | W m⁻³ |
| $p_\alpha$ | α加熱密度 | W m⁻³ |
| $p_{\rm br}$ | 制動放射損失密度 | W m⁻³ |
| $c_w$ | 温度から熱エネルギー密度への換算係数 | J m⁻³ keV⁻¹ |

**導出**

定常条件を $p_{\rm aux}$ について解くだけで得られる。

通常は「$p_{\rm aux}$ を与えて $T$ を求める」多価の問題だが、逆に見れば $T$ の1価関数になる。

曲線が上がり、下がり、また上がる形なら、同じ $p_{\rm aux}$ に3つの $T$ が対応する。両端が安定、中央が不安定である。

**仮定**: 密度と $\tau_0$ を固定。

**適用限界**: $p_{\rm aux}<0$ の部分は物理的に実現できない。

**コード**: `src/models/zero_d.py: paux_of_T(T, p)`

**確認**: 根の探索と独立に一致を確認(tests/test_core.py)。

### 線形成長率

$$
\lambda\tau_E=(1-\alpha)f_\alpha S(T)-1
$$

定常状態から少しずれたとき、ずれが育つ(正)か消える(負)か。規約Bで厳密。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\lambda$ | 成長率 | s⁻¹ |
| $f_\alpha$ | 加熱に占めるα加熱の割合 | 無次元 |
| $\alpha$ | 閉じ込めのパワー劣化指数 | 無次元 |
| $S(T)$ | 反応率の対数勾配 | 無次元 |
| $\tau_E$ | エネルギー閉じ込め時間 | s |

**導出**

規約Bの式を $c_w\dot T=P-c_wT(P/P_0)^\alpha/\tau_0$ と書く。$P=p_{\rm aux}+p_\alpha(T)$ である。

$T$ で微分する。第2項は $T$ を直接含む部分と、$P$ を通じた部分に分かれる。

$$c_w\lambda=P^\prime-\frac{c_w}{\tau_E}-\alpha\frac{c_wT}{\tau_E}\frac{P^\prime}{P}$$

固定点では $c_wT/\tau_E=P$ なので、$c_w\lambda=(1-\alpha)P^\prime-P/T$ となる。

$$P^\prime=\frac{\mathrm dp_\alpha}{\mathrm dT}=\frac{Sp_\alpha}{T}=\frac{Sf_\alpha P}{T}$$

両辺を $P/T=c_w/\tau_E$ で割ると結果を得る。不安定になるのは $(1-\alpha)f_\alpha S>1$ のときである。

$\tau_E$ を加熱パワー $P$ ではなく損失パワー $P_L=w/\tau_E$ で決める場合は、$c_w\dot T=P-L(T)$、$L\propto T^{1/(1-\alpha)}$ となる。

$$\lambda\tau_E=f_\alpha S(T)-\frac1{1-\alpha}$$

これは上の結果を $1-\alpha$ で割ったものである。符号が変わる場所は同じで、緩和時間の絶対値だけが $1-\alpha$ 倍になる。

**仮定**: 規約B、密度一定。$\tau_E$ は加熱パワーで決まるとする。

**適用限界**: α粒子の減速やイオン・電子の熱交換が遅い場合は、固有値が複数になる。

**コード**: `src/models/zero_d.py: growth(T, p)`

**確認**: 数値微分と一致。

**文献**: Vold1986

### 緩和時間の伸び(検証可能な予測)

$$
\frac{(\tau_{\rm relax}/\tau_E)_Q}{(\tau_{\rm relax}/\tau_E)_{Q\to0}}=\frac{1}{1-(1-\alpha)f_\alpha S(T)},\quad f_\alpha=\frac{Q}{Q+5}
$$

点火に達する前でも、$Q$が上がると温度の戻りが遅くなる。測定で反証できる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\tau_{\rm relax}$ | 小さな温度変化が1/eになる時間 | s |
| $f_\alpha$ | 加熱に占めるα加熱の割合 | 無次元 |
| $\alpha$ | 閉じ込めのパワー劣化指数 | 無次元 |
| $S(T)$ | 反応率の対数勾配 | 無次元 |
| $\tau_E$ | エネルギー閉じ込め時間 | s |

**導出**

$\tau_{\rm relax}=-1/\lambda$ に成長率の式を入れる。

$Q\to0$ では、$\tau_E$ を加熱パワーで決めるなら $\tau_{\rm relax}=\tau_E$、損失パワーで決めるなら $\tau_{\rm relax}=(1-\alpha)\tau_E$ となる。

この値で割ると、どちらの場合も同じ式になる。測るべき量はこの比である。

例: $\alpha=0.69$、$Q=10$、$T=10$ keVでは約2.1倍となる。

**仮定**: 規約B、$f_{\rm dep}=1$、密度と閉じ込めモードが不変。$\tau_E$ は定義 $w/P$ の値。

**適用限界**: 実験では分布形状と密度の変化が混ざる。JET の $Q\approx 0.65$ では効果が約10%しかなく、識別は難しい。

**コード**: `experiments/zero.py: exp11, experiments/review.py: exp24`

**確認**: 非線形方程式の摂動応答から測った値と一致。

**文献**: Scheffer2009

## 4 分岐とカスプ

### 点火の折れ点(サドルノード)

$$
S(T_f)=\frac{1}{1-\alpha}\iff\min_T\,n\tau_ET^{\alpha/(1-\alpha)}
$$

Lawson図の最小点は、安定燃焼点と不安定点が生まれる点と同じである。

| 記号 | 意味 | 単位 |
|---|---|---|
| $T_f$ | 折れ点の温度 | keV |
| $\alpha$ | 閉じ込めのパワー劣化指数 | 無次元 |
| $S(T)$ | 反応率の対数勾配 | 無次元 |
| $\tau_E$ | エネルギー閉じ込め時間 | s |

**導出**

$p_{\rm aux}=0$ では $f_\alpha=1$ なので、$\lambda=0$ は $(1-\alpha)S=1$ となる。

一方、点火に必要な基準閉じ込め時間は $\tau_0\propto T\,p_\alpha^{-(1-\alpha)}$ である。

$$\frac{\mathrm d\ln\tau_0}{\mathrm d\ln T}=1-(1-\alpha)S$$

極小条件が $\lambda=0$ と同じ式になる。

点火曲線上では $n\tau_E\propto T/\langle\sigma v\rangle$ なので、$T^s$ をかけて極値を取ると $1+s=S$ を得る。$s=\alpha/(1-\alpha)$ である。

$\alpha=0$ なら $n\tau_E$、$\alpha=1/2$ なら三重積の最小点が力学的な意味を持つ。

**仮定**: 規約B。規約Aでは制動放射の分だけずれる(25.7 → 26.0 keV)。

**適用限界**: 初等的な結果であり、既知の可能性が高い。新規性は主張しない。

**コード**: `src/models/zero_d.py: ignition_fold(p)`

**確認**: 最小点で計算した $\lambda$ はゼロ(数値精度内)。

**文献**: Vold1986, Wurzel2022

### カスプ(ヒステリシスの端点)

$$
S+\frac{\mathrm d\ln S}{\mathrm d\ln T}=\frac{1}{1-\alpha},\qquad f_{\alpha,c}=\frac{1}{(1-\alpha)S(T_c)}
$$

2つの折れ点が合体する点。これより閉じ込めが悪いと、加熱を上げ下げしても静的なヒステリシスは起きない。

| 記号 | 意味 | 単位 |
|---|---|---|
| $T_c$ | カスプの温度 | keV |
| $Q_c$ | カスプでの増倍率 | 無次元 |
| $\alpha$ | 閉じ込めのパワー劣化指数 | 無次元 |
| $S(T)$ | 反応率の対数勾配 | 無次元 |

**導出**

定常曲線の1階・2階微分がともにゼロになる点を求める。規約Bでは $L\propto T^{1/(1-\alpha)}$ である。

$$\frac{L}{1-\alpha}=Sp_\alpha\quad(\text{1階}),\qquad \frac{1}{1-\alpha}=S+\frac{\mathrm d\ln S}{\mathrm d\ln T}\quad(\text{2階})$$

2階の条件は、1階の条件の両辺を対数微分したものである。左辺の傾きは $1/(1-\alpha)$、右辺の傾きは $S^\prime$ の分と $S$ の和になる。

定常では $L=P$ なので、1階の条件から $f_\alpha=p_\alpha/P$ が決まり、$Q_c$ も決まる。

密度、$\tau_0$、不純物は $L$ と $p_\alpha$ の倍率を変えるだけで、2つの式から消える。

**仮定**: 規約B、$f_{\rm dep}=1$。

**適用限界**: $Q_c$ は安定性の普遍的な限界ではない。放射の扱いで約10から約40まで変わる。

**コード**: `src/models/zero_d.py: cusp(p)`

**確認**: 曲線微分の重根と折れ点曲線の最小値の2通りで一致。

### カスプ標準形

$$
\dot x=h+rx-x^3,\qquad V(x)=-hx-\frac r2x^2+\frac14x^4
$$

カスプのごく近くでは、収支方程式がこの普遍的な形になる。Landau型に見えるが自由エネルギーではない。

| 記号 | 意味 | 単位 |
|---|---|---|
| $x$ | カスプからの温度のずれ(規格化) | 無次元 |
| $r$ | 閉じ込めに対応する制御変数 | 無次元 |
| $h$ | 加熱に対応する制御変数 | 無次元 |

**導出**

$F(T)=\dot T$ をカスプの周りで3次まで展開する。カスプでは $F=F^\prime=F^{\prime\prime}=0$ である。

$$\dot u=\epsilon_0+\epsilon_1u+\epsilon_2u^2+\tfrac16F^{\prime\prime\prime}u^3+\cdots,\qquad F^{\prime\prime\prime}<0$$

原点を $u\to u+\delta$ とずらして2次の項を消し、$u$ と $t$ を規格化すると標準形になる。

$h=0,r>0$ で $x=\pm\sqrt r$ より $\beta=1/2$ となる。$r=0$ で $x=h^{1/3}$ より $\delta=3$ となる。$r<0,h=0$ で $\partial x/\partial h=1/|r|$ より $\gamma=1$ となる。

これらの指数は、滑らかな関数のTaylor展開だけから出る。多体の協同現象の証拠にはならない。

**仮定**: カスプ近傍のみ。

**適用限界**: 温度の全域に偶数次だけの $a\phi^2+b\phi^4+c\phi^6$ を当てはめる根拠はない。エネルギー収支に $\phi\to-\phi$ の対称性がないからである。

**コード**: `experiments/zero.py: exp16`

**確認**: 0次元モデルで $\beta=0.500$、$1/\delta=0.334$、$\gamma=1.002$。

**文献**: Hohenberg1977

### 有効ポテンシャル

$$
V(T)=-\int^TF(T^\prime)\,\mathrm dT^\prime,\qquad \dot T=-V^\prime(T)
$$

温度を「谷を転がる玉」と見なすための補助関数。

| 記号 | 意味 | 単位 |
|---|---|---|
| $V$ | 有効ポテンシャル | keV² s⁻¹ |
| $F$ | 温度の変化率 | keV s⁻¹ |

**導出**

1変数なら $F$ は必ず積分できるので、$V$ は常に存在する。

$\dot V=V^\prime\dot T=-F^2\le0$ なので、$V$ は時間とともに減る。

2変数以上では $\partial F_1/\partial x_2=\partial F_2/\partial x_1$ が必要で、モデル2では成り立たない。その場合ポテンシャルは存在しない。

**仮定**: 1変数・自律系。

**適用限界**: 熱力学の自由エネルギーではない。変数を $w$ に変えると形も変わる。

**コード**: `experiments/zero.py: exp03`

**確認**: 極小・極大が固定点と一致。

### 臨界減速

$$
\tau_{\rm relax}\propto|\mu-\mu_f|^{-1/2}\ (\text{折れ点}),\qquad\propto|r|^{-1}\ (\text{カスプ})
$$

分岐に近づくほど、元に戻るのが遅くなる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\mu$ | 制御変数 | 任意 |
| $\mu_f$ | 折れ点での値 | 任意 |

**導出**

折れ点の近くは $\dot x=\mu-x^2$ で表せる。安定解は $x=\sqrt\mu$、固有値は $-2\sqrt\mu$ である。

カスプでは $h=0$ に沿って固有値が $r$(低温側)または $-2r$ となり、1次で消える。

折れ点を少し通り過ぎた場合も、消えた固定点の跡を通るのに $\int\mathrm dx/(|\mu|+x^2)=\pi/\sqrt{|\mu|}$ の時間がかかる。

**仮定**: 決定論的な方程式。

**適用限界**: 分岐一般の性質であり、相転移の証明にはならない。

**コード**: `experiments/zero.py: exp08, exp11`

**確認**: 数値の指数 −0.498、−1.000、−0.506。

**文献**: Scheffer2009

### 掃引速度とループ面積

$$
A(v)=A_0+Cv^{2/3}\ (\text{双安定}),\qquad A(v)\propto v\ (\text{単安定})
$$

静的な双安定と、応答の遅れによる見かけのループを区別する方法。

| 記号 | 意味 | 単位 |
|---|---|---|
| $A$ | $(p_{\rm aux},T)$面でのループ面積(規格化) | keV |
| $v$ | 掃引速度 | s⁻¹ |

**導出**

単安定では遅れは $\tau_{\rm relax}v$ に比例し、面積も $v$ に比例して消える。

折れ点を速さ $v$ で通ると $\dot x=vt-x^2$ となる(変数の向きは状況による)。$x=v^{1/3}X,\ t=v^{-1/3}s$ と置くと、$v$ が消える。

したがって、折れ点を過ぎてから飛び移るまでの遅れは $\mu=vt\sim v^{2/3}$ となる。これが面積の補正になる。

**仮定**: 掃引が緩和より十分遅い。

**適用限界**: 揺らぎが強いと、遅い極限で確率的な切り替えが起こり、ループは縮む。L–H遷移も静的なループを作る。

**コード**: `experiments/zero.py: exp07`

**確認**: 数値の指数: 双安定0.673、単安定1.000。

**文献**: Kim2011

## 5 多変数モデル

### 2温度モデル

$$
\begin{aligned}\tfrac32n_e\dot T_e&=\eta_ep_{\rm aux}+(1-f_i)p_\alpha-\tfrac{3n_eT_e}{2\tau_E}-p_{ei}-p_{\rm br}\\ \tfrac32n_i\dot T_i&=(1-\eta_e)p_{\rm aux}+f_ip_\alpha-\tfrac{3n_iT_i}{2\tau_E}+p_{ei}\end{aligned}
$$

電子とイオンの温度を分けたモデル2。α粒子はまず電子を温め、核融合はイオン温度で決まる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $T_e,T_i$ | 電子温度・イオン温度 | keV |
| $\eta_e$ | 外部加熱の電子への割合 | 無次元 |
| $f_i$ | α粒子エネルギーのイオンへの割合 | 無次元 |
| $p_{ei}$ | 電子からイオンへの熱移動 | W m⁻³ |
| $n_e$ | 電子密度 | m⁻³ |
| $\tau_E$ | エネルギー閉じ込め時間 | s |
| $p_{\rm aux}$ | 外部加熱密度 | W m⁻³ |
| $p_\alpha$ | α加熱密度 | W m⁻³ |
| $p_{\rm br}$ | 制動放射損失密度 | W m⁻³ |

**導出**

電子とイオンそれぞれについて、体積平均したエネルギー保存を書く。

衝突による熱交換 $p_{ei}$ は、2式を足すと打ち消す。全エネルギーはモデル1と同じ形で保存される。

放射は電子だけが出す。

**仮定**: $\eta_e=0.5$、電子とイオンの $\tau_E$ は等しいと仮定。

**適用限界**: ITG乱流などによるイオン・電子の輸送差は入っていない。

**コード**: `src/models/multi_d.py: rhs2(t, y, p)`

**確認**: 密度を上げて熱交換を強めるとモデル1に近づく。

**文献**: Guazzotto2017

### 電子・イオン間の熱交換

$$
p_{ei}=\frac32n_e\nu_{\rm eq}(T_e-T_i),\qquad\nu_{\rm eq}\propto\frac{n\ln\Lambda}{T_e^{3/2}}
$$

クーロン衝突による温度の均一化。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\nu_{\rm eq}$ | 温度緩和率 | s⁻¹ |
| $\ln\Lambda$ | クーロン対数 | 無次元 |
| $n_e$ | 電子密度 | m⁻³ |

**導出**

クーロン衝突の運動量移行断面積は $\propto\ln\Lambda/v^4$ なので、衝突頻度は $n\sigma v\propto n/v^3\propto n/T_e^{3/2}$ となる。

質量差のため、1回の衝突で渡せるエネルギーは $m_e/m_i$ 倍に減る。

係数はNRL公式集の形を使う。$T_e\gg(m_e/m_i)T_i$ を仮定している。

**仮定**: Maxwell分布、小角散乱の重ね合わせ。

**適用限界**: 強い磁場や速度分布のゆがみは無視する。

**コード**: `src/physics/collisions.py: nu_eq(ne, Te)`

**確認**: 15 keV, 10²⁰ m⁻³で緩和時間は約0.8 s。

**文献**: Stix1972

### α粒子エネルギーのイオンへの割合

$$
f_i=\frac1x\int_0^x\frac{\mathrm dy}{1+y^{3/2}},\quad x=\frac{E_\alpha}{E_c},\quad E_c=14.8A_\alpha\bar Z^{2/3}T_e
$$

減速中のα粒子が、どれだけをイオンに直接渡すか。

| 記号 | 意味 | 単位 |
|---|---|---|
| $E_c$ | 臨界エネルギー | keV |
| $A_\alpha$ | α粒子の質量数 4 | 無次元 |
| $\bar Z$ | $\sum_jn_jZ_j^2/(n_eA_j)$ | 無次元 |

**導出**

減速方程式は $\mathrm dE/\mathrm dt=-(2E/\tau_s)[1+(E_c/E)^{3/2}]$ である。第1項が電子、第2項がイオンによる摩擦を表す。

イオンへ渡る割合は $(E_c/E)^{3/2}/[1+(E_c/E)^{3/2}]=1/[1+(E/E_c)^{3/2}]$ である。

これを $E_\alpha$ から0まで積分し、$E_\alpha$ で割る。$y=E/E_c$ と置くと上式になる。

**仮定**: 古典的な減速。ピッチ角拡散と熱化エネルギーを無視。

**適用限界**: 高速イオンの不安定性による輸送があると成り立たない。

**コード**: `src/physics/collisions.py: ion_heating_fraction(Te)`

**確認**: 閉じた式と数値積分が一致。10 keVで約17%。

**文献**: Stix1972

### 粒子バランス

$$
\begin{aligned}\dot n_{D}&=\tfrac12\mathcal S-\frac{n_D}{\rho_p\tau_E}-n_Dn_T\langle\sigma v\rangle\\ \dot n_{\rm He}&=n_Dn_T\langle\sigma v\rangle-\frac{n_{\rm He}}{\rho\,\tau_E}\end{aligned}
$$

燃料の補給・損失・燃焼と、燃えかす(He灰)の蓄積。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\mathcal S$ | 燃料供給率 | m⁻³ s⁻¹ |
| $\rho_p$ | 燃料の粒子閉じ込め時間/$\tau_E$ | 無次元 |
| $\rho$ | Heの実効閉じ込め時間/$\tau_E$ | 無次元 |
| $\tau_E$ | エネルギー閉じ込め時間 | s |
| $\langle\sigma v\rangle$ | 反応率係数 | m³ s⁻¹ |
| $n_D,n_T$ | 重水素・三重水素の数密度 | m⁻³ |
| $n_{\rm He}$ | ヘリウム灰の数密度 | m⁻³ |

**導出**

各粒子種の連続の式を体積平均する。

Heは壁で跳ね返って戻るため、実効閉じ込め時間は $\tau_{\rm He}/(1-R)$ と長くなる($R$ はリサイクル率)。

定常では $n_{\rm He}=\rho\tau_En_Dn_T\langle\sigma v\rangle$ となる。燃えるほど灰がたまり、燃料が薄まる。この負のフィードバックが遅れて効くため、振動が起こりうる。

**仮定**: 体積平均。準中性。$\rho_p=3$ は仮定値。

**適用限界**: 周辺の中性粒子や不純物の壁相互作用は扱わない。

**コード**: `src/models/multi_d.py: rhs3(t, y, p)`

**確認**: 粒子収支は相対誤差3.9×10⁻⁹で閉じる。

**文献**: Stotler1991

### 高速α粒子の遅れ

$$
\dot W_f=f_{\rm dep}n_Dn_T\langle\sigma v\rangle E_\alpha-\frac{W_f}{\tau_{\rm sd}},\qquad p_\alpha=\frac{W_f}{\tau_{\rm sd}}
$$

生まれたα粒子が熱を渡し終わるまでの時間差を表す。

| 記号 | 意味 | 単位 |
|---|---|---|
| $W_f$ | 高速α粒子のエネルギー密度 | J m⁻³ |
| $\tau_{\rm sd}$ | 減速時間 | s |
| $p_\alpha$ | α加熱密度 | W m⁻³ |
| $\langle\sigma v\rangle$ | 反応率係数 | m³ s⁻¹ |
| $n_D,n_T$ | 重水素・三重水素の数密度 | m⁻³ |

**導出**

エネルギー別の分布を追う代わりに、全エネルギー $W_f$ が1つの時間 $\tau_{\rm sd}$ で熱に変わるとする。

定常では $p_\alpha=f_{\rm dep}RE_\alpha$ に戻る。

減速時間は $\tau_{\rm sd}=\frac{\tau_s}{3}\ln[1+(E_\alpha/E_c)^{3/2}]$ である。減速方程式を積分すると得られる。

**仮定**: 1つの時定数による近似。

**適用限界**: エネルギー分布の詳細や軌道損失は表せない。

**コード**: `src/physics/collisions.py: alpha_slowing_time(ne, Te)`

**確認**: 定常値がモデル2と一致。

**文献**: Stix1972

### 多変数の安定性とHopf分岐

$$
J_{ij}=\frac{\partial f_i}{\partial x_j}\Big|_{x^*},\qquad\det(J-\lambda I)=0,\quad\lambda=\pm i\omega
$$

固定点の周りの線形化。複素固有値の実部が正になると、振動しながら不安定になる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $J$ | Jacobian | 成分による |
| $\lambda$ | 固有値 | s⁻¹ |
| $\omega$ | 振動の角周波数 | s⁻¹ |

**導出**

$\mathbf x=\mathbf x^*+\delta$ と置き、1次まで展開すると $\dot\delta=J\delta$ となる。

解は $e^{\lambda t}$ の重ね合わせで、全固有値の実部が負なら安定である。

1変数では $\lambda$ は実数しかなく、Hopf分岐は起こらない。燃焼と灰のように、速い正のフィードバックと遅い負のフィードバックがあって初めて起こる。

**仮定**: 固定点の近傍。

**適用限界**: 線形解析では、振動が有限振幅で止まるか発散するかは分からない。非線形計算が必要である。

**コード**: `src/models/multi_d.py: jac, continuation`

**確認**: モデル3: $\tau_{\rm He}^*/\tau_E\approx7.9$で複素固有値の実部が0を横切る。

**文献**: Mitarai1988

### Kim–Diamondモデル(L–H遷移、探索的)

$$
\begin{aligned}\dot{\mathcal E}&=\mathcal N\mathcal E-a_1\mathcal E^2-a_2V^2\mathcal E-a_3V_{ZF}^2\mathcal E\\ \dot V_{ZF}&=\frac{b_1\mathcal EV_{ZF}}{1+b_2V^2}-b_3V_{ZF}\\ \dot{\mathcal N}&=-c_1\mathcal E\mathcal N-c_2\mathcal N+q,\quad V=d\,\mathcal N^2\end{aligned}
$$

乱流(被食者)と帯状流(捕食者)の競合でL–H遷移を表す簡約モデル。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\mathcal E$ | 乱流強度 | 無次元 |
| $V_{ZF}$ | 帯状流 | 無次元 |
| $\mathcal N$ | 圧力勾配 | 無次元 |
| $q$ | 加熱による駆動 | 無次元 |

**導出**

乱流は圧力勾配で育ち、自分自身・平均流・帯状流で抑えられる。

帯状流は乱流のReynolds応力で育ち、衝突で減衰する。

圧力勾配は加熱で育ち、乱流輸送と新古典輸送で減る。

勾配が十分大きいと平均流 $V=d\mathcal N^2$ が乱流を消し、H-modeになる。消えた後は $\mathcal N=q/c_2$ で維持されるので、加熱を下げてもすぐには戻らない。これがヒステリシスになる。

**仮定**: 係数は同モデルで使われる値。燃焼との結合(加熱で駆動、H-modeで$\tau_E$が2倍)は本研究の仮定。

**適用限界**: 特定の装置に合わせていない。定性的な議論にだけ使う。

**コード**: `src/models/lh.py: kd, coupled`

**確認**: 後退遷移の理論値0.563に対し、掃引計算0.501(掃引の遅れ)。

**文献**: Kim2003, Diamond1994

## 6 揺らぎ

### 確率微分方程式

$$
\mathrm dT=F(T)\,\mathrm dt-\sigma\sqrt{2\tau_c}\,\frac{T}{\tau_E}\circ\mathrm dW
$$

閉じ込めの揺らぎを入れたモデル4。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\sigma$ | 損失率の相対揺らぎの標準偏差 | 無次元 |
| $\tau_c$ | 揺らぎの相関時間 | s |
| $W$ | Wiener過程 | s^(1/2) |
| $\tau_E$ | エネルギー閉じ込め時間 | s |

**導出**

損失率を $(1+\zeta(t))/\tau_E$ と置く。$\zeta$ は分散 $\sigma^2$、相関時間 $\tau_c$ のOrnstein–Uhlenbeck過程である。

$\tau_c\to0$ で $\zeta\,\mathrm dt\to\sigma\sqrt{2\tau_c}\,\mathrm dW$ となる。相関が $\sigma^2e^{-|t|/\tau_c}$ で、その時間積分が $2\sigma^2\tau_c$ だからである。

有限の相関時間を持つ雑音の極限はStratonovich解釈になる(Wong–Zakaiの定理)。

$$F_{\rm Ito}=F+\frac12gg^\prime=F+\frac{\sigma^2\tau_cT}{\tau_E^2},\qquad g=\sigma\sqrt{2\tau_c}\,T/\tau_E$$

雑音の強さが $T$ に比例する(乗法性)ため、解釈の違いが結果に出る。

**仮定**: 揺らぎは体積全体で一様。$\tau_E$ 一定。

**適用限界**: 燃焼プラズマの $\sigma$ の実測値はない。$\sigma$ は走査した値で、実験値ではない。

**コード**: `src/models/stochastic.py: path(...)`

**確認**: 時間刻みを64倍変えても統計誤差内で一致。

**文献**: Hanggi1990

### Fokker–Planck方程式と定常分布

$$
\partial_tp=-\partial_T(F_{\rm Ito}\,p)+\tfrac12\partial_T^2(g^2p),\qquad p_{\rm st}=\frac{\mathcal C}{g^2}\exp\int\frac{2F_{\rm Ito}}{g^2}\mathrm dT
$$

温度の確率分布の時間変化と、長時間後の分布。

| 記号 | 意味 | 単位 |
|---|---|---|
| $p$ | 確率密度 | keV⁻¹ |
| $g$ | 雑音の振幅 | keV s^(-1/2) |

**導出**

Itôの公式で任意関数 $h(T)$ の期待値の時間微分を取り、部分積分すると得られる。

定常で確率流がゼロ(反射壁)と置く。

$$F_{\rm Ito}p-\frac12\frac{\mathrm d(g^2p)}{\mathrm dT}=0$$

$g^2p$ についての1階方程式として解ける。

双安定なら分布は2つの山を持つ。これは2つの状態が「確率的に行き来する」ことを示すだけで、熱力学的な相の共存とは違う。

**仮定**: 白色雑音、反射境界。

**適用限界**: 有色雑音では近似になる。

**コード**: `src/models/stochastic.py: fokker_planck(...)`

**確認**: 1に規格化されることをテストで確認。

**文献**: Hanggi1990

### 平均脱出時間

$$
\tau_{\rm esc}\simeq\frac{2\pi}{\sqrt{V^{\prime\prime}(T_s)|V^{\prime\prime}(T_u)|}}\,e^{\Delta\Phi},\quad\Delta\Phi=\int_{T_s}^{T_u}\frac{-2F}{g^2}\mathrm dT
$$

揺らぎだけで不安定点を越えるまでの平均時間。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\tau_{\rm esc}$ | 平均脱出時間 | s |
| $T_s,T_u$ | 安定点・不安定点 | keV |
| $\Delta\Phi$ | 障壁の高さ/雑音強度 | 無次元 |

**導出**

脱出時間 $m(T)$ は後退方程式 $F_{\rm Ito}m^\prime+\frac12g^2m^{\prime\prime}=-1$ を満たす。脱出点で $m=0$、反対側で $m^\prime=0$ とする。

1階方程式として2回積分すると厳密解を得る。計算ではこの厳密解を使う。

雑音が弱いときは、積分を安定点と不安定点の周りのガウス積分で近似でき、Kramersの式になる。

$\Delta\Phi\propto1/\sigma^2$ なので、揺らぎを半分にすると指数の中身は4倍になる。

**仮定**: 白色雑音。Kramersの式は $\Delta\Phi\gg1$ のとき。$V$ は $\dot T=-V^\prime$ の有効ポテンシャル。

**適用限界**: $\sigma=0.1$では宇宙年齢をはるかに超える。現実の遷移は揺らぎより制御変数の変化で起こると予想される。

**コード**: `src/models/stochastic.py: mfpt(...)`

**確認**: $\sigma=0.6$: 直接計算792±36 s、厳密解779 s。

**文献**: Hanggi1990

### 線形領域の分散と相関時間

$$
\mathrm{Var}(T)=\frac{g^2(T^*)}{2|\lambda|},\qquad C(t)\propto e^{-|\lambda|t}
$$

分岐に近づくと揺らぎが大きく、ゆっくりになる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $C(t)$ | 自己相関関数 | keV² |
| $\lambda$ | 成長率(固有値) | s⁻¹ |

**導出**

固定点の周りで $\dot\delta=-|\lambda|\delta+g\eta(t)$ と線形化する。$\eta$ は白色雑音である。

分散の時間発展は $\frac{\mathrm d}{\mathrm dt}\langle\delta^2\rangle=-2|\lambda|\langle\delta^2\rangle+g^2$ で、定常値が第1式になる。

$|\lambda|\to0$ で分散も相関時間も発散する。

**仮定**: 小さい揺らぎ、$\tau_c\ll1/|\lambda|$。

**適用限界**: 折れ点のごく近くでは線形近似が破れ、発散は有限の値で止まる。

**コード**: `experiments/ext.py: exp12`

**確認**: 数値と理論の差は分散で数%以内。

**文献**: Scheffer2009

## 7 空間とサイズ

### 径方向熱輸送

$$
\frac{\partial w}{\partial t}=\frac1r\frac{\partial}{\partial r}\Bigl(r\chi\frac{\partial w}{\partial r}\Bigr)+p_{\rm aux}+p_\alpha-p_{\rm br}-\frac{w}{\tau_{\rm loc}}
$$

モデル5。中心の熱が拡散で外へ逃げる円柱プラズマ。

| 記号 | 意味 | 単位 |
|---|---|---|
| $r$ | 小半径 | m |
| $\chi$ | 熱拡散率 | m² s⁻¹ |
| $\tau_{\rm loc}$ | 局所損失の時定数(仮想的) | s |
| $p_{\rm aux}$ | 外部加熱密度 | W m⁻³ |
| $p_\alpha$ | α加熱密度 | W m⁻³ |
| $p_{\rm br}$ | 制動放射損失密度 | W m⁻³ |

**導出**

局所のエネルギー保存に、Fourier則 $\mathbf q=-\chi\nabla w$ を入れる。

円柱対称で書き下す。磁力線に沿った輸送は非常に速いので、磁気面上の温度は一様とし、$r$ だけを残す。

体積平均すると、$\tau_E\simeq a^2/(5.78\chi)$ が出る。5.78はBessel関数 $J_0$ の最初の零点2.405の2乗である。

**仮定**: 密度一様、$\chi$一定、軸で勾配ゼロ、端で温度固定。

**適用限界**: MHD平衡、臨界勾配、ペデスタルは含まない。トカマク全体のシミュレーションではない。

**コード**: `src/models/spatial.py: Radial`

**確認**: 拡散の固有値がBessel零点の理論値と10⁻⁴で一致。格子収束は2次。

**文献**: Freidberg2015

### 相似則(サイズ極限がない理由)

$$
\mathcal N=\frac{na^2}{\chi},\quad \mathcal P=\frac{p_{\rm aux}a^2}{n\chi}\quad\Rightarrow\quad T=\Theta\Bigl(\frac ra,\frac{\chi t}{a^2};\mathcal N,\mathcal P\Bigr)
$$

輸送だけで冷えるプラズマでは、装置の大きさは時間の単位を変えるだけで、転移を鋭くしない。

| 記号 | 意味 | 単位 |
|---|---|---|
| $\mathcal N$ | Lawsonパラメータに相当する組 | m⁻³ s |
| $\mathcal P$ | 規格化した外部加熱 | J(keV換算可) |
| $p_{\rm aux}$ | 外部加熱密度 | W m⁻³ |
| $\chi$ | 熱拡散率 | m² s⁻¹ |

**導出**

$\rho=r/a$、$s=\chi t/a^2$、$w=c_wT$、$c_w\propto n$ を代入し、全体を $n\chi/a^2$ で割る。

$p_\alpha$ と $p_{\rm br}$ はともに $n^2$ に比例するので、係数は $n^2\cdot a^2/(n\chi)=na^2/\chi=\mathcal N$ となる。

残る組は $\mathcal N$ と $\mathcal P$ だけである。大きさ $a$ は単独では現れない。

相転移の有限サイズスケーリングでは、サイズと相関長の比 $a/\xi$ を大きくできることが前提になる。ここでは $\tau_E\propto a^2/\chi$ なので、相関長 $\sqrt{\chi\tau_E}$ がいつも $a$ に比例し、比を変えられない。

**仮定**: 局所損失なし、端の温度が固定。$\chi$は一定、または大きさによらない関数 $g(T,a\nabla T/T)$ に定数をかけた形。

**適用限界**: 数値計算で確かめたのは $\chi$ が一定の場合だけである。局所損失が支配的になると成り立たない。

**コード**: `experiments/ext.py: exp15`

**確認**: $a=1$, 4, 16 mの燃焼曲線が全桁で一致。$|\lambda_1|\tau_E=4.72$で一定。

**文献**: Binder1987

### 燃焼フロントと臨界半径

$$
v=0\iff\int_{T_1}^{T_3}g(T)\,\mathrm dT=0,\qquad R_c\simeq\frac{\chi}{v_\infty}
$$

広い系で高温領域が広がるか縮むかを決める条件。

| 記号 | 意味 | 単位 |
|---|---|---|
| $v$ | 平面フロントの速度 | m s⁻¹ |
| $g(T)$ | 局所の温度変化率 | keV s⁻¹ |
| $R_c$ | 円柱状の高温領域が広がる最小半径 | m |
| $\chi$ | 熱拡散率 | m² s⁻¹ |

**導出**

移動座標 $z=x-vt$ で $\chi T^{\prime\prime}+vT^\prime+g(T)=0$ となる。

$T^\prime$ をかけて全空間で積分する。

$$v\int T^{\prime2}\,\mathrm dz=\int_{T_1}^{T_3}g\,\mathrm dT$$

速度の符号は等面積則で決まる。長さと時間の規格化から $v\propto\sqrt\chi$ である。

円柱では曲率項 $\chi/R$ がフロントを引き戻し、$\dot R=v_\infty-\chi/R$ となる。釣り合いから $R_c$ が決まる。

**仮定**: 系がフロントの幅より十分大きい。局所損失がある。

**適用限界**: 通常のトカマクでは高温領域の幅が装置サイズと同程度で、フロントの概念は当てはまりにくい。

**コード**: `experiments/ext.py: exp14`

**確認**: 速度ゼロの加熱136.49 kW/m³、等面積則136.54 kW/m³。$R_c=1.79$ m、近似式1.82 m。

**文献**: Schlogl1972

### Binder比と有限サイズスケーリング

$$
U_4=1-\frac{\langle m^4\rangle}{3\langle m^2\rangle^2},\qquad U_4=\tilde U\bigl[(r-r_c)L^{1/\nu}\bigr]
$$

相転移があるなら、異なるサイズの曲線が1点で交わる。

| 記号 | 意味 | 単位 |
|---|---|---|
| $m$ | 空間平均した秩序変数 | 無次元 |
| $L$ | 系の大きさ | 格子数 |
| $\nu$ | 相関長の臨界指数 | 無次元 |

**導出**

無秩序側では $m$ が多数の独立な領域の平均になり、中心極限定理でガウス分布に近づく。$\langle m^4\rangle=3\langle m^2\rangle^2$ なので $U_4\to0$ となる。

秩序側では $m=\pm m_0$ に集中し、$U_4\to2/3$ となる。

臨界点では相関長が無限大なので、$U_4$ は $L$ によらない。曲線の交点が転移点を与える。

**仮定**: カスプ標準形に局所拡散と局所白色雑音を加えた格子模型。

**適用限界**: トカマクの模型ではない。磁気面で温度が一様なら実効次元は1で、有限の雑音では転移しない。

**コード**: `src/models/lattice.py: run(...)`

**確認**: 1次元では交点なし。2次元では交点あり($L\le32$のため指数は決めない)。

**文献**: Binder1987, Odor2004
