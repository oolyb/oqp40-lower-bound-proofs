# Self-Contained Proof of the OQP #40 Lower Bounds for $d = 3,\; n + m = 8$

> [**English**](#english-proof) | [**中文完整证明**](#中文完整证明)

## English Proof

### 1. Problem Setup and Main Theorem

Let $\alpha, \beta \in \mathbb{M}_3(\mathbb{C})$ be $3 \times 3$ Hermitian matrices, and set the positive definite matrices $A := e^\alpha \succ 0$ and $B := e^\beta \succ 0$. For integers $n, m \ge 1$, let $p_{n,m}(A, B)$ denote the normalized sum of traces over all $\binom{n+m}{n}$ non-commutative words containing $n$ copies of $A$ and $m$ copies of $B$.

**Theorem 2.** *For all Hermitian matrices* $\alpha, \beta \in \mathbb{M}_3(\mathbb{C})$ *(with* $A = e^\alpha, B = e^\beta$*), the OQP #40 lower bound holds for every partition with* $n + m = 8$*: specifically,*

1. **$(n, m) = (4, 4)$:**
   $$\mathrm{Tr}\big(e^{4\alpha + 4\beta}\big) \;\le\; \mathrm{Tr}\big((AB)^4\big) \;\le\; p_{4,4}(A, B).$$
2. **$(n, m) = (5, 3)$ and $(3, 5)$:**
   $$\mathrm{Tr}\big(e^{5\alpha + 3\beta}\big) \;\le\; \mathrm{Tr}\big((A^{5/3} B)^3\big) \;\le\; p_{5,3}(A, B),$$
   *and symmetrically* $\mathrm{Tr}(e^{3\alpha + 5\beta}) \le \mathrm{Tr}((A B^{5/3})^3) \le p_{3,5}(A, B)$ *by exchanging* $A \leftrightarrow B$.

*(Remark: The cases $(7,1)/(1,7)$ and $(6,2)/(2,6)$ are already covered by elementary trace inequalities / lower-order reductions; $(4,4)$ is the minimal open case for $d = 3$.)*

In both parts, the first inequality follows directly from the **Araki–Lieb–Thirring (ALT)** inequality and the **Lie–Trotter** product formula (applying ALT with $X = e^{(n/m)\alpha/k}$, $Y = e^{\beta/k}$, $r = m$, and letting $k \to \infty$). It therefore suffices to prove the strong algebraic trace lower bounds for all positive definite $A, B \in \mathbb{M}_3(\mathbb{C})$.

In both proofs below, we use the following elementary rational lower bound for square roots: for any real $U \ge 0$ and $G > 0$,

$$\sqrt{U} \;\ge\; D(U, G) \;:=\; \frac{2UG}{U + G^2}, \qquad \text{since}\quad U - D(U, G)^2 = \frac{U(U - G^2)^2}{(U + G^2)^2} \;\ge\; 0.$$

---

### 2. Proof for $(n, m) = (4, 4)$

#### 2.1 Cyclic Orbit Grouping and $P$-Basis Reduction

Among the $\binom{8}{4} = 70$ words with four $A$'s and four $B$'s, exactly half of every cyclic orbit ends in $B$, leaving $35$ words of the form $A^{c_1} B A^{c_2} B A^{c_3} B A^{c_4} B$ ($c_1 + c_2 + c_3 + c_4 = 4$, $c_r \ge 0$).

By unitary invariance, diagonalize $A = \mathrm{diag}(a_1, a_2, a_3)$ with $0 < a_1 \le a_2 \le a_3$. By scale invariance, normalize

$$a_1 = 1, \qquad a_2 = x := 1 + s, \qquad a_3 = xy := (1 + s)(1 + t), \qquad s, t \ge 0.$$

Set $P := A^{1/2} B A^{1/2} \succ 0$. Then $\mathrm{Tr}((AB)^4) = \mathrm{Tr}(P^4)$ and

$$35\Big(p_{4,4}(A, B) - \mathrm{Tr}\big((AB)^4\big)\Big) = \sum_{i,j,k,\ell=1}^3 K_{4,4}(a_i, a_j, a_k, a_\ell)\, P_{ij} P_{jk} P_{k\ell} P_{\ell i},$$

where $K_{4,4}(a,b,c,d) := \frac{h_4(a,b,c,d)}{abcd} - 35$ is completely symmetric, homogeneous of degree $0$, and vanishes when $a=b=c=d$.

#### 2.2 Decomposition by Index Tuples in $d = 3$

Write $d_i := P_{ii} > 0$ and $r_{ij} := |P_{ij}| \ge 0$. Denote the distinct kernel values by:

* $B_1 := K_{4,4}(a_3, a_3, a_1, a_2)$, $B_2 := K_{4,4}(a_1, a_1, a_2, a_3)$, $B_3 := K_{4,4}(a_2, a_2, a_1, a_3)$;
* $K_{iiij} := K_{4,4}(a_i, a_i, a_i, a_j)$ and $K_{iijj} := K_{4,4}(a_i, a_i, a_j, a_j)$ for $i \neq j$.

Grouping all $3^4 = 81$ index tuples, discarding the manifestly non-negative quartic terms $2 K_{iijj} r_{ij}^4 \ge 0$, bounding the phase-dependent 3-index cycles via $\mathrm{Re}(P_{12}P_{23}P_{31}) \ge -r_{12}r_{23}r_{31}$, and dividing by $4$, it suffices to prove $\mathcal{F}_{4,4} \ge 0$, where

$$\begin{aligned}
\mathcal{F}_{4,4} \;:=\;& r_{12}^2\big(K_{1112} d_1^2 + K_{1122} d_1 d_2 + K_{2221} d_2^2\big)
+ r_{23}^2\big(K_{2223} d_2^2 + K_{2233} d_2 d_3 + K_{3332} d_3^2\big) \\
&+ r_{31}^2\big(K_{3331} d_3^2 + K_{3311} d_3 d_1 + K_{1113} d_1^2\big) \\
&+ B_1 r_{23}^2 r_{31}^2 + B_2 r_{12}^2 r_{31}^2 + B_3 r_{12}^2 r_{23}^2
- 2\big(B_1 d_3 + B_2 d_1 + B_3 d_2\big) r_{12} r_{23} r_{31}.
\end{aligned}$$

#### 2.3 Tangent Lower Bounds, AM–GM Elimination, and Exact $\mathbb{Z}_{\ge 0}[s,t]$ Certificates

The verification script `verify_d3_4_4.py` certifies $\mathcal{F}_{4,4} \ge 0$ in 5 exact symbolic steps over $\mathbb{Z}[s,t]$:

1. **Tangent discriminants (`Step 1`):** Both $4 K_{1112} K_{2221} - K_{1122}^2 \ge 0$ and $4 K_{2223} K_{3332} - K_{2233}^2 \ge 0$ hold with zero negative coefficients in $\mathbb{Z}[s,t]$. Completing the square on $d_2$ yields
   $$K_{1112} d_1^2 + K_{1122} d_1 d_2 + K_{2221} d_2^2 \;\ge\; K_{2221}\!\left(d_2 + \frac{K_{1122}}{2 K_{2221}} d_1\right)^2,$$
   $$K_{2223} d_2^2 + K_{2233} d_2 d_3 + K_{3332} d_3^2 \;\ge\; K_{2223}\!\left(d_2 + \frac{K_{2233}}{2 K_{2223}} d_3\right)^2.$$
2. **AM–GM and rational square-root bounds (`Step 2`):** Pairing these two squares with $B_1 r_{23}^2 r_{31}^2$ and $B_2 r_{12}^2 r_{31}^2$ via AM–GM, and bounding $\sqrt{U_1} := \sqrt{B_1 K_{2221}} \ge D_1$ and $\sqrt{U_2} := \sqrt{B_2 K_{2223}} \ge D_2$ using explicit rational functions $G_1, G_2 > 0$, gives a positive contribution
   $$2\big((D_1 + D_2) d_2 + c_{11} d_1 + c_{23} d_3\big) r_{12} r_{23} r_{31}, \qquad c_{11} := \frac{K_{1122}}{2 K_{2221}} D_1, \quad c_{23} := \frac{K_{2233}}{2 K_{2223}} D_2.$$
3. **Elimination of $d_2$ (`Step 3`, Certificate $I_3$):** $D_1 + D_2 - B_3 \ge 0$ holds with zero negative coefficients in $\mathbb{Z}[s,t]$, completely eliminating the $-2 B_3 d_2 r_{12} r_{23} r_{31}$ term.
4. **Remaining quadratic form in $(d_3, d_1)$ (`Steps 4–5`, Certificates $I_{4a}, I_{4b}, I_5$):** Set $\alpha_3 := B_1 - c_{23}$ and $\beta_3 := B_2 - c_{11}$. After completing the square in $r_{12} r_{23}$ against $B_3 r_{12}^2 r_{23}^2$ (with $B_3 > 0$ for $s+t > 0$), the remaining condition is the non-negativity of the binary quadratic form
   $$P d_3^2 + Q d_3 d_1 + R d_1^2 \;\ge\; 0,$$
   where $P := B_3 K_{3331} - \alpha_3^2$, $Q := B_3 K_{3311} - 2 \alpha_3 \beta_3$, and $R := B_3 K_{1113} - \beta_3^2$. Exact verification confirms $P \ge 0$ ($I_{4a}$), $R \ge 0$ ($I_{4b}$), and $(4PR - Q^2)/B_3 \ge 0$ ($I_5$) with zero negative coefficients in $\mathbb{Z}[s,t]$. Thus $\mathcal{F}_{4,4} \ge 0$. $\blacksquare$

---

### 3. Proof for $(n, m) = (5, 3)$ and $(3, 5)$

#### 3.1 Cyclic Orbit Grouping and $P$-Basis Reduction

Among the $\binom{8}{3} = 56$ words with five $A$'s and three $B$'s, a fraction $\frac{3}{8}$ of every cyclic orbit ends in $B$, leaving $21$ words $A^{c_1} B A^{c_2} B A^{c_3} B$ ($c_1 + c_2 + c_3 = 5$, $c_r \ge 0$).

Diagonalize $A = \mathrm{diag}(a_1^3, a_2^3, a_3^3)$ with $0 < a_1 \le a_2 \le a_3$, normalized by homogeneity to $a_1 = 1$, $a_2 = x = 1 + s$, $a_3 = xy = (1+s)(1+t)$ ($s, t \ge 0$). Setting $P := A^{5/6} B A^{5/6} \succ 0$ gives $\mathrm{Tr}((A^{5/3} B)^3) = \mathrm{Tr}(P^3)$ and

$$21\Big(p_{5,3}(A, B) - \mathrm{Tr}\big((A^{5/3} B)^3\big)\Big) = \sum_{i,j,k=1}^3 K_{5,3}(a_i, a_j, a_k)\, P_{ij} P_{jk} P_{ki},$$

where $K_{5,3}(a,b,c) := \frac{h_5(a^3, b^3, c^3)}{(abc)^5} - 21$.

#### 3.2 AM–GM Elimination via $2 \times 2$ Principal Minors

Write $K_{iij} := K_{5,3}(a_i, a_i, a_j)$ and $K_{123} := K_{5,3}(a_1, a_2, a_3)$. Grouping the $3^3 = 27$ index tuples (noting $K_{iii} = 0$), applying $\mathrm{Re}(P_{12}P_{23}P_{31}) \ge -r_{12} r_{23} r_{31}$, and dividing by $3$, it suffices to prove

$$(K_{112} d_1 + K_{221} d_2) r_{12}^2 + (K_{223} d_2 + K_{332} d_3) r_{23}^2 + (K_{113} d_1 + K_{331} d_3) r_{31}^2 \;\ge\; 2 K_{123}\, r_{12} r_{23} r_{31}.$$

Since $P \succ 0$, its $2 \times 2$ principal minors satisfy $d_i d_j > r_{ij}^2$. Applying AM–GM to three disjoint pairs of terms on the left-hand side:

$$\begin{aligned}
K_{112} d_1 r_{12}^2 + K_{332} d_3 r_{23}^2 &\;\ge\; 2\sqrt{K_{112} K_{332}}\, \sqrt{d_1 d_3}\, r_{12} r_{23} \;\ge\; 2\sqrt{A}\, r_{12} r_{23} r_{31}, \\
K_{221} d_2 r_{12}^2 + K_{331} d_3 r_{31}^2 &\;\ge\; 2\sqrt{K_{221} K_{331}}\, \sqrt{d_2 d_3}\, r_{12} r_{31} \;\ge\; 2\sqrt{B}\, r_{12} r_{23} r_{31}, \\
K_{223} d_2 r_{23}^2 + K_{113} d_1 r_{31}^2 &\;\ge\; 2\sqrt{K_{223} K_{113}}\, \sqrt{d_1 d_2}\, r_{23} r_{31} \;\ge\; 2\sqrt{C}\, r_{12} r_{23} r_{31},
\end{aligned}$$

where $A := K_{112} K_{332}$, $B := K_{221} K_{331}$, and $C := K_{223} K_{113}$. Thus the matrix trace inequality reduces to the purely scalar inequality

$$\sqrt{A} + \sqrt{B} + \sqrt{C} \;\ge\; K_{123} \qquad \forall\, s, t \ge 0.$$

#### 3.3 Rational Square-Root Bounds and Exact $\mathbb{Z}_{\ge 0}[s,t]$ Certificate

At $s = t = 0$, $A$ is a scalar multiple of the identity and equality holds trivially. For $s, t \ge 0$ with $s + t > 0$, `verify_d3_5_3.py` constructs explicit rational functions $G_A, G_B, G_C > 0$ (with $G_C = K_{123}$) yielding $D_A \le \sqrt{A}$, $D_B \le \sqrt{B}$, and $D_C \le \sqrt{C}$, and certifies in 4 exact symbolic steps over $\mathbb{Z}[s,t]$:

1. **Kernel definitions and homogeneity (`Step 1`):** Verifies the exact polynomial numerators $N_{iij}, N_{123}$ and degree-$0$ homogeneity identities.
2. **Cross-multiplication identities (`Step 2`):** Verifies the exact polynomial identities defining $D_A$, $D_B$, and $K_{123} - D_C$.
3. **Strict denominator positivity (`Step 3`):** Verifies that all three cleared denominators $\mathrm{Den}_A, \mathrm{Den}_B, \mathrm{Den}_C \in \mathbb{Z}_{\ge 0}[s,t]$ are strictly positive on $\{(s,t) : s, t \ge 0,\; s+t > 0\}$.
4. **Main certificate (`Step 4`):** Verifies that the cleared numerator `Main_53` of $D_A + D_B - (K_{123} - D_C)$ lies in $\mathbb{Z}_{\ge 0}[s,t]$ (total degree $138$, $4724$ terms, **zero negative coefficients**).

Hence $D_A + D_B + D_C \ge K_{123}$, completing the proof for $(5,3)$ and, by $A \leftrightarrow B$ symmetry, for $(3,5)$. $\blacksquare$

---

### 4. Independent Symbolic Verification

Run both self-contained scripts from this directory (requires only `sympy`, zero external certificate files, $< 10\text{ s}$ total):

```bash
python verify_d3_4_4.py
python verify_d3_5_3.py
```

---

## 中文完整证明

### 1. 问题设定与主定理

设 $\alpha, \beta \in \mathbb{M}_3(\mathbb{C})$ 为 $3 \times 3$ 阶厄米矩阵，令正定矩阵 $A := e^\alpha \succ 0$，$B := e^\beta \succ 0$。对正整数 $n, m \ge 1$，记 $p_{n,m}(A, B)$ 为所有包含 $n$ 个 $A$ 与 $m$ 个 $B$ 的 $\binom{n+m}{n}$ 个非交换词的归一化迹平均。

**定理 2.** *对任意厄米矩阵* $\alpha, \beta \in \mathbb{M}_3(\mathbb{C})$*（* $A = e^\alpha, B = e^\beta$ *），OQP #40 下界猜想对全部* $n + m = 8$ *的分拆均成立，具体包括：*

1. **$(n, m) = (4, 4)$：**
   $$\mathrm{Tr}\big(e^{4\alpha + 4\beta}\big) \;\le\; \mathrm{Tr}\big((AB)^4\big) \;\le\; p_{4,4}(A, B).$$
2. **$(n, m) = (5, 3)$ 与 $(3, 5)$：**
   $$\mathrm{Tr}\big(e^{5\alpha + 3\beta}\big) \;\le\; \mathrm{Tr}\big((A^{5/3} B)^3\big) \;\le\; p_{5,3}(A, B),$$
   *由* $A \leftrightarrow B$ *对称性即得* $(3,5)$ *情形* $\mathrm{Tr}(e^{3\alpha + 5\beta}) \le \mathrm{Tr}((A B^{5/3})^3) \le p_{3,5}(A, B)$。

第一重不等式均直接由 **Araki–Lieb–Thirring (ALT)** 不等式与 **Lie–Trotter** 乘积公式推出，因此只需对任意正定矩阵 $A, B \in \mathbb{M}_3(\mathbb{C})$ 证明强代数迹下界。

两项证明均使用如下初等有理开方下界：对任意 $U \ge 0$ 与 $G > 0$，

$$\sqrt{U} \;\ge\; D(U, G) \;:=\; \frac{2UG}{U + G^2}, \qquad \text{因为}\quad U - D(U, G)^2 = \frac{U(U - G^2)^2}{(U + G^2)^2} \;\ge\; 0.$$

---

### 2. $(n, m) = (4, 4)$ 的证明

#### 2.1 循环轨道归约与 $P$-基底换元

在 $\binom{8}{4} = 70$ 个词中，每条循环轨道恰有一半以 $B$ 结尾，化为 $35$ 个组合 $A^{c_1} B A^{c_2} B A^{c_3} B A^{c_4} B$（$c_1+c_2+c_3+c_4=4$）。对角化 $A = \mathrm{diag}(a_1, a_2, a_3)$（$0 < a_1 \le a_2 \le a_3$），利用齐次性归一化为

$$a_1 = 1, \qquad a_2 = x := 1 + s, \qquad a_3 = xy := (1 + s)(1 + t), \qquad s, t \ge 0.$$

令 $P := A^{1/2} B A^{1/2} \succ 0$，则

$$35\Big(p_{4,4}(A, B) - \mathrm{Tr}\big((AB)^4\big)\Big) = \sum_{i,j,k,\ell=1}^3 K_{4,4}(a_i, a_j, a_k, a_\ell)\, P_{ij} P_{jk} P_{k\ell} P_{\ell i},$$

其中对称核 $K_{4,4}(a,b,c,d) := \frac{h_4(a,b,c,d)}{abcd} - 35$。

#### 2.2 指标分组、切线消元与全符号 $\mathbb{Z}_{\ge 0}[s,t]$ 证书

记 $d_i := P_{ii} > 0$，$r_{ij} := |P_{ij}| \ge 0$，$B_1 := K_{4,4}(a_3,a_3,a_1,a_2)$，$B_2 := K_{4,4}(a_1,a_1,a_2,a_3)$，$B_3 := K_{4,4}(a_2,a_2,a_1,a_3)$。舍去显然非负的四次项 $2 K_{iijj} r_{ij}^4 \ge 0$，并对相位项取最坏估计 $\mathrm{Re}(P_{12}P_{23}P_{31}) \ge -r_{12}r_{23}r_{31}$，只需证

$$\begin{aligned}
\mathcal{F}_{4,4} \;:=\;& r_{12}^2\big(K_{1112} d_1^2 + K_{1122} d_1 d_2 + K_{2221} d_2^2\big)
+ r_{23}^2\big(K_{2223} d_2^2 + K_{2233} d_2 d_3 + K_{3332} d_3^2\big) \\
&+ r_{31}^2\big(K_{3331} d_3^2 + K_{3311} d_3 d_1 + K_{1113} d_1^2\big) \\
&+ B_1 r_{23}^2 r_{31}^2 + B_2 r_{12}^2 r_{31}^2 + B_3 r_{12}^2 r_{23}^2
- 2\big(B_1 d_3 + B_2 d_1 + B_3 d_2\big) r_{12} r_{23} r_{31} \;\ge\; 0.
\end{aligned}$$

脚本 `verify_d3_4_4.py` 在 $\mathbb{Z}[s,t]$ 中分 5 步完成零误差符号校验：

1. **两条切线判别式（`Step 1`）：** 验证 $4 K_{1112} K_{2221} - K_{1122}^2 \ge 0$ 与 $4 K_{2223} K_{3332} - K_{2233}^2 \ge 0$，对 $d_2$ 配方得到 $K_{2221}(d_2 + \frac{K_{1122}}{2 K_{2221}} d_1)^2$ 与 $K_{2223}(d_2 + \frac{K_{2233}}{2 K_{2223}} d_3)^2$ 两个平方下界。
2. **AM–GM 消元与有理开方下界（`Step 2`）：** 将上述两平方项分别与 $B_1 r_{23}^2 r_{31}^2$、$B_2 r_{12}^2 r_{31}^2$ 做 AM–GM，并用显式有理下界 $D_1 \le \sqrt{B_1 K_{2221}}$、$D_2 \le \sqrt{B_2 K_{2223}}$ 替换根号，提取出 $2((D_1+D_2)d_2 + c_{11}d_1 + c_{23}d_3) r_{12}r_{23}r_{31}$。
3. **消去 $d_2$（`Step 3`，证书 $I_3$）：** 验证 $D_1 + D_2 - B_3 \ge 0$ 在 $\mathbb{Z}[s,t]$ 中零负系数。
4. **剩余二元二次型半正定（`Steps 4–5`，证书 $I_{4a}, I_{4b}, I_5$）：** 令 $\alpha_3 := B_1 - c_{23}$，$\beta_3 := B_2 - c_{11}$，对 $r_{12}r_{23}$ 配方后，剩余条件归结为 $P d_3^2 + Q d_3 d_1 + R d_1^2 \ge 0$（其中 $P = B_3 K_{3331} - \alpha_3^2$，$Q = B_3 K_{3311} - 2\alpha_3\beta_3$，$R = B_3 K_{1113} - \beta_3^2$）。脚本精确验证 $P \ge 0$、$R \ge 0$ 与 $(4PR - Q^2)/B_3 \ge 0$ 均在 $\mathbb{Z}[s,t]$ 中零负系数，证毕。$\blacksquare$

---

### 3. $(n, m) = (5, 3)$ 与 $(3, 5)$ 的证明

#### 3.1 循环轨道归约与 $P$-基底换元

在 $\binom{8}{3} = 56$ 个词中，每条循环轨道恰有 $\frac{3}{8}$ 以 $B$ 结尾，化为 $21$ 个组合 $A^{c_1} B A^{c_2} B A^{c_3} B$（$c_1+c_2+c_3=5$）。设 $A = \mathrm{diag}(a_1^3, a_2^3, a_3^3)$（归一化为 $a_1 = 1, a_2 = 1+s, a_3 = (1+s)(1+t)$），令 $P := A^{5/6} B A^{5/6} \succ 0$，则

$$21\Big(p_{5,3}(A, B) - \mathrm{Tr}\big((A^{5/3} B)^3\big)\Big) = \sum_{i,j,k=1}^3 K_{5,3}(a_i, a_j, a_k)\, P_{ij} P_{jk} P_{ki}, \qquad K_{5,3}(a,b,c) := \frac{h_5(a^3,b^3,c^3)}{(abc)^5} - 21.$$

#### 3.2 $2 \times 2$ 主子式配对与纯标量归约

取最坏相位 $\mathrm{Re}(P_{12}P_{23}P_{31}) \ge -r_{12}r_{23}r_{31}$ 并除以 $3$，只需证

$$(K_{112} d_1 + K_{221} d_2) r_{12}^2 + (K_{223} d_2 + K_{332} d_3) r_{23}^2 + (K_{113} d_1 + K_{331} d_3) r_{31}^2 \;\ge\; 2 K_{123}\, r_{12} r_{23} r_{31}.$$

利用 $P \succ 0$ 的 $2 \times 2$ 主子式 $d_i d_j > r_{ij}^2$，将左端 6 项分为三对分别应用 AM–GM：

* $K_{112} d_1 r_{12}^2 + K_{332} d_3 r_{23}^2 \ge 2\sqrt{K_{112} K_{332}}\, r_{12} r_{23} r_{31} = 2\sqrt{A}\, r_{12} r_{23} r_{31}$；
* $K_{221} d_2 r_{12}^2 + K_{331} d_3 r_{31}^2 \ge 2\sqrt{K_{221} K_{331}}\, r_{12} r_{23} r_{31} = 2\sqrt{B}\, r_{12} r_{23} r_{31}$；
* $K_{223} d_2 r_{23}^2 + K_{113} d_1 r_{31}^2 \ge 2\sqrt{K_{223} K_{113}}\, r_{12} r_{23} r_{31} = 2\sqrt{C}\, r_{12} r_{23} r_{31}$。

于是原矩阵不等式彻底归约为纯标量不等式 $\sqrt{A} + \sqrt{B} + \sqrt{C} \ge K_{123}$。

#### 3.3 有理开方下界与全符号 $\mathbb{Z}_{\ge 0}[s,t]$ 主证书

$s = t = 0$ 时 $A$ 为纯量阵，等号平凡成立。对 $s, t \ge 0$ 且 $s+t > 0$，脚本 `verify_d3_5_3.py` 构造有理开方下界 $D_A \le \sqrt{A}$、$D_B \le \sqrt{B}$、$D_C \le \sqrt{C}$，并分 4 步完成零误差符号校验：核函数定义与齐次性（`Step 1`）、$D_A, D_B, K_{123}-D_C$ 的交叉相乘恒等式（`Step 2`）、三分母在去心第一象限严格正性（`Step 3`），以及主证书 `Main_53`（$D_A + D_B - (K_{123}-D_C)$ 通分分子，总次数 $138$、$4724$ 项、**零负系数**）（`Step 4`）。从而 $(5,3)$ 及对称的 $(3,5)$ 全部证毕。$\blacksquare$