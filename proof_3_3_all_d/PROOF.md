# Self-Contained Proof of the OQP #40 Lower Bound for $(n,m)=(3,3)$ in Arbitrary Dimension

> [**English**](#english-proof) | [**中文完整证明**](#中文完整证明)

---

## English Proof

### 1. Problem Setup and Main Theorem

Let $d \ge 1$ be an arbitrary integer, and let $\alpha, \beta \in \mathbb{M}_d(\mathbb{C})$ be $d \times d$ Hermitian matrices. Set the positive definite matrices $A := e^\alpha \succ 0$ and $B := e^\beta \succ 0$.

Let $\mathcal{W}_{3,3}$ denote the set of all $\binom{6}{3} = 20$ non-commutative words consisting of three copies of $A$ and three copies of $B$. The normalized trace polynomial $p_{3,3}(A, B)$ is defined by
$$p_{3,3}(A, B) \;:=\; \frac{1}{20} \sum_{W \in \mathcal{W}_{3,3}} \mathrm{Tr}(W).$$

**Theorem 1.** *For every dimension $d \ge 1$ and all Hermitian matrices $\alpha, \beta \in \mathbb{M}_d(\mathbb{C})$ (with $A = e^\alpha, B = e^\beta$),*
$$\mathrm{Tr}\big(e^{3\alpha + 3\beta}\big) \;\le\; \mathrm{Tr}\big((AB)^3\big) \;\le\; p_{3,3}(A, B).$$

---

### 2. Step 1: Reduction to the Algebraic Trace Inequality

The first inequality follows immediately from the Araki–Lieb–Thirring (ALT) inequality and the Lie–Trotter product formula. Recall that the ALT inequality states that for any positive semidefinite matrices $X, Y \succeq 0$, any real $r > 0$, and any $m \ge 1$,
$$\mathrm{Tr}\!\left(\big(Y^{1/2} X Y^{1/2}\big)^{mr}\right) \;\le\; \mathrm{Tr}\!\left(\big(Y^{m/2} X^m Y^{m/2}\big)^r\right).$$
Applying this with $X = e^{\alpha/m}$, $Y = e^{\beta/m}$, and $r = 3$ yields, for every integer $m \ge 1$,
$$\mathrm{Tr}\!\left(\big(e^{\beta/(2m)} e^{\alpha/m} e^{\beta/(2m)}\big)^{3m}\right) \;\le\; \mathrm{Tr}\!\left(\big(e^{\beta/2} e^\alpha e^{\beta/2}\big)^3\right) = \mathrm{Tr}\big((AB)^3\big).$$
Letting $m \to \infty$ and applying the Lie–Trotter product formula $\lim_{m \to \infty} (e^{\beta/(2m)} e^{\alpha/m} e^{\beta/(2m)})^m = e^{\alpha + \beta}$ gives
$$\mathrm{Tr}\big(e^{3\alpha + 3\beta}\big) \;\le\; \mathrm{Tr}\big((AB)^3\big).$$

It therefore suffices to prove the purely algebraic lower bound $\mathrm{Tr}((AB)^3) \le p_{3,3}(A, B)$ for all positive definite matrices $A, B \succ 0$.

---

### 3. Step 2: Cyclic Orbit Grouping and $P$-Basis Reduction

#### 3.1 From 20 Words to 10 Compositions
Every word $W \in \mathcal{W}_{3,3}$ has length $6$, containing three $A$'s and three $B$'s. Under cyclic shifts of letters (which preserve the trace $\mathrm{Tr}(XY) = \mathrm{Tr}(YX)$), $\mathcal{W}_{3,3}$ partitions into cyclic orbits. In every cyclic orbit, the proportion of words ending in $B$ is exactly $\frac{3}{6} = \frac{1}{2}$. Specifically:
* $A^3 B^3$: orbit of size $6$, with $3$ words ending in $B$;
* $A^2 B A B^2$: orbit of size $6$, with $3$ words ending in $B$;
* $A^2 B^2 A B$: orbit of size $6$, with $3$ words ending in $B$;
* $(AB)^3$: orbit of size $2$, with $1$ word ending in $B$.

The $10$ words ending in $B$ are in exact bijection with non-negative integer compositions $c_1 + c_2 + c_3 = 3$ via $W = A^{c_1} B A^{c_2} B A^{c_3} B$. Hence,
$$p_{3,3}(A, B) = \frac{1}{10} \sum_{\substack{c_1 + c_2 + c_3 = 3 \\ c_1, c_2, c_3 \ge 0}} \mathrm{Tr}\big(A^{c_1} B A^{c_2} B A^{c_3} B\big).$$

#### 3.2 $P$-Basis Substitution
By unitary invariance of the trace, we may assume without loss of generality that $A$ is diagonal:
$$A = \mathrm{diag}(a_1, \dots, a_d), \qquad a_i > 0.$$
Define the Hermitian positive definite matrix
$$P \;:=\; A^{1/2} B A^{1/2} \;\succ\; 0,$$
so that $B = A^{-1/2} P A^{-1/2}$ and $\mathrm{Tr}((AB)^3) = \mathrm{Tr}(P^3) = \sum_{i,j,k=1}^d P_{ij} P_{jk} P_{ki}$. For each composition $(c_1, c_2, c_3)$, cyclic invariance of the trace gives
$$\mathrm{Tr}\big(A^{c_1} B A^{c_2} B A^{c_3} B\big) = \mathrm{Tr}\big(A^{c_1 - 1} P A^{c_2 - 1} P A^{c_3 - 1} P\big) = \sum_{i,j,k=1}^d a_i^{c_1 - 1} a_j^{c_2 - 1} a_k^{c_3 - 1} P_{ij} P_{jk} P_{ki}.$$
Summing over all $10$ compositions yields
$$10\Big(p_{3,3}(A, B) - \mathrm{Tr}\big((AB)^3\big)\Big) = \sum_{i,j,k=1}^d K_{3,3}(a_i, a_j, a_k)\, P_{ij} P_{jk} P_{ki},$$
where $K_{3,3}$ is the symmetric rational kernel
$$K_{3,3}(x, y, z) \;:=\; \frac{h_3(x, y, z)}{xyz} - 10, \qquad h_3(x, y, z) := \sum_{\substack{c_1+c_2+c_3=3 \\ c_1,c_2,c_3 \ge 0}} x^{c_1} y^{c_2} z^{c_3}.$$

---

### 4. Step 3: Explicit PSD Kernel Decomposition and Schur Product Closure

For positive real variables $x, y, z > 0$, define the kernel
$$G(x, y; z) \;:=\; \frac{8}{z(x + y)} \cdot \frac{x(x - z)}{x + z} \cdot \frac{y(y - z)}{y + z} \;+\; \frac{(x - z)(3x + z)}{x(x + z)} \cdot \frac{(y - z)(3y + z)}{y(y + z)}.$$

#### 4.1 Exact Cyclic Identity
By direct rational simplification (see `verify_3_3_identity.py` for a 1-second exact SymPy verification), $G$ satisfies the exact identity
$$G(x, y; z) + G(y, z; x) + G(z, x; y) \;\equiv\; K_{3,3}(x, y, z) \qquad \forall\, x, y, z > 0.$$
*(Intuition: starting from the elementary cyclic decomposition $\sum_{\mathrm{cyc}} \frac{(x-z)(y-z)(2x+2y+z)}{xyz} = K_{3,3}(x,y,z)$ and subtracting the symmetric zero-sum term $\frac{(x-z)(y-z)(x-y)^2}{xyz} \cdot \frac{2(xy+yz+zx)}{(x+y)(y+z)(z+x)}$—whose cyclic sum vanishes identically because $(x-y)+(y-z)+(z-x)=0$—yields $G(x,y;z)$ directly.)*

#### 4.2 Positive Semidefiniteness for Arbitrary Dimension $d$
Fix any index $k \in \{1, \dots, d\}$ and let $z = a_k > 0$. Define the $d \times d$ real symmetric matrix $G^{(k)}$ by $G^{(k)}_{ij} := G(a_i, a_j; a_k)$. Then $G^{(k)}$ is the sum of two positive semidefinite matrices:
1. **Scaled Cauchy matrix:** The Cauchy matrix $C_{ij} := \frac{1}{a_i + a_j}$ admits the integral representation
   $$C_{ij} = \int_0^\infty e^{-t a_i} e^{-t a_j}\, dt,$$
   so for any $w \in \mathbb{C}^d$, $w^* C w = \int_0^\infty \left|\sum_{i=1}^d w_i e^{-t a_i}\right|^2 dt \ge 0$, proving $C \succeq 0$. Letting $D_u := \mathrm{diag}\!\left(\frac{a_1(a_1 - a_k)}{a_1 + a_k}, \dots, \frac{a_d(a_d - a_k)}{a_d + a_k}\right)$, the congruence $\frac{8}{a_k} D_u C D_u \succeq 0$.
2. **Rank-1 outer product:** Letting $q \in \mathbb{R}^d$ have entries $q_i := \frac{(a_i - a_k)(3 a_i + a_k)}{a_i(a_i + a_k)}$, we have $q q^T \succeq 0$.

Therefore, $G^{(k)} = \frac{8}{a_k} D_u C D_u + q q^T \succeq 0$ for every $k \in \{1, \dots, d\}$.

#### 4.3 Schur Product Closure
Substituting $K_{3,3}(a_i, a_j, a_k) = G^{(k)}_{ij} + G^{(i)}_{jk} + G^{(j)}_{ki}$ into the triple sum and relabeling the dummy indices $(i, j, k)$ cyclically, all three sums are identical:
$$\sum_{i,j,k=1}^d K_{3,3}(a_i, a_j, a_k)\, P_{ij} P_{jk} P_{ki} = 3 \sum_{k=1}^d \sum_{i,j=1}^d P_{ki}\, G^{(k)}_{ij} P_{ij}\, P_{jk}.$$
Since $P$ is Hermitian, $P_{ki} = \overline{P_{ik}}$. Letting $v_k \in \mathbb{C}^d$ denote the $k$-th column of $P$ (so $(v_k)_i = P_{ik}$), we obtain
$$10\Big(p_{3,3}(A, B) - \mathrm{Tr}\big((AB)^3\big)\Big) = 3 \sum_{k=1}^d v_k^* \big(G^{(k)} \circ P\big) v_k,$$
where $G^{(k)} \circ P$ is the Hadamard (entrywise) product. By the **Schur product theorem**, $G^{(k)} \succeq 0$ and $P \succ 0$ imply $G^{(k)} \circ P \succeq 0$. Consequently, every summand is non-negative, and
$$p_{3,3}(A, B) \;\ge\; \mathrm{Tr}\big((AB)^3\big) \;\ge\; \mathrm{Tr}\big(e^{3\alpha + 3\beta}\big). \qquad \blacksquare$$

---

### 5. Independent Symbolic Verification

To verify the algebraic cyclic identity in Section 4.1 with zero floating-point approximation, run:
```bash
python verify_3_3_identity.py
```

---
---

## 中文完整证明

### 1. 问题设定与主定理

设 $d \ge 1$ 为任意正整数，$\alpha, \beta \in \mathbb{M}_d(\mathbb{C})$ 为 $d \times d$ 阶厄米矩阵，令正定矩阵 $A := e^\alpha \succ 0$，$B := e^\beta \succ 0$。

记 $\mathcal{W}_{3,3}$ 为所有包含 $3$ 个 $A$ 与 $3$ 个 $B$ 的 $\binom{6}{3} = 20$ 个非交换词构成的集合，定义归一化迹多项式：
$$p_{3,3}(A, B) \;:=\; \frac{1}{20} \sum_{W \in \mathcal{W}_{3,3}} \mathrm{Tr}(W).$$

**定理 1.** *对任意维度 $d \ge 1$ 及任意厄米矩阵 $\alpha, \beta \in \mathbb{M}_d(\mathbb{C})$（其中 $A = e^\alpha, B = e^\beta$），均有*
$$\mathrm{Tr}\big(e^{3\alpha + 3\beta}\big) \;\le\; \mathrm{Tr}\big((AB)^3\big) \;\le\; p_{3,3}(A, B).$$

---

### 2. 第一步：归约至强代数迹不等式

第一重不等式直接由 Araki–Lieb–Thirring (ALT) 不等式与 Lie–Trotter 乘积公式推出。回顾 ALT 不等式：对任意半正定矩阵 $X, Y \succeq 0$、任意实数 $r > 0$ 及 $m \ge 1$，有
$$\mathrm{Tr}\!\left(\big(Y^{1/2} X Y^{1/2}\big)^{mr}\right) \;\le\; \mathrm{Tr}\!\left(\big(Y^{m/2} X^m Y^{m/2}\big)^r\right).$$
取 $X = e^{\alpha/m}$、$Y = e^{\beta/m}$、$r = 3$，对任意正整数 $m \ge 1$ 得
$$\mathrm{Tr}\!\left(\big(e^{\beta/(2m)} e^{\alpha/m} e^{\beta/(2m)}\big)^{3m}\right) \;\le\; \mathrm{Tr}\!\left(\big(e^{\beta/2} e^\alpha e^{\beta/2}\big)^3\right) = \mathrm{Tr}\big((AB)^3\big).$$
令 $m \to \infty$ 并利用 Lie–Trotter 乘积公式 $\lim_{m \to \infty} (e^{\beta/(2m)} e^{\alpha/m} e^{\beta/(2m)})^m = e^{\alpha + \beta}$，即得
$$\mathrm{Tr}\big(e^{3\alpha + 3\beta}\big) \;\le\; \mathrm{Tr}\big((AB)^3\big).$$

因此，只需对任意正定矩阵 $A, B \succ 0$ 证明纯代数下界 $\mathrm{Tr}((AB)^3) \le p_{3,3}(A, B)$。

---

### 3. 第二步：循环轨道分组与 $P$-基底降维

#### 3.1 从 20 个词化为 10 个组合
$\mathcal{W}_{3,3}$ 中的每个词长均为 $6$，含 $3$ 个 $A$ 与 $3$ 个 $B$。利用迹的循环不变性 $\mathrm{Tr}(XY) = \mathrm{Tr}(YX)$ 将这 $20$ 个词按循环移位分组，每条轨道中以 $B$ 结尾的词恰好占 $\frac{3}{6} = \frac{1}{2}$：
* $A^3 B^3$：轨道大小 $6$，其中 $3$ 个以 $B$ 结尾；
* $A^2 B A B^2$：轨道大小 $6$，其中 $3$ 个以 $B$ 结尾；
* $A^2 B^2 A B$：轨道大小 $6$，其中 $3$ 个以 $B$ 结尾；
* $(AB)^3$：轨道大小 $2$，其中 $1$ 个以 $B$ 结尾。

这 $10$ 个以 $B$ 结尾的词与非负整数组合 $c_1 + c_2 + c_3 = 3$ 通过 $W = A^{c_1} B A^{c_2} B A^{c_3} B$ 一一对应，故
$$p_{3,3}(A, B) = \frac{1}{10} \sum_{\substack{c_1 + c_2 + c_3 = 3 \\ c_1, c_2, c_3 \ge 0}} \mathrm{Tr}\big(A^{c_1} B A^{c_2} B A^{c_3} B\big).$$

#### 3.2 $P$-基底换元
由迹的酉不变性，不妨设 $A$ 已对角化：
$$A = \mathrm{diag}(a_1, \dots, a_d), \qquad a_i > 0.$$
定义厄米正定矩阵
$$P \;:=\; A^{1/2} B A^{1/2} \;\succ\; 0,$$
则 $B = A^{-1/2} P A^{-1/2}$，且 $\mathrm{Tr}((AB)^3) = \mathrm{Tr}(P^3) = \sum_{i,j,k=1}^d P_{ij} P_{jk} P_{ki}$。对每个组合 $(c_1, c_2, c_3)$，由迹的循环不变性：
$$\mathrm{Tr}\big(A^{c_1} B A^{c_2} B A^{c_3} B\big) = \mathrm{Tr}\big(A^{c_1 - 1} P A^{c_2 - 1} P A^{c_3 - 1} P\big) = \sum_{i,j,k=1}^d a_i^{c_1 - 1} a_j^{c_2 - 1} a_k^{c_3 - 1} P_{ij} P_{jk} P_{ki}.$$
对全部 $10$ 个组合求和，得
$$10\Big(p_{3,3}(A, B) - \mathrm{Tr}\big((AB)^3\big)\Big) = \sum_{i,j,k=1}^d K_{3,3}(a_i, a_j, a_k)\, P_{ij} P_{jk} P_{ki},$$
其中对称有理核函数定义为
$$K_{3,3}(x, y, z) \;:=\; \frac{h_3(x, y, z)}{xyz} - 10, \qquad h_3(x, y, z) := \sum_{\substack{c_1+c_2+c_3=3 \\ c_1,c_2,c_3 \ge 0}} x^{c_1} y^{c_2} z^{c_3}.$$

---

### 4. 第三步：显式半正定核分解与 Schur 积定理收尾

对任意正实数 $x, y, z > 0$，构造显式核函数：
$$G(x, y; z) \;:=\; \frac{8}{z(x + y)} \cdot \frac{x(x - z)}{x + z} \cdot \frac{y(y - z)}{y + z} \;+\; \frac{(x - z)(3x + z)}{x(x + z)} \cdot \frac{(y - z)(3y + z)}{y(y + z)}.$$

#### 4.1 精确循环恒等式
直接通分展开（亦可通过 `verify_3_3_identity.py` 在 1 秒内完成零误差 SymPy 符号验算），即得精确恒等式：
$$G(x, y; z) + G(y, z; x) + G(z, x; y) \;\equiv\; K_{3,3}(x, y, z), \qquad \forall\, x, y, z > 0.$$
*（构造动机：从基础循环分解 $\sum_{\mathrm{cyc}} \frac{(x-z)(y-z)(2x+2y+z)}{xyz} = K_{3,3}(x,y,z)$ 出发，减去对称零和项 $\frac{(x-z)(y-z)(x-y)^2}{xyz} \cdot \frac{2(xy+yz+zx)}{(x+y)(y+z)(z+x)}$——由于 $(x-y)+(y-z)+(z-x)=0$，该项的循环和恒为零——整理即得 $G(x,y;z)$。）*

#### 4.2 任意维度 $d$ 下的半正定性
固定任意指标 $k \in \{1, \dots, d\}$，记 $z = a_k > 0$，定义 $d \times d$ 实对称矩阵 $G^{(k)}_{ij} := G(a_i, a_j; a_k)$。则 $G^{(k)}$ 可分解为两个半正定矩阵之和：
1. **缩放 Cauchy 矩阵：** Cauchy 矩阵 $C_{ij} := \frac{1}{a_i + a_j}$ 具有积分表示
   $$C_{ij} = \int_0^\infty e^{-t a_i} e^{-t a_j}\, dt,$$
   故对任意 $w \in \mathbb{C}^d$ 有 $w^* C w = \int_0^\infty \left|\sum_{i=1}^d w_i e^{-t a_i}\right|^2 dt \ge 0$，即 $C \succeq 0$。令对角矩阵 $D_u := \mathrm{diag}\!\left(\frac{a_1(a_1 - a_k)}{a_1 + a_k}, \dots, \frac{a_d(a_d - a_k)}{a_d + a_k}\right)$，合同变换保持半正定性，故 $\frac{8}{a_k} D_u C D_u \succeq 0$。
2. **秩-1 外积：** 令向量 $q \in \mathbb{R}^d$ 的分量为 $q_i := \frac{(a_i - a_k)(3 a_i + a_k)}{a_i(a_i + a_k)}$，则 $q q^T \succeq 0$。

从而对每个 $k \in \{1, \dots, d\}$，均有 $G^{(k)} = \frac{8}{a_k} D_u C D_u + q q^T \succeq 0$。

#### 4.3 Schur 积定理收尾
将 $K_{3,3}(a_i, a_j, a_k) = G^{(k)}_{ij} + G^{(i)}_{jk} + G^{(j)}_{ki}$ 代入三重求和，对哑指标 $(i, j, k)$ 做循环轮换，可见三个求和项完全相等：
$$\sum_{i,j,k=1}^d K_{3,3}(a_i, a_j, a_k)\, P_{ij} P_{jk} P_{ki} = 3 \sum_{k=1}^d \sum_{i,j=1}^d P_{ki}\, G^{(k)}_{ij} P_{ij}\, P_{jk}.$$
由 $P$ 的厄米性知 $P_{ki} = \overline{P_{ik}}$。记 $v_k \in \mathbb{C}^d$ 为 $P$ 的第 $k$ 列（即 $(v_k)_i = P_{ik}$），于是
$$10\Big(p_{3,3}(A, B) - \mathrm{Tr}\big((AB)^3\big)\Big) = 3 \sum_{k=1}^d v_k^* \big(G^{(k)} \circ P\big) v_k,$$
其中 $G^{(k)} \circ P$ 表示 Hadamard（逐元素）积。由 **Schur 积定理**，$G^{(k)} \succeq 0$ 且 $P \succ 0$ 推出 $G^{(k)} \circ P \succeq 0$，故每一项均非负，从而
$$p_{3,3}(A, B) \;\ge\; \mathrm{Tr}\big((AB)^3\big) \;\ge\; \mathrm{Tr}\big(e^{3\alpha + 3\beta}\big). \qquad \blacksquare$$