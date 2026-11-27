# Proofs of Lower Bounds for Open Quantum Problem #40
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24580292.svg)](https://doi.org/10.5281/zenodo.24580292)
> [**English**](#overview) | [**中文说明**](#中文说明)

This repository contains rigorous mathematical proofs and self-contained exact symbolic verification scripts resolving the two minimal open cases of the lower bound conjecture in **Open Quantum Problem #40 (OQP #40)**:

1. **Arbitrary dimension $d \ge 1$ for $(n,m) = (3,3)$** (resolving and generalizing the minimal open case $d=4, (3,3)$) via a self-contained, purely analytic 3-step proof using an explicit Cauchy + rank-1 PSD kernel and the Schur product theorem. See [`proof_3_3_all_d/PROOF.md`](proof_3_3_all_d/PROOF.md) for the complete write-up.
2. **Dimension $d = 3$ for all $n+m = 8$** (resolving the minimal open case $d=3, (4,4)$, as well as $(5,3)$ and $(3,5)$) via $P$-basis reduction, AM-GM elimination, rational square-root lower bounds, and exact zero-negative-coefficient $\mathbb{Z}[s,t]$ polynomial certificates verified directly from the raw kernel definitions.

---

## Overview

For Hermitian matrices $\alpha, \beta \in \mathbb{M}_d(\mathbb{C})$ and positive definite matrices $A = e^\alpha, B = e^\beta \succ 0$, let $p_{n,m}(A, B)$ denote the normalized sum of traces of all $\binom{n+m}{n}$ words containing $n$ copies of $A$ and $m$ copies of $B$. The lower bound of OQP #40 asks whether

$$\mathrm{Tr}\big(e^{n\alpha + m\beta}\big) \;\le\; p_{n,m}(A, B).$$

By establishing strong algebraic trace lower bounds and combining them with the Araki–Lieb–Thirring and Lie–Trotter inequalities, we prove the following two main theorems.

### Main Theorems

#### Theorem 1 (Arbitrary Dimension $d \ge 1$, $(n,m)=(3,3)$)

For any dimension $d \ge 1$ and any positive definite matrices $A, B \in \mathbb{M}_d(\mathbb{C})$ ($A = e^\alpha, B = e^\beta$),

$$\mathrm{Tr}\big(e^{3\alpha + 3\beta}\big) \;\le\; \mathrm{Tr}\big((AB)^3\big) \;\le\; p_{3,3}(A, B).$$

**Proof Highlight (3 Steps — full proof in [`proof_3_3_all_d/PROOF.md`](proof_3_3_all_d/PROOF.md)):**
Diagonalize $A = \mathrm{diag}(a_1, \dots, a_d)$ ($a_i > 0$) and set $P = A^{1/2} B A^{1/2} \succ 0$. Then

$$10\Big(p_{3,3}(A, B) - \mathrm{Tr}\big((AB)^3\big)\Big) = \sum_{i,j,k=1}^d K_{3,3}(a_i, a_j, a_k)\, P_{ij} P_{jk} P_{ki},$$

where $K_{3,3}(x,y,z) := \dfrac{h_3(x,y,z)}{xyz} - 10$ and $h_3$ is the complete homogeneous symmetric polynomial of degree $3$.

1. **Explicit PSD Kernel:** Define
   $$G(x, y; z) \;:=\; \frac{8}{z(x+y)} \cdot \frac{x(x-z)}{x+z} \cdot \frac{y(y-z)}{y+z} \;+\; \frac{(x-z)(3x+z)}{x(x+z)} \cdot \frac{(y-z)(3y+z)}{y(y+z)}.$$
2. **Exact Cyclic Identity:** Direct algebraic expansion (independently verified in SymPy) yields
   $$G(x,y;z) + G(y,z;x) + G(z,x;y) \;\equiv\; K_{3,3}(x,y,z).$$
3. **Schur Product Closure:** For any fixed $z = a_k > 0$, the matrix $G^{(k)}_{ij} := G(a_i, a_j; a_k)$ is positive semidefinite as the sum of a diagonally scaled Cauchy kernel $\dfrac{1}{a_i + a_j} = \int_0^\infty e^{-t a_i} e^{-t a_j}\,dt \succeq 0$ and a rank-1 outer product. Letting $v_k$ denote the $k$-th column of $P$, the Schur product theorem ($G^{(k)} \circ P \succeq 0$) gives
   $$10\Big(p_{3,3}(A, B) - \mathrm{Tr}\big((AB)^3\big)\Big) = 3 \sum_{k=1}^d v_k^* \big(G^{(k)} \circ P\big) v_k \;\ge\; 0. \qquad \blacksquare$$

#### Theorem 2 (Dimension $d = 3$, All $n+m = 8$)

For $d = 3$ and all positive definite $A, B \in \mathbb{M}_3(\mathbb{C})$, the OQP #40 lower bound holds for every partition with $n+m = 8$, including the minimal open case $(4,4)$ as well as $(5,3)$ and $(3,5)$.

* **$(4,4)$ Verification (`verify_d3_4_4.py`):** Verifies directly from $K_{4,4}$ all tangent discriminants, rational square-root lower-bound identities ($D_1, D_2$), and the 4 zero-negative-coefficient $\mathbb{Z}[s,t]$ certificates ($I_3, I_{4a}, I_{4b}, I_5$) in $\sim 2\text{ s}$.
* **$(5,3)$ / $(3,5)$ Verification (`verify_d3_5_3.py`):** Verifies directly from $K_{5,3}$ all homogeneity checks, rational square-root cross-multiplication identities ($D_A, D_B, D_C$), strict denominator positivity on the punctured quadrant, and the final zero-negative-coefficient $\mathbb{Z}[s,t]$ certificate polynomial (degree $138$, $4724$ terms) in $\sim 7\text{ s}$.
* **Zero External Files & Zero Floating-Point Error:** Both scripts construct and verify every certificate from scratch in exact $\mathbb{Z}[s,t]$ arithmetic.

---

## Repository Structure

```text
oqp40-lower-bound-proofs/
├── README.md                          # Project overview (English & Chinese)
├── requirements.txt                   # Minimal dependencies (sympy>=1.12)
├── proof_3_3_all_d/
│   ├── PROOF.md                       # Complete self-contained proof of Theorem 1 (EN & ZH)
│   └── verify_3_3_identity.py         # 1-second exact SymPy verification for Theorem 1
└── proof_d3_nm8/
    ├── verify_d3_4_4.py               # End-to-end exact symbolic verification for d=3, (4,4)
    └── verify_d3_5_3.py               # End-to-end exact symbolic verification for d=3, (5,3) & (3,5)
```

---

## Quick Start & Verification

### 1. Environment Setup

Only Python 3.9+ and `sympy` are required for exact symbolic verification:

```bash
git clone https://github.com/oolyb/oqp40-lower-bound-proofs.git
cd oqp40-lower-bound-proofs
pip install -r requirements.txt
```

### 2. Verify Theorem 1 (Arbitrary Dimension $(3,3)$)

```bash
python proof_3_3_all_d/verify_3_3_identity.py
```

Expected output:

```text
[PASS] Exact symbolic identity G(x,y;z) + G(y,z;x) + G(z,x;y) === K_{3,3}(x,y,z) verified!
```

### 3. Verify Theorem 2 ($d=3,\; n+m=8$)

```bash
python proof_d3_nm8/verify_d3_4_4.py
python proof_d3_nm8/verify_d3_5_3.py
```

Expected output: all stages report `[PASS]` and finish with `[ALL PASSED]` (zero negative coefficients, zero floating-point approximations).

---

## Roadmap

- [x] Exact symbolic proof of $d=3,\; n+m=8$ (covering $(4,4)$, $(5,3)$, and $(3,5)$)
- [x] Pure analytic proof of $(3,3)$ for arbitrary dimension $d \ge 1$
- [ ] Generalization of the Cauchy + rank-1 Schur kernel framework to arbitrary-dimension $(n,3)$
- [ ] LaTeX preprint for arXiv submission
- [ ] Lean 4 formalization (`lake build` zero-trust verification)

---

## Citation

If you use these proofs or verification scripts in your research, please cite this repository:

```bibtex
@misc{oqp40_lower_bounds_2026,
  author       = {liyanbo},
  title        = {Proofs of Lower Bounds for Open Quantum Problem \#40: Arbitrary-Dimension (3,3) and d=3, n+m=8},
  year         = {2026},
  howpublished = {\url{https://github.com/oolyb/oqp40-lower-bound-proofs}},
  note         = {GitHub repository}
}
```

## License

* Verification scripts and source code are licensed under the **MIT License**.
* Proof text and documentation are licensed under **CC-BY-4.0**.

---

## 中文说明

本仓库包含针对 **Open Quantum Problem #40 (OQP #40)** 下界猜想两大最小未解特例的完整数学证明与自包含精确符号验证脚本：

1. **任意维度 $d \ge 1$ 的 $(n,m)=(3,3)$ 纯解析证明**（涵盖并推广了最小未解特例 $d=4, (3,3)$）：
   构造由缩放 Cauchy 核与秩-1 半正定核组成的显式核 $G(x,y;z)$，满足精确循环恒等式 $G(x,y;z)+G(y,z;x)+G(z,x;y) \equiv K_{3,3}(x,y,z)$，结合 Schur 积定理在 3 步内完成任意维度的强代数下界证明 $p_{3,3}(A,B) \ge \mathrm{Tr}((AB)^3)$。完整推导见 [`proof_3_3_all_d/PROOF.md`](proof_3_3_all_d/PROOF.md)。

2. **维度 $d = 3$ 下全部 $n+m = 8$ 的端到端全符号闭环证明**（涵盖最小未解特例 $(4,4)$ 以及 $(5,3)/(3,5)$）：
   脚本直接从原始对称核函数定义出发，现场构造并严格验证全部切线判别式、有理开方下界恒等式、分母严格正性以及零负系数的 $\mathbb{Z}[s,t]$ 证书多项式，无需任何外部证书文件。

### 一键复现

安装 `sympy` 后，在仓库根目录直接运行：

```bash
python proof_3_3_all_d/verify_3_3_identity.py
python proof_d3_nm8/verify_d3_4_4.py
python proof_d3_nm8/verify_d3_5_3.py
```

全部验证均为纯精确符号运算，不依赖任何浮点近似，总计不到 10 秒即可全部通过。
## Acknowledgments / 致谢与声明

This work—including the algebraic reductions, the explicit Cauchy + rank-1 Schur kernel construction, and the exact symbolic verification scripts—was developed with the assistance of **Gemini** (Google AI). All mathematical claims are backed by self-contained proofs and exact zero-floating-point symbolic verifications that can be independently reproduced using the scripts in this repository.

本仓库中的证明工作（包括代数归约、显式 Cauchy + 秩-1 Schur 核构造以及精确符号验证脚本）由 **Gemini** 辅助完成。所有数学结论均附有自包含的解析证明或零浮点误差的精确符号验证脚本，均可独立复现与核验。
