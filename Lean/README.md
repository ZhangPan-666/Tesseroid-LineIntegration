# TLI 的 Lean 4 证明

`potential` 从正号牛顿势的球坐标体积分出发。采用地心纬度，半径变量为 $a$，角域测度为 $d\varphi\,d\lambda$，体积因子为 $a^2\cos\varphi$。`k` 表示 $G\rho$。

主结果为

$$
V=\frac{G\rho}{2}\left(C_0+I_\varphi+I_\lambda\right).
$$

证明先解析积分径向变量，再对经纬度矩形应用散度定理。纬线与经线分别按上界减下界配对，纬线的通量含 $\cos\varphi$ 因子。

| 证明文件 | 已验证内容 |
| --- | --- |
| [`Geometry.lean`](TLI/Geometry.lean) | 球面方向、笛卡尔距离、两个切向投影及角域散度恒等式。 |
| [`Radial.lean`](TLI/Radial.lean) | 球面径向通量原函数与分段平均值 $m_a$。 |
| [`Gauge.lean`](TLI/Gauge.lean) | 修正系数 $\mathcal Q_a$ 的三个分支与加权原函数一致，并满足 $\partial_c[(1-c^2)\mathcal Q_a]=a^2(f_a-m_a)$。 |
| [`Primitive.lean`](TLI/Primitive.lean) | 径向积分、稳定的对数端点比值及合并核 $\mathcal W=\mathcal Q_{r_2}-\mathcal Q_{r_1}-\mathcal H$ 的通量平衡。 |
| [`Reduction.lean`](TLI/Reduction.lean) | `potential_eq_linePotential` 证明观测点与闭源体分离时的降维公式，也覆盖分离的共线射线和角向分离的等半径点。 |
| [`Interior.lean`](TLI/Interior.lean) | `potential_eq_linePotential_interior` 证明源半径区间严格内部且观测方向非极轴时的势公式。证明处理 $\log(1-c)$ 的可积性及切向通量的连续延拓。 |
| [`Derivatives.lean`](TLI/Derivatives.lean) | `potential_component_formula` 证明势及一至三阶的 $1+3+6+10$ 个笛卡尔分量均使用相同的两个固定积分区间。明示假设是显式项与边界核在局部邻域内三阶连续可微。以固定的北、东、径向外向向量作为 `basis` 即为项目约定。 |
| [`Mapping.lean`](TLI/Mapping.lean) | 证明近场 $u=u_0+s\sinh t$ 的精确积分替换，雅可比为 $s\cosh t$。 |

高阶导数的结论适用于上述光滑域。材料面的一侧导数、等半径分支处导数的组合极限，以及 Gauss–Legendre 求积的截断和浮点舍入误差，需要各自的进一步定理。

## 检查

使用 `lean-toolchain` 指定的 Lean 4.19.0，以及 `lakefile.toml` 固定的 mathlib 修订。安装 Elan 后，在本目录运行以下命令。

```powershell
lake update
lake exe cache get
lake build
```

入口为 [`TLI.lean`](TLI.lean)。在 Lean 中可用 `#print axioms TLI.potential_eq_linePotential`、`#print axioms TLI.potential_eq_linePotential_interior` 和 `#print axioms TLI.potential_component_formula` 检查证明依赖。三个主定理仅使用 Lean 常规的 `propext`、`Classical.choice` 和 `Quot.sound`。

降维部分使用 mathlib 的实区间微积分基本定理和矩形散度定理。[微积分基本定理](https://leanprover-community.github.io/mathlib4_docs/Mathlib/MeasureTheory/Integral/IntervalIntegral/FundThmCalculus.html) · [矩形散度定理](https://leanprover-community.github.io/mathlib4_docs/Mathlib/MeasureTheory/Integral/DivergenceTheorem.html)
