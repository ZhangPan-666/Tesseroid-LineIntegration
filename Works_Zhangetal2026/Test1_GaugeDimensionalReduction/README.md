# 验证 1 · 规范线积分降维

比较同一球棱柱的势及一至三阶 Cartesian 导数，共 20 个分量。观测方向为 10.7°N、22.55°E，观测半径分别比源体外径大 1 km 和 400 km。此处调用单体 TLI 接口。

`test1.py` 集中管理三个高精度解、生产内核对照及图 2。高精度解共享几何和 Gauss–Legendre 节点，分别保留独立的核计算。

| 路线 | 计算方法 |
| --- | --- |
| 1D | 对一维规范线积分作三阶 Cartesian Taylor 微分 |
| 2D | 沿径向使用解析矩，数值计算角向积分 |
| 3D | 直接对 Newton 核作三维数值求积 |

1 km 算例中，2D 与 3D 路线从完整球壳结果扣除周围四个源域的贡献，采用角向 asinh 映射。两条路线的内层运算均使用与节点精度相同的 MPFR。每条路线使用 28、40、52 位十进制工作精度，分别检查连续两次节点加密和两次精度提升后的变化。

## 复现

在当前目录安装 `requirements.txt` 中的依赖。第二条命令需要已配置 Intel oneAPI x64 和 Visual Studio C++ 环境。

```powershell
python -B test1.py --self-test
python -B test1.py --production
python -B test1.py
python -B test1.py --plot-only
```

- `--production` 用当前 `C++Codes` 中的头文件编译内置 C++ 驱动，调用 `Tesseroid::estimate_all_degrees`，保存 40 个值、编译信息及源码快照。
- 默认计算 18 个高精度任务，最多 15 个单线程进程并行。逐阶保存断点，相同设置和源码可直接续算。
- `--plot-only` 读取两个高度的结果，更新对照表、误差统计和图 2 的 PNG、SVG。

新运行默认写入 `reproduction/`，可用 `--output` 统一指定其他输出目录。改变工作精度、节点序列或源码时请另选目录。公开仓库保留[路线间最大差值](results/maximum_differences.csv)、[收敛与计时记录](results/timings_and_convergence.csv)和[生产内核逐项对照](results/double_tli/comparison.csv)。图件由脚本生成。
