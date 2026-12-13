# Laplace–Poisson 验证（论文测试 9–11）

使用项目 `C++Codes/_TLI_estimate.h` 中的 `Tesseroid::estimate_all_degrees` 计算每个点的全部 20 个分量。单个 tesseroid 的经度范围为 110°–130°，纬度范围为 30°–50°，半径范围为 6341.2–6371.2 km。原始输入中两项积分容差均为 \(10^{-16}\)，归一化密度参数 \(G\rho=1\)。三个高度各有 160,801 个点。观测网格与四个侧面至少间隔 0.05°，其中 −15 km 有 40,000 个点位于源体内部。

## 2026-12-09 本机复算

| 相对高度 | 区域 | 计算用时（秒） | 二阶迹最大残差（s⁻²） | 三阶 x／y／z 迹最大残差（km⁻¹ s⁻²） |
| ---: | --- | ---: | ---: | --- |
| +1 km | 上方 | 76.504 | 4.441e-16 | 1.041e-17 / 1.388e-17 / 1.110e-16 |
| -31 km | 下方 | 78.324 | 4.441e-16 | 8.674e-18 / 1.388e-17 / 1.110e-16 |
| -15 km | 源体径向范围内 | 84.649 | 1.776e-15 | 2.776e-17 / 5.551e-17 / 4.337e-19 |

三个高度共 482,403 个观测点，每点 20 个分量全部收敛。计算共用 239.477 秒，每个高度使用 15 个 OpenMP 线程。

二阶迹以源体内部 \(-4\pi G\rho\)、外部 \(0\) 为基准。三个三阶迹以 \(0\) 为基准。四种残差在三个高度均无超过 \(10^{-8}\) 的点。[统计表](trace_statistics.csv)给出每个高度及恒等式的 RMS、中位数、P99、最大值、精确零计数及最大值位置。绘图程序生成三张 PNG 图件，共用 \([-19,-14]\) 的对数残差色标，\(10^{-19}\) 以下的值及精确零放在色标下端，第三阶量按 `km⁻¹ s⁻²` 标注。

## 复现

公开仓库保留统计表和源程序。运行前按[数据清单](../../docs/DATA_MANIFEST.csv)准备三个 `TFG_*km.ForPar` 输入文件，放入本目录。仅重绘时还需要相应的三个 `ResultsPan_*km.dat` 文件。

```powershell
.\RunTraceValidation.ps1 -OutDir (Join-Path $env:TEMP ('TLI-trace-' + [guid]::NewGuid()))
```

脚本直接调用 Intel oneAPI 编译当前 C++ 源码，按顺序计算三个高度，随后调用 MATLAB 生成统计表和图件。运行时通过 `-OutDir` 指定新输出目录，通过 `-MatlabExe` 指定 MATLAB 可执行文件，通过环境变量 `TLI_ONEAPI_ROOT` 指定 oneAPI 安装目录。

MATLAB 中运行 `AnalyzeLaplaceError` 可从已有数据重建统计表和图件。运行 `AnalyzeLaplaceError(ComparePan="default")` 可对照同级 Tesseroid 项目中的 Pan 存档，仅返回逐项最大值和 P99 对比表。也可以用 `AnalyzeLaplaceError(ComparePan=folder)` 指定参考目录。
