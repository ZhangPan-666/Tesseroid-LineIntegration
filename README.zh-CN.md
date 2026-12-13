# 球棱柱线积分正演（TLI）

本项目提供球棱柱重力场和磁场正演的 C++17 与 MATLAB 实现。[`main` 分支](https://github.com/ZhangPan-666/Tesseroid-LineIntegration/tree/main) 保留当前源码，报告计算结果时请记录所用的提交哈希。

[English](README.md) · [构建与运行](docs/BUILD.md) · [接口和单位](docs/API.md) · [数学方法](docs/METHOD.md) · [论文实验](Works_Zhangetal2026/README.md)

## 选择计算方法

- **[TLI](C++Codes/)** 将均匀球棱柱的体积分化为显式球面项和两对一维边界积分。近场批量求值时，各目标分量共享变换后的求积节点。重力全量输出包括势和一至三阶笛卡尔导数共 20 项，磁场全量输出共 10 项。
- **[TLI-MMSI](TLI_MMSI/README.md)** 用于网格质量壳与磁化壳。在满足批量计算条件的测区，近区采用加权一维 TLI，过渡带共享径向矩，远区采用局部正则实心球谐展开。构造远区系数仍需对源求积。均匀球壳使用常值模型特例。可单独计算重力 `Vz`、磁场三分量矢量或磁场单轴分量。

TLI 的降维恒等式在实数运算下精确成立。实际计算还受到数值求积、壳模型插值和有限阶展开等因素的影响。仅凭求积容差无法给出壳模型的总误差上界。

## 快速运行

在仓库根目录使用 CMake 3.18 或以上版本和 C++17 编译器运行以下命令。默认构建与六项 CTest 检查无需外部模型、MPI、OpenMP 或 MATLAB。

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 2
cd build
ctest -C Release --output-on-failure
cd ..
```

运行 `build/tli_example`，Visual Studio 下运行 `build/Release/tli_example.exe`。[示例程序](examples/gravity.cpp) 逐项输出计算值、误差估计及收敛标志。单体和壳模型分别使用 CMake 目标 `Tesseroid::tli` 和 `Tesseroid::mmsi`，两套头文件请在独立程序中使用。

## MATLAB 与单位

[MATLAB 接口](Functions/) 调用单体 TLI。随附的构建脚本使用 Windows 下的 Intel oneAPI 与 Visual Studio。在 MATLAB 中切换至仓库根目录，按下例单独计算径向导数。

```matlab
addpath('Functions')
build_Tesseroid_LineIntegration_mex
model = [34.8 35.2 119.7 120.3 6341.2 6371.2 2670];
point = [35.11 120.08 6771.2];
Vz = Tesseroid_GravityEstimate(model, point, 1e-12, 1e-9, 'Vz');
```

本例角度用度，半径用千米，重力计算采用 `G = 1`。C++ 的 `estimate_all` 使用弧度，重力常数默认为 SI 值。局部 x、y、z 轴依次指北、东和径向向外。比较结果前请核对[分量顺序与单位换算](docs/API.md)。带 `P` 后缀的包装函数在 MEX 内使用 OpenMP。

## 论文与实验

相关论文为 Pan Zhang 和 Jinsong Du 的 *An exact line-integral formulation for evaluating tesseroid potentials and their derivatives through third order*。

- [ESM 1](supplementary/ESM_1.pdf) 提供验证图件和统计汇总。
- [ESM 2](supplementary/ESM_2.pdf) 给出数学推导和实现细节。

[Works_Zhangetal2026](Works_Zhangetal2026/) 包含三个本机验证和四个独立 MPI 实验。每个 MPI 实验目录都提供一份已嵌入计算内核的 C++ 源文件、Slurm 脚本和校验清单。

| 实验 | 内容 | 运行方式 |
| --- | --- | --- |
| Test1 | 独立的三维、二维和一维高精度计算对照 | 本机 |
| Test3 | 四种极轴几何，每种 2,349 个高度，比较八个解析分量 | 本机 |
| Test4 | 三个高度的 Laplace 与 Poisson 迹恒等式 | 本机 |
| Test2 | 三个高度的 1° 网格均匀球壳验证 | MPI |
| RunTimeTest1 | 单个球棱柱各分量独立计时 | MPI |
| RunTimeTest2 | 八种分辨率的全球地形壳，分别计算重力 20 项和 Vz | MPI |
| RunTimeTest3 | 0.25° 全球磁化壳，分别计算磁场 10 项和三分量矢量 | MPI |

GitHub 提供源码、脚本、轻量统计摘要和两份补充材料。大型输入与原始数值输出另行保存，可按 [DATA_MANIFEST.csv](docs/DATA_MANIFEST.csv) 核对相对路径、字节数和 SHA-256。源码检查、输入准备和 `sbatch run.pbs` 提交方式见[构建与运行说明](docs/BUILD.md)。

[软件引用](CITATION.cff) · [MIT 许可证](LICENSE)。外部数据集遵循各自的授权条款。
