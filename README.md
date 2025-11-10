# Kagome晶格材料第一性原理计算

这是一个用于计算Kagome晶格材料电子结构与磁性特征的第一性原理计算项目。

## 项目简介

Kagome晶格是一种由角共享的三角形组成的二维晶格结构，以日本传统竹编图案命名。由于其独特的几何阻挫和拓扑性质，Kagome材料在凝聚态物理中具有重要的研究价值。

本项目提供了一套完整的工具来：
- 生成Kagome晶格结构
- 计算电子能带结构
- 计算态密度（DOS）
- 分析磁性特征
- 可视化计算结果

## 功能特性

### 1. 晶格结构生成
- 自动生成标准Kagome晶格结构
- 支持不同的材料组分
- 可调节晶格常数
- 支持不同的磁性构型

### 2. 电子结构计算
- 能带结构计算
- 态密度（DOS）计算
- 投影态密度（PDOS）计算
- 费米面分析

### 3. 磁性特征分析
- 铁磁（FM）态计算
- 反铁磁（AFM）态计算
- 自旋密度分布
- 磁矩分析

### 4. 可视化工具
- 晶格结构可视化
- 能带图绘制
- DOS图绘制
- 自旋密度可视化

## 目录结构

```
DFR-Kagome/
├── README.md                  # 项目说明
├── requirements.txt           # Python依赖
├── src/                       # 源代码
│   ├── structure.py          # 晶格结构生成
│   ├── electronic.py         # 电子结构计算
│   ├── magnetic.py           # 磁性计算
│   └── visualization.py      # 可视化工具
├── examples/                  # 示例脚本
│   ├── example_fe3sn2.py     # Fe3Sn2示例
│   └── example_mn3sn.py      # Mn3Sn示例
├── data/                      # 数据文件
└── results/                   # 计算结果
```

## 安装依赖

```bash
pip install -r requirements.txt
```

## 快速开始

### 1. 生成Kagome晶格结构

```python
from src.structure import KagomeLattice

# 创建Fe3Sn2的Kagome结构
kagome = KagomeLattice(
    element_kagome='Fe',
    element_spacer='Sn',
    lattice_constant=5.52,
    c_axis=4.47
)

atoms = kagome.create_structure()
kagome.visualize_structure(atoms, filename='kagome_structure.png')
```

### 2. 计算电子结构

```python
from src.electronic import ElectronicStructure

es = ElectronicStructure(atoms)
band_structure = es.calculate_bands()
dos = es.calculate_dos()
es.plot_band_structure(band_structure, filename='bands.png')
es.plot_dos(dos, filename='dos.png')
```

### 3. 分析磁性特征

```python
from src.magnetic import MagneticProperties

mag = MagneticProperties(atoms)
mag.set_initial_magnetization('ferromagnetic')
results = mag.calculate_magnetic_properties()
print(f"总磁矩: {results['total_moment']} μB")
```

## 支持的材料

- Fe3Sn2 - 铁磁性Kagome金属
- Mn3Sn - 反铁磁性Kagome材料
- Co3Sn2S2 - 磁性外尔半金属
- 可扩展到其他Kagome材料

## 计算方法

本项目基于密度泛函理论（DFT），使用：
- 交换关联泛函：PBE（GGA）
- 自旋极化计算
- 支持多种DFT代码（VASP, Quantum ESPRESSO等）

## 参考文献

1. Ye, L. et al. "Massive Dirac fermions in a ferromagnetic kagome metal." Nature 555, 638–642 (2018).
2. Kang, M. et al. "Dirac fermions and flat bands in the ideal kagome metal FeSn." Nature Materials 19, 163–169 (2020).
3. Nakatsuji, S. et al. "Large anomalous Hall effect in a non-collinear antiferromagnet at room temperature." Nature 527, 212–215 (2015).

## 许可证

MIT License

## 作者

DFR-Kagome Team

## 联系方式

如有问题或建议，请提交Issue。
