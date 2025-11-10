# 快速开始指南

## 安装

1. 克隆仓库：
```bash
git clone <repository-url>
cd DFR-Kagome
```

2. 安装依赖：
```bash
pip install -r requirements.txt
```

3. （可选）安装GPAW进行实际DFT计算：
```bash
pip install gpaw
```

## 基本使用

### 1. 创建Kagome结构

```python
from src.structure import CommonKagomeMaterials

# 使用预定义材料
kagome = CommonKagomeMaterials.Fe3Sn2()
atoms = kagome.create_structure()

# 保存结构
kagome.save_structure(atoms, 'Fe3Sn2.vasp', format='vasp')
```

### 2. 计算电子结构

```python
from src.electronic import ElectronicStructure

# 创建计算实例
es = ElectronicStructure(atoms, kpts=(8, 8, 8))

# 设置计算器
es.setup_calculator()

# 计算能带
band_data = es.calculate_bands(path='GMKGALHA')

# 计算DOS
dos_data = es.calculate_dos()
```

### 3. 计算磁性

```python
from src.magnetic import MagneticProperties

# 创建磁性计算实例
mag = MagneticProperties(atoms)

# 设置磁序
mag.set_initial_magnetization('ferromagnetic', magnitude=3.0)

# 计算磁性
result = mag.calculate_magnetic_properties()
print(f"总磁矩: {result['total_moment']} μB")
```

### 4. 可视化

```python
from src.visualization import Visualizer

vis = Visualizer()

# 绘制能带
vis.plot_band_structure(band_data, filename='bands.png')

# 绘制DOS
vis.plot_dos(dos_data, filename='dos.png')

# 绘制结构
vis.plot_structure(atoms, filename='structure.png')
```

## 运行示例

我们提供了完整的示例脚本：

### Fe3Sn2示例
```bash
cd examples
python example_fe3sn2.py
```

### Mn3Sn示例
```bash
cd examples
python example_mn3sn.py
```

## 输出文件

运行示例后，结果将保存在 `results/` 目录中：

- `*.vasp` - 晶体结构文件
- `*.png` - 可视化图像
- `*.npz` - 计算数据

## 自定义材料

创建自定义Kagome材料：

```python
from src.structure import KagomeLattice

# 自定义材料
custom_kagome = KagomeLattice(
    element_kagome='Co',
    element_spacer='Ge',
    lattice_constant=5.5,
    c_axis=4.5,
    kagome_stoichiometry=3,
    spacer_stoichiometry=2
)

atoms = custom_kagome.create_structure()
```

## 注意事项

1. **实际DFT计算**：
   - 需要安装GPAW、VASP或Quantum ESPRESSO
   - 需要适当的赝势/PAW数据集
   - 计算可能需要较长时间

2. **计算参数**：
   - k点网格：推荐使用 (12, 12, 12) 或更密集
   - 截断能：推荐 400-500 eV
   - 收敛标准：能量 < 1 meV

3. **模拟数据**：
   - 示例使用模拟数据进行演示
   - 实际研究需要真实的DFT计算

## 故障排除

### 问题：无法导入ASE
```bash
pip install ase
```

### 问题：无法导入matplotlib
```bash
pip install matplotlib
```

### 问题：GPAW计算失败
- 确保已安装GPAW：`pip install gpaw`
- 检查赝势数据集
- 参考GPAW官方文档

## 进一步学习

- ASE文档：https://wiki.fysik.dtu.dk/ase/
- GPAW文档：https://wiki.fysik.dtu.dk/gpaw/
- Kagome材料综述：Nature Physics 16, 253–266 (2020)

## 支持

如有问题，请提交Issue或参考README.md
