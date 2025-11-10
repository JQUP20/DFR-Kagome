"""
Kagome晶格结构生成模块

提供生成各种Kagome晶格结构的功能，支持不同的材料组分和磁性构型。
"""

import numpy as np
from typing import List, Tuple, Optional, Union
import warnings

try:
    from ase import Atoms
    from ase.build import bulk
    from ase.visualize import view
    ASE_AVAILABLE = True
except ImportError:
    ASE_AVAILABLE = False
    warnings.warn("ASE未安装，部分功能将不可用")


class KagomeLattice:
    """
    Kagome晶格结构生成器

    Kagome晶格是由角共享的三角形组成的二维晶格，
    典型材料如Fe3Sn2、Mn3Sn等
    """

    def __init__(
        self,
        element_kagome: str = 'Fe',
        element_spacer: str = 'Sn',
        lattice_constant: float = 5.52,
        c_axis: float = 4.47,
        kagome_stoichiometry: int = 3,
        spacer_stoichiometry: int = 2
    ):
        """
        初始化Kagome晶格

        参数:
            element_kagome: Kagome层的元素符号（如'Fe', 'Mn', 'Co'）
            element_spacer: 间隔层的元素符号（如'Sn', 'Ge'）
            lattice_constant: 晶格常数a（Å）
            c_axis: c轴长度（Å）
            kagome_stoichiometry: Kagome元素的化学计量数
            spacer_stoichiometry: 间隔元素的化学计量数
        """
        if not ASE_AVAILABLE:
            raise ImportError("需要安装ASE库: pip install ase")

        self.element_kagome = element_kagome
        self.element_spacer = element_spacer
        self.a = lattice_constant
        self.c = c_axis
        self.kagome_stoich = kagome_stoichiometry
        self.spacer_stoich = spacer_stoichiometry

        # 化学式
        self.formula = f"{element_kagome}{kagome_stoichiometry}{element_spacer}{spacer_stoichiometry}"

    def create_structure(
        self,
        supercell: Tuple[int, int, int] = (1, 1, 1),
        vacuum: Optional[float] = None
    ) -> Atoms:
        """
        创建Kagome晶格结构

        参数:
            supercell: 超胞大小 (nx, ny, nz)
            vacuum: 如果设置，在z方向添加真空层（用于2D计算）

        返回:
            ASE Atoms对象
        """
        # 六角晶系的基矢量
        a = self.a
        c = self.c

        # 晶格矢量
        cell = [
            [a, 0, 0],
            [-a/2, a*np.sqrt(3)/2, 0],
            [0, 0, c]
        ]

        # Kagome层原子位置（分数坐标）
        # Kagome晶格在六角晶胞中有3个原子形成角共享三角形
        kagome_positions = [
            [0.5, 0.0, 0.25],      # Fe1
            [0.0, 0.5, 0.25],      # Fe2
            [0.5, 0.5, 0.25],      # Fe3
        ]

        # 间隔层原子位置（分数坐标）
        # Sn层通常有2个原子
        spacer_positions = [
            [0.0, 0.0, 0.0],       # Sn1
            [2/3, 1/3, 0.5],       # Sn2
        ]

        # 组合所有原子
        positions = []
        symbols = []

        # 添加Kagome层原子
        for pos in kagome_positions[:self.kagome_stoich]:
            positions.append(pos)
            symbols.append(self.element_kagome)

        # 添加间隔层原子
        for pos in spacer_positions[:self.spacer_stoich]:
            positions.append(pos)
            symbols.append(self.element_spacer)

        # 创建原子结构
        atoms = Atoms(
            symbols=symbols,
            scaled_positions=positions,
            cell=cell,
            pbc=[True, True, True]
        )

        # 创建超胞
        if supercell != (1, 1, 1):
            atoms = atoms * supercell

        # 添加真空层（如果需要）
        if vacuum is not None:
            atoms.center(vacuum=vacuum, axis=2)

        return atoms

    def create_magnetic_structure(
        self,
        magnetic_order: str = 'ferromagnetic',
        supercell: Tuple[int, int, int] = (1, 1, 1)
    ) -> Atoms:
        """
        创建具有特定磁序的结构

        参数:
            magnetic_order: 磁序类型
                - 'ferromagnetic' (FM): 铁磁序
                - 'antiferromagnetic' (AFM): 反铁磁序
                - 'noncollinear': 非共线磁性（120度）
            supercell: 超胞大小

        返回:
            带有初始磁矩的ASE Atoms对象
        """
        atoms = self.create_structure(supercell=supercell)

        # 设置初始磁矩
        magmoms = []

        for i, atom in enumerate(atoms):
            if atom.symbol == self.element_kagome:
                if magnetic_order == 'ferromagnetic':
                    # 所有自旋平行
                    magmoms.append(3.0)

                elif magnetic_order == 'antiferromagnetic':
                    # 交替自旋
                    magmoms.append(3.0 if i % 2 == 0 else -3.0)

                elif magnetic_order == 'noncollinear':
                    # 120度非共线结构（Kagome的典型磁序）
                    angle = i * 120 * np.pi / 180
                    magmoms.append([3.0 * np.cos(angle), 3.0 * np.sin(angle), 0.0])

                else:
                    magmoms.append(0.0)
            else:
                # 非磁性原子
                magmoms.append(0.0)

        atoms.set_initial_magnetic_moments(magmoms)

        return atoms

    def get_high_symmetry_points(self) -> dict:
        """
        获取六角晶格的高对称点（用于能带计算）

        返回:
            包含高对称点坐标的字典
        """
        # 六角布里渊区的高对称点
        return {
            'Gamma': [0.0, 0.0, 0.0],
            'M': [0.5, 0.0, 0.0],
            'K': [1/3, 1/3, 0.0],
            'A': [0.0, 0.0, 0.5],
            'L': [0.5, 0.0, 0.5],
            'H': [1/3, 1/3, 0.5]
        }

    def get_band_path(self) -> str:
        """
        获取推荐的能带路径

        返回:
            能带路径字符串
        """
        return "GMKGALHA"

    def visualize_structure(
        self,
        atoms: Atoms,
        filename: Optional[str] = None,
        rotation: str = '10x,10y,0z'
    ):
        """
        可视化晶格结构

        参数:
            atoms: ASE Atoms对象
            filename: 保存文件名（可选）
            rotation: 旋转角度
        """
        try:
            from ase.visualize.plot import plot_atoms
            import matplotlib.pyplot as plt

            fig, ax = plt.subplots(figsize=(10, 8))
            plot_atoms(atoms, ax, rotation=rotation)
            ax.set_title(f'{self.formula} Kagome Structure')

            if filename:
                plt.savefig(filename, dpi=300, bbox_inches='tight')
                print(f"结构图已保存到: {filename}")
            else:
                plt.show()

        except ImportError:
            print("可视化需要matplotlib库")

    def save_structure(
        self,
        atoms: Atoms,
        filename: str,
        format: str = 'vasp'
    ):
        """
        保存结构到文件

        参数:
            atoms: ASE Atoms对象
            filename: 输出文件名
            format: 文件格式 ('vasp', 'cif', 'xyz', 'json')
        """
        from ase.io import write
        write(filename, atoms, format=format)
        print(f"结构已保存到: {filename} (格式: {format})")

    @staticmethod
    def load_structure(filename: str, format: Optional[str] = None) -> Atoms:
        """
        从文件加载结构

        参数:
            filename: 输入文件名
            format: 文件格式（可选，自动检测）

        返回:
            ASE Atoms对象
        """
        from ase.io import read
        return read(filename, format=format)


class CommonKagomeMaterials:
    """
    常见Kagome材料的预定义结构
    """

    @staticmethod
    def Fe3Sn2() -> KagomeLattice:
        """Fe3Sn2 - 铁磁性Kagome金属"""
        return KagomeLattice(
            element_kagome='Fe',
            element_spacer='Sn',
            lattice_constant=5.52,
            c_axis=4.47,
            kagome_stoichiometry=3,
            spacer_stoichiometry=2
        )

    @staticmethod
    def Mn3Sn() -> KagomeLattice:
        """Mn3Sn - 反铁磁性Kagome材料"""
        return KagomeLattice(
            element_kagome='Mn',
            element_spacer='Sn',
            lattice_constant=5.66,
            c_axis=4.53,
            kagome_stoichiometry=3,
            spacer_stoichiometry=1
        )

    @staticmethod
    def Co3Sn2S2() -> KagomeLattice:
        """Co3Sn2S2 - 磁性外尔半金属"""
        # 注意：这是简化模型，实际结构更复杂
        return KagomeLattice(
            element_kagome='Co',
            element_spacer='Sn',
            lattice_constant=5.37,
            c_axis=13.2,
            kagome_stoichiometry=3,
            spacer_stoichiometry=2
        )


if __name__ == "__main__":
    # 测试代码
    print("创建Fe3Sn2 Kagome结构...")
    kagome = CommonKagomeMaterials.Fe3Sn2()
    atoms = kagome.create_structure()
    print(f"化学式: {kagome.formula}")
    print(f"原子数: {len(atoms)}")
    print(f"晶胞体积: {atoms.get_volume():.2f} Å³")
    print("\n高对称点:")
    for point, coords in kagome.get_high_symmetry_points().items():
        print(f"  {point}: {coords}")
    print(f"\n推荐能带路径: {kagome.get_band_path()}")
