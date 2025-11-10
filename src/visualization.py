"""
可视化工具模块

提供能带、DOS、磁性、结构等的可视化功能
"""

import numpy as np
from typing import Dict, List, Tuple, Optional, Union
import warnings

try:
    import matplotlib.pyplot as plt
    import matplotlib as mpl
    from matplotlib.gridspec import GridSpec
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False
    warnings.warn("Matplotlib未安装，可视化功能不可用")

try:
    from ase import Atoms
    from ase.visualize.plot import plot_atoms
    ASE_AVAILABLE = True
except ImportError:
    ASE_AVAILABLE = False


class Visualizer:
    """
    可视化工具类

    提供各种物理量的可视化功能
    """

    def __init__(self, style: str = 'seaborn-v0_8-darkgrid'):
        """
        初始化可视化工具

        参数:
            style: matplotlib样式
        """
        if not MATPLOTLIB_AVAILABLE:
            raise ImportError("需要安装matplotlib: pip install matplotlib")

        # 设置中文字体
        try:
            plt.rcParams['font.sans-serif'] = ['SimHei', 'DejaVu Sans']
            plt.rcParams['axes.unicode_minus'] = False
        except:
            pass

        # 设置样式
        try:
            plt.style.use(style)
        except:
            plt.style.use('default')

        # 设置默认参数
        plt.rcParams['figure.figsize'] = (10, 6)
        plt.rcParams['figure.dpi'] = 100
        plt.rcParams['savefig.dpi'] = 300
        plt.rcParams['savefig.bbox'] = 'tight'

    def plot_band_structure(
        self,
        band_data: Dict,
        filename: Optional[str] = None,
        energy_range: Tuple[float, float] = (-5, 5),
        show_fermi: bool = True,
        colors: Optional[List[str]] = None
    ):
        """
        绘制能带结构

        参数:
            band_data: 能带数据字典
            filename: 保存文件名（可选）
            energy_range: 能量范围（eV）
            show_fermi: 是否显示费米能级
            colors: 自定义颜色
        """
        fig, ax = plt.subplots(figsize=(8, 6))

        energies = band_data['energies']
        efermi = band_data.get('efermi', 0.0)
        special_points = band_data.get('special_points', {})

        # 相对于费米能级
        if energies.ndim == 2:
            energies_plot = energies - efermi
        else:
            energies_plot = energies - efermi

        # k点坐标
        nkpts = len(energies_plot)
        kpts_x = np.linspace(0, 1, nkpts)

        # 绘制能带
        if energies_plot.ndim == 2:
            nbands = energies_plot.shape[1]
            for n in range(nbands):
                ax.plot(kpts_x, energies_plot[:, n], 'b-', linewidth=1.0, alpha=0.7)
        else:
            ax.plot(kpts_x, energies_plot, 'b-', linewidth=1.5)

        # 费米能级
        if show_fermi:
            ax.axhline(y=0, color='red', linestyle='--', linewidth=1.5,
                      label='Fermi Level', alpha=0.7)

        # 高对称点
        if special_points:
            special_kpts = []
            special_labels = []

            # 按路径排序
            path = band_data.get('path', '')
            if path:
                for i, label in enumerate(path):
                    if label in special_points:
                        # 估算位置（简化）
                        pos = i / len(path)
                        special_kpts.append(pos)
                        special_labels.append(label)
                        ax.axvline(x=pos, color='gray', linestyle='-',
                                 linewidth=0.5, alpha=0.5)

            ax.set_xticks(special_kpts)
            ax.set_xticklabels(special_labels, fontsize=14)

        # 设置
        ax.set_xlim(0, 1)
        ax.set_ylim(energy_range)
        ax.set_ylabel('Energy (eV)', fontsize=12)
        ax.set_title('Band Structure', fontsize=14, fontweight='bold')
        ax.legend(fontsize=10)
        ax.grid(True, alpha=0.3)

        plt.tight_layout()

        if filename:
            plt.savefig(filename)
            print(f"能带图已保存到: {filename}")
        else:
            plt.show()

        plt.close()

    def plot_dos(
        self,
        dos_data: Dict,
        filename: Optional[str] = None,
        energy_range: Tuple[float, float] = (-10, 10),
        fill: bool = True
    ):
        """
        绘制态密度（DOS）

        参数:
            dos_data: DOS数据字典
            filename: 保存文件名
            energy_range: 能量范围
            fill: 是否填充
        """
        fig, ax = plt.subplots(figsize=(6, 8))

        energies = dos_data['energies']
        dos = dos_data['dos']
        efermi = dos_data.get('efermi', 0.0)

        # 相对于费米能级
        energies_plot = energies - efermi

        # 绘制DOS
        if fill:
            ax.fill_betweenx(energies_plot, 0, dos, alpha=0.5, color='blue',
                           label='DOS')
        else:
            ax.plot(dos, energies_plot, 'b-', linewidth=2, label='DOS')

        # 费米能级
        ax.axhline(y=0, color='red', linestyle='--', linewidth=2,
                  label='Fermi Level')

        # 设置
        ax.set_ylim(energy_range)
        ax.set_xlabel('DOS (states/eV)', fontsize=12)
        ax.set_ylabel('Energy (eV)', fontsize=12)
        ax.set_title('Density of States', fontsize=14, fontweight='bold')
        ax.legend(fontsize=10)
        ax.grid(True, alpha=0.3)

        plt.tight_layout()

        if filename:
            plt.savefig(filename)
            print(f"DOS图已保存到: {filename}")
        else:
            plt.show()

        plt.close()

    def plot_band_and_dos(
        self,
        band_data: Dict,
        dos_data: Dict,
        filename: Optional[str] = None,
        energy_range: Tuple[float, float] = (-5, 5)
    ):
        """
        并排绘制能带和DOS

        参数:
            band_data: 能带数据
            dos_data: DOS数据
            filename: 保存文件名
            energy_range: 能量范围
        """
        fig = plt.figure(figsize=(14, 6))
        gs = GridSpec(1, 2, width_ratios=[2, 1], wspace=0.05)

        # 能带
        ax1 = fig.add_subplot(gs[0])
        energies = band_data['energies']
        efermi = band_data.get('efermi', 0.0)

        energies_plot = energies - efermi
        nkpts = len(energies_plot)
        kpts_x = np.linspace(0, 1, nkpts)

        if energies_plot.ndim == 2:
            for n in range(energies_plot.shape[1]):
                ax1.plot(kpts_x, energies_plot[:, n], 'b-', linewidth=1.0, alpha=0.7)

        ax1.axhline(y=0, color='red', linestyle='--', linewidth=1.5, alpha=0.7)
        ax1.set_xlim(0, 1)
        ax1.set_ylim(energy_range)
        ax1.set_ylabel('Energy (eV)', fontsize=12)
        ax1.set_title('Band Structure', fontsize=14, fontweight='bold')
        ax1.grid(True, alpha=0.3)

        # DOS
        ax2 = fig.add_subplot(gs[1], sharey=ax1)
        dos_energies = dos_data['energies'] - dos_data.get('efermi', 0.0)
        dos = dos_data['dos']

        ax2.fill_betweenx(dos_energies, 0, dos, alpha=0.5, color='blue')
        ax2.axhline(y=0, color='red', linestyle='--', linewidth=1.5, alpha=0.7)
        ax2.set_xlabel('DOS', fontsize=12)
        ax2.set_title('DOS', fontsize=14, fontweight='bold')
        ax2.grid(True, alpha=0.3)
        ax2.set_yticklabels([])

        plt.tight_layout()

        if filename:
            plt.savefig(filename)
            print(f"能带+DOS图已保存到: {filename}")
        else:
            plt.show()

        plt.close()

    def plot_structure(
        self,
        atoms: 'Atoms',
        filename: Optional[str] = None,
        rotation: str = '10x,10y,0z',
        show_cell: bool = True,
        radii: float = 0.5
    ):
        """
        绘制晶体结构

        参数:
            atoms: ASE Atoms对象
            filename: 保存文件名
            rotation: 旋转角度
            show_cell: 是否显示晶胞
            radii: 原子半径
        """
        if not ASE_AVAILABLE:
            print("需要ASE库来绘制结构")
            return

        fig, ax = plt.subplots(figsize=(10, 8))

        try:
            plot_atoms(atoms, ax, rotation=rotation, radii=radii, show_unit_cell=2)
            ax.set_title('Crystal Structure', fontsize=14, fontweight='bold')

            if filename:
                plt.savefig(filename)
                print(f"结构图已保存到: {filename}")
            else:
                plt.show()

        except Exception as e:
            print(f"绘制结构失败: {str(e)}")

        plt.close()

    def plot_magnetic_moments(
        self,
        atoms: 'Atoms',
        magmoms: np.ndarray,
        filename: Optional[str] = None
    ):
        """
        可视化磁矩分布

        参数:
            atoms: ASE Atoms对象
            magmoms: 磁矩数组
            filename: 保存文件名
        """
        fig, ax = plt.subplots(figsize=(10, 8))

        # 获取位置
        positions = atoms.get_positions()

        # 绘制原子
        for i, (pos, mag) in enumerate(zip(positions, magmoms)):
            # 原子大小根据磁矩大小
            size = 100 + 200 * abs(mag) / max(abs(magmoms))

            # 颜色根据磁矩方向
            color = 'red' if mag > 0 else 'blue'

            ax.scatter(pos[0], pos[1], s=size, c=color, alpha=0.6,
                      edgecolors='black', linewidth=1.5)

            # 标注
            ax.text(pos[0], pos[1], f'{mag:.2f}',
                   ha='center', va='center', fontsize=8)

        # 绘制晶胞
        cell = atoms.get_cell()
        if cell.rank == 3:
            # 绘制晶胞边界
            corners = np.array([
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [0, 0, 0]
            ])

            cell_lines = np.dot(corners, cell[:, :2])
            ax.plot(cell_lines[:, 0], cell_lines[:, 1], 'k-', linewidth=2)

        ax.set_xlabel('x (Å)', fontsize=12)
        ax.set_ylabel('y (Å)', fontsize=12)
        ax.set_title('Magnetic Moments Distribution', fontsize=14, fontweight='bold')
        ax.set_aspect('equal')
        ax.grid(True, alpha=0.3)

        # 图例
        from matplotlib.patches import Patch
        legend_elements = [
            Patch(facecolor='red', alpha=0.6, label='Spin Up'),
            Patch(facecolor='blue', alpha=0.6, label='Spin Down')
        ]
        ax.legend(handles=legend_elements, fontsize=10)

        plt.tight_layout()

        if filename:
            plt.savefig(filename)
            print(f"磁矩分布图已保存到: {filename}")
        else:
            plt.show()

        plt.close()

    def plot_spin_density(
        self,
        spin_density: np.ndarray,
        filename: Optional[str] = None,
        plane: str = 'xy',
        slice_index: Optional[int] = None
    ):
        """
        绘制自旋密度

        参数:
            spin_density: 自旋密度3D数组
            filename: 保存文件名
            plane: 切面 ('xy', 'xz', 'yz')
            slice_index: 切片索引
        """
        if spin_density is None:
            print("无自旋密度数据")
            return

        fig, ax = plt.subplots(figsize=(10, 8))

        # 选择切面
        if slice_index is None:
            slice_index = spin_density.shape[2] // 2

        if plane == 'xy':
            data = spin_density[:, :, slice_index]
            xlabel, ylabel = 'x', 'y'
        elif plane == 'xz':
            data = spin_density[:, slice_index, :]
            xlabel, ylabel = 'x', 'z'
        else:  # yz
            data = spin_density[slice_index, :, :]
            xlabel, ylabel = 'y', 'z'

        # 绘制
        im = ax.imshow(data.T, origin='lower', cmap='RdBu_r',
                      interpolation='bilinear')

        # 颜色条
        cbar = plt.colorbar(im, ax=ax)
        cbar.set_label('Spin Density', fontsize=12)

        ax.set_xlabel(xlabel + ' (grid points)', fontsize=12)
        ax.set_ylabel(ylabel + ' (grid points)', fontsize=12)
        ax.set_title(f'Spin Density - {plane.upper()} plane', fontsize=14, fontweight='bold')

        plt.tight_layout()

        if filename:
            plt.savefig(filename)
            print(f"自旋密度图已保存到: {filename}")
        else:
            plt.show()

        plt.close()

    def plot_energy_comparison(
        self,
        energy_data: Dict[str, float],
        filename: Optional[str] = None
    ):
        """
        比较不同磁构型的能量

        参数:
            energy_data: 能量数据字典 {配置名: 能量}
            filename: 保存文件名
        """
        fig, ax = plt.subplots(figsize=(10, 6))

        configurations = list(energy_data.keys())
        energies = list(energy_data.values())

        # 相对能量（meV）
        min_energy = min(energies)
        relative_energies = [(E - min_energy) * 1000 for E in energies]

        # 柱状图
        colors = ['green' if E == 0 else 'orange' for E in relative_energies]
        bars = ax.bar(configurations, relative_energies, color=colors, alpha=0.7,
                     edgecolor='black', linewidth=1.5)

        # 标注数值
        for bar, energy in zip(bars, relative_energies):
            height = bar.get_height()
            ax.text(bar.get_x() + bar.get_width()/2., height,
                   f'{energy:.1f}',
                   ha='center', va='bottom', fontsize=10, fontweight='bold')

        ax.set_ylabel('Relative Energy (meV/atom)', fontsize=12)
        ax.set_title('Magnetic Configuration Energy Comparison',
                    fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='y')

        # 旋转x标签
        plt.xticks(rotation=45, ha='right')

        plt.tight_layout()

        if filename:
            plt.savefig(filename)
            print(f"能量对比图已保存到: {filename}")
        else:
            plt.show()

        plt.close()

    def plot_fermi_surface_2d(
        self,
        kpts: np.ndarray,
        energies: np.ndarray,
        efermi: float = 0.0,
        filename: Optional[str] = None
    ):
        """
        绘制2D费米面（kz=0切面）

        参数:
            kpts: k点坐标
            energies: 能量
            efermi: 费米能级
            filename: 保存文件名
        """
        fig, ax = plt.subplots(figsize=(8, 8))

        # 这需要密集的k点网格
        # 简化实现

        ax.set_xlabel('kx', fontsize=12)
        ax.set_ylabel('ky', fontsize=12)
        ax.set_title('Fermi Surface (kz=0)', fontsize=14, fontweight='bold')
        ax.set_aspect('equal')

        plt.tight_layout()

        if filename:
            plt.savefig(filename)
            print(f"费米面图已保存到: {filename}")
        else:
            plt.show()

        plt.close()


class InteractivePlotter:
    """
    交互式绘图工具（使用plotly）
    """

    def __init__(self):
        """初始化交互式绘图"""
        try:
            import plotly.graph_objects as go
            self.go = go
            self.plotly_available = True
        except ImportError:
            self.plotly_available = False
            warnings.warn("Plotly未安装，交互式功能不可用")

    def plot_interactive_structure(
        self,
        atoms: 'Atoms',
        filename: str = 'structure_3d.html'
    ):
        """
        创建交互式3D结构图

        参数:
            atoms: ASE Atoms对象
            filename: HTML文件名
        """
        if not self.plotly_available:
            print("需要安装plotly: pip install plotly")
            return

        positions = atoms.get_positions()
        symbols = atoms.get_chemical_symbols()

        # 创建scatter 3d
        fig = self.go.Figure()

        # 按元素分组
        unique_symbols = set(symbols)
        for symbol in unique_symbols:
            mask = np.array(symbols) == symbol
            pos = positions[mask]

            fig.add_trace(self.go.Scatter3d(
                x=pos[:, 0],
                y=pos[:, 1],
                z=pos[:, 2],
                mode='markers',
                marker=dict(size=10),
                name=symbol
            ))

        fig.update_layout(
            title='Interactive 3D Crystal Structure',
            scene=dict(
                xaxis_title='x (Å)',
                yaxis_title='y (Å)',
                zaxis_title='z (Å)'
            )
        )

        fig.write_html(filename)
        print(f"交互式结构图已保存到: {filename}")


if __name__ == "__main__":
    print("可视化工具模块")
    print("请配合其他模块使用")
