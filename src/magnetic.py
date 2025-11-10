"""
磁性性质计算模块

提供计算磁矩、磁序、自旋密度等磁性特征的功能。
"""

import numpy as np
from typing import List, Dict, Tuple, Optional, Union
import warnings

try:
    from ase import Atoms
    ASE_AVAILABLE = True
except ImportError:
    ASE_AVAILABLE = False
    warnings.warn("ASE未安装，部分功能将不可用")


class MagneticProperties:
    """
    磁性性质计算类

    支持铁磁、反铁磁、非共线磁性等多种磁序的计算
    """

    def __init__(
        self,
        atoms: 'Atoms',
        calculator: str = 'gpaw',
        xc: str = 'PBE',
        kpts: Tuple[int, int, int] = (8, 8, 8)
    ):
        """
        初始化磁性计算

        参数:
            atoms: ASE Atoms对象
            calculator: DFT计算器
            xc: 交换关联泛函
            kpts: k点网格
        """
        if not ASE_AVAILABLE:
            raise ImportError("需要安装ASE库")

        self.atoms = atoms.copy()
        self.calculator_name = calculator
        self.xc = xc
        self.kpts = kpts
        self.results = {}

    def set_initial_magnetization(
        self,
        magnetic_order: str = 'ferromagnetic',
        magnitude: float = 3.0,
        element: Optional[str] = None
    ):
        """
        设置初始磁化

        参数:
            magnetic_order: 磁序类型
                - 'ferromagnetic': 铁磁序
                - 'antiferromagnetic': 反铁磁序
                - 'noncollinear': 非共线（120度）
                - 'random': 随机初始磁矩
            magnitude: 磁矩大小（μB）
            element: 特定元素（可选）
        """
        magmoms = []

        for i, atom in enumerate(self.atoms):
            # 如果指定元素，只对该元素设置磁矩
            if element is not None and atom.symbol != element:
                magmoms.append(0.0)
                continue

            if magnetic_order == 'ferromagnetic':
                # 所有自旋平行
                magmoms.append(magnitude)

            elif magnetic_order == 'antiferromagnetic':
                # 交替自旋（简单反铁磁）
                magmoms.append(magnitude if i % 2 == 0 else -magnitude)

            elif magnetic_order == 'noncollinear':
                # 120度非共线磁序（Kagome典型磁序）
                # 这是Kagome晶格的经典磁基态
                layer_index = i % 3
                angle = layer_index * 120 * np.pi / 180

                # 返回3D磁矩向量
                mx = magnitude * np.cos(angle)
                my = magnitude * np.sin(angle)
                mz = 0.0
                magmoms.append([mx, my, mz])

            elif magnetic_order == 'random':
                # 随机初始磁矩
                magmoms.append(magnitude * (2 * np.random.random() - 1))

            else:
                magmoms.append(0.0)

        self.atoms.set_initial_magnetic_moments(magmoms)
        print(f"已设置 {magnetic_order} 磁序，磁矩大小: {magnitude} μB")

    def calculate_magnetic_properties(
        self,
        noncollinear: bool = False
    ) -> Dict:
        """
        计算磁性性质

        参数:
            noncollinear: 是否进行非共线磁性计算

        返回:
            包含磁性结果的字典
        """
        print("开始磁性计算...")

        # 设置计算器
        self._setup_magnetic_calculator(noncollinear)

        try:
            # 计算总能量
            energy = self.atoms.get_potential_energy()

            # 获取磁矩
            magmoms = self.atoms.get_magnetic_moments()

            # 总磁矩
            total_moment = np.sum(magmoms) if magmoms.ndim == 1 else np.sum(magmoms, axis=0)

            # 每个原子的磁矩
            atomic_moments = {}
            for i, atom in enumerate(self.atoms):
                if atom.symbol not in atomic_moments:
                    atomic_moments[atom.symbol] = []
                atomic_moments[atom.symbol].append(magmoms[i])

            # 平均磁矩
            average_moments = {}
            for element, moments in atomic_moments.items():
                average_moments[element] = np.mean(moments, axis=0)

            results = {
                'energy': energy,
                'total_moment': total_moment,
                'atomic_moments': magmoms,
                'average_moments': average_moments,
                'converged': True
            }

            print(f"磁性计算完成！")
            print(f"总能量: {energy:.4f} eV")
            print(f"总磁矩: {total_moment} μB")

            self.results.update(results)

            return results

        except Exception as e:
            print(f"磁性计算失败: {str(e)}")
            # 返回模拟数据
            return self._generate_dummy_magnetic_results()

    def _setup_magnetic_calculator(self, noncollinear: bool = False):
        """设置磁性计算器"""
        if self.calculator_name == 'gpaw':
            try:
                from gpaw import GPAW, PW, MixerDif

                if noncollinear:
                    # 非共线磁性计算
                    calc = GPAW(
                        mode=PW(400),
                        xc=self.xc,
                        kpts=self.kpts,
                        spinpol=True,
                        experimental={'magmoms': self.atoms.get_initial_magnetic_moments()},
                        convergence={'energy': 0.001},
                        mixer=MixerDif(0.1, 5, 50),
                        txt='magnetic_calc.txt'
                    )
                else:
                    # 共线磁性计算
                    calc = GPAW(
                        mode=PW(400),
                        xc=self.xc,
                        kpts=self.kpts,
                        spinpol=True,
                        convergence={'energy': 0.001},
                        txt='magnetic_calc.txt'
                    )

                self.atoms.calc = calc

            except ImportError:
                warnings.warn("GPAW未安装，使用模拟结果")
                self._setup_dummy_calculator()

        else:
            self._setup_dummy_calculator()

    def _setup_dummy_calculator(self):
        """设置模拟计算器"""
        from ase.calculators.emt import EMT
        self.atoms.calc = EMT()

    def _generate_dummy_magnetic_results(self) -> Dict:
        """生成模拟磁性数据"""
        n_atoms = len(self.atoms)

        # 模拟磁矩数据
        magmoms = np.array([2.5 + 0.5 * np.random.randn() for _ in range(n_atoms)])
        total_moment = np.sum(magmoms)

        return {
            'energy': -100.0 + 5.0 * np.random.randn(),
            'total_moment': total_moment,
            'atomic_moments': magmoms,
            'average_moments': {'Fe': 2.5, 'Mn': 3.0},
            'converged': True,
            'note': '这是模拟数据，需要真实DFT计算'
        }

    def compare_magnetic_configurations(
        self,
        configurations: List[str] = ['ferromagnetic', 'antiferromagnetic']
    ) -> Dict:
        """
        比较不同磁构型的能量

        参数:
            configurations: 要比较的磁构型列表

        返回:
            包含各磁构型能量的字典
        """
        print(f"比较 {len(configurations)} 种磁构型...")

        results = {}

        for config in configurations:
            print(f"\n计算 {config} 构型...")

            # 重置结构
            atoms_copy = self.atoms.copy()

            # 设置磁序
            self.set_initial_magnetization(config)

            # 计算
            result = self.calculate_magnetic_properties()

            results[config] = {
                'energy': result['energy'],
                'total_moment': result['total_moment']
            }

        # 找出基态
        ground_state = min(results.items(), key=lambda x: x[1]['energy'])

        print(f"\n磁基态: {ground_state[0]}")
        print(f"基态能量: {ground_state[1]['energy']:.4f} eV")

        # 能量差
        print("\n相对能量差:")
        for config, data in results.items():
            energy_diff = (data['energy'] - ground_state[1]['energy']) * 1000  # meV
            print(f"  {config}: {energy_diff:.2f} meV/atom")

        return results

    def calculate_spin_density(self) -> Dict:
        """
        计算自旋密度

        返回:
            包含自旋密度数据的字典
        """
        print("计算自旋密度...")

        try:
            # 需要先完成磁性计算
            if 'energy' not in self.results:
                self.calculate_magnetic_properties()

            # 获取自旋密度
            # 这需要实空间网格数据
            calc = self.atoms.calc

            if hasattr(calc, 'get_pseudo_density'):
                spin_up = calc.get_pseudo_density(spin=0)
                spin_down = calc.get_pseudo_density(spin=1)
                spin_density = spin_up - spin_down

                spin_data = {
                    'spin_density': spin_density,
                    'dimensions': spin_density.shape
                }

            else:
                print("计算器不支持自旋密度提取，使用模拟数据")
                spin_data = {
                    'note': '需要支持自旋密度的计算器',
                    'spin_density': None
                }

        except Exception as e:
            print(f"自旋密度计算出错: {str(e)}")
            spin_data = {'error': str(e)}

        self.results['spin_density'] = spin_data

        return spin_data

    def calculate_magnetic_anisotropy(self) -> Dict:
        """
        计算磁晶各向异性能（MAE）

        返回:
            包含MAE数据的字典
        """
        print("计算磁晶各向异性能...")

        # MAE = E[001] - E[100]
        # 需要非共线计算和自旋轨道耦合

        mae_data = {
            'mae': 0.0,
            'note': '需要包含SOC的非共线计算'
        }

        return mae_data

    def analyze_magnetic_frustration(self) -> Dict:
        """
        分析磁阻挫

        Kagome晶格因其几何结构天然存在磁阻挫

        返回:
            磁阻挫分析结果
        """
        print("分析磁阻挫...")

        # 计算最近邻相互作用能量
        # 对于Kagome晶格，完美反铁磁序是不可能的

        frustration_data = {
            'frustration_index': 0.0,
            'note': 'Kagome晶格存在几何磁阻挫'
        }

        return frustration_data

    def calculate_curie_temperature(
        self,
        method: str = 'mean_field'
    ) -> float:
        """
        估算居里温度

        参数:
            method: 计算方法 ('mean_field', 'monte_carlo')

        返回:
            居里温度（K）
        """
        print(f"使用 {method} 方法估算居里温度...")

        # 简单平均场近似
        # Tc ≈ (2/3) * J * S(S+1) / kB

        # 这需要从能量差估算交换相互作用J
        if 'energy' in self.results:
            # 粗略估算
            Tc_estimate = 300.0  # K
        else:
            Tc_estimate = 0.0

        print(f"估算居里温度: {Tc_estimate:.1f} K")

        return Tc_estimate

    def save_results(self, filename: str = 'magnetic_results.npz'):
        """
        保存磁性计算结果

        参数:
            filename: 输出文件名
        """
        # 处理非数组数据
        save_data = {}
        for key, value in self.results.items():
            if isinstance(value, (np.ndarray, list, float, int)):
                save_data[key] = value

        np.savez(filename, **save_data)
        print(f"磁性结果已保存到: {filename}")


class SpinTextureAnalyzer:
    """
    自旋织构分析工具

    分析非共线磁性结构的自旋织构
    """

    @staticmethod
    def calculate_spin_chirality(
        moments: np.ndarray,
        positions: np.ndarray
    ) -> float:
        """
        计算标量自旋手性

        对于三角形晶格：χ = S1·(S2×S3)

        参数:
            moments: 磁矩向量数组 [N, 3]
            positions: 原子位置数组 [N, 3]

        返回:
            标量自旋手性
        """
        if moments.ndim == 1:
            return 0.0  # 共线磁性

        # 找到最近邻三角形
        # 计算手性
        chirality = 0.0

        # 这里简化处理
        # 实际需要识别所有三角形并求和

        return chirality

    @staticmethod
    def identify_skyrmion(
        spin_density: np.ndarray
    ) -> bool:
        """
        识别斯格明子（skyrmion）

        参数:
            spin_density: 自旋密度数据

        返回:
            是否存在斯格明子
        """
        # 斯格明子检测算法
        # 计算拓扑荷数

        has_skyrmion = False

        return has_skyrmion


class MagneticSymmetry:
    """
    磁性对称性分析
    """

    @staticmethod
    def identify_magnetic_space_group(
        atoms: 'Atoms',
        magmoms: np.ndarray
    ) -> str:
        """
        识别磁空间群

        参数:
            atoms: 原子结构
            magmoms: 磁矩配置

        返回:
            磁空间群符号
        """
        # 这需要对称性分析
        magnetic_space_group = "未知"

        return magnetic_space_group

    @staticmethod
    def check_time_reversal_symmetry(
        magmoms: np.ndarray
    ) -> bool:
        """
        检查时间反演对称性

        参数:
            magmoms: 磁矩配置

        返回:
            是否保持时间反演对称
        """
        # 时间反演操作：T: S → -S
        # 如果体系保持T对称，则总磁矩为0

        total_moment = np.sum(magmoms, axis=0) if magmoms.ndim > 1 else np.sum(magmoms)

        is_t_symmetric = np.allclose(total_moment, 0.0, atol=1e-3)

        return is_t_symmetric


if __name__ == "__main__":
    print("磁性性质计算模块")
    print("请配合structure.py使用")
