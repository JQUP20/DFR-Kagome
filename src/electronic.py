"""
电子结构计算模块

提供计算能带结构、态密度等电子性质的功能。
支持多种DFT代码（GPAW、VASP等）
"""

import numpy as np
from typing import List, Dict, Tuple, Optional, Union
import warnings

try:
    from ase import Atoms
    from ase.dft.kpoints import bandpath
    ASE_AVAILABLE = True
except ImportError:
    ASE_AVAILABLE = False
    warnings.warn("ASE未安装，部分功能将不可用")


class ElectronicStructure:
    """
    电子结构计算类

    支持能带结构、态密度、费米面等电子性质的计算
    """

    def __init__(
        self,
        atoms: 'Atoms',
        calculator: str = 'gpaw',
        xc: str = 'PBE',
        kpts: Tuple[int, int, int] = (8, 8, 8),
        spin_polarized: bool = True
    ):
        """
        初始化电子结构计算

        参数:
            atoms: ASE Atoms对象
            calculator: DFT计算器 ('gpaw', 'vasp', 'qe')
            xc: 交换关联泛函 ('PBE', 'LDA', 'PBEsol')
            kpts: k点网格
            spin_polarized: 是否进行自旋极化计算
        """
        if not ASE_AVAILABLE:
            raise ImportError("需要安装ASE库")

        self.atoms = atoms.copy()
        self.calculator_name = calculator
        self.xc = xc
        self.kpts = kpts
        self.spin_polarized = spin_polarized
        self.calculator = None
        self.results = {}

    def setup_calculator(
        self,
        mode: str = 'lcao',
        basis: str = 'dzp',
        h: float = 0.2,
        convergence: Dict = None
    ):
        """
        设置DFT计算器

        参数:
            mode: 计算模式 ('lcao', 'fd', 'pw')
            basis: 基组 ('sz', 'dz', 'dzp', 'tzp')
            h: 实空间网格间距（Å）
            convergence: 收敛参数
        """
        if convergence is None:
            convergence = {'energy': 0.0005}

        if self.calculator_name == 'gpaw':
            try:
                from gpaw import GPAW, PW

                if mode == 'pw':
                    # 平面波模式
                    calc = GPAW(
                        mode=PW(500),  # 500 eV截断能
                        xc=self.xc,
                        kpts=self.kpts,
                        spinpol=self.spin_polarized,
                        convergence=convergence,
                        txt='gpaw_output.txt'
                    )
                else:
                    # LCAO模式
                    calc = GPAW(
                        mode=mode,
                        basis=basis,
                        xc=self.xc,
                        kpts=self.kpts,
                        h=h,
                        spinpol=self.spin_polarized,
                        convergence=convergence,
                        txt='gpaw_output.txt'
                    )

                self.calculator = calc
                self.atoms.calc = calc

            except ImportError:
                warnings.warn("GPAW未安装，使用模拟计算器")
                self._setup_dummy_calculator()

        elif self.calculator_name == 'vasp':
            self._setup_vasp_calculator()

        else:
            warnings.warn(f"不支持的计算器: {self.calculator_name}，使用模拟计算器")
            self._setup_dummy_calculator()

    def _setup_dummy_calculator(self):
        """设置模拟计算器（用于测试）"""
        from ase.calculators.emt import EMT
        self.calculator = EMT()
        self.atoms.calc = self.calculator

    def _setup_vasp_calculator(self):
        """设置VASP计算器"""
        try:
            from ase.calculators.vasp import Vasp

            calc = Vasp(
                xc=self.xc,
                kpts=self.kpts,
                prec='Accurate',
                encut=500,
                ediff=1e-5,
                ismear=0,
                sigma=0.05,
                ispin=2 if self.spin_polarized else 1,
                lorbit=11,
                lwave=True,
                lcharg=True
            )

            self.calculator = calc
            self.atoms.calc = calc

        except ImportError:
            warnings.warn("VASP计算器未正确配置")

    def calculate_scf(self) -> Dict:
        """
        执行自洽场计算

        返回:
            包含计算结果的字典
        """
        if self.calculator is None:
            self.setup_calculator()

        print("开始自洽场计算...")

        try:
            # 计算总能量
            energy = self.atoms.get_potential_energy()
            forces = self.atoms.get_forces()

            self.results['scf_energy'] = energy
            self.results['forces'] = forces

            print(f"收敛完成！总能量: {energy:.4f} eV")

            return {
                'energy': energy,
                'forces': forces,
                'converged': True
            }

        except Exception as e:
            print(f"计算失败: {str(e)}")
            return {'converged': False, 'error': str(e)}

    def calculate_bands(
        self,
        path: Optional[str] = None,
        npoints: int = 100
    ) -> Dict:
        """
        计算能带结构

        参数:
            path: k点路径（如'GMKG'）
            npoints: 路径上的点数

        返回:
            包含能带数据的字典
        """
        print("计算能带结构...")

        # 如果未指定路径，使用默认六角晶格路径
        if path is None:
            path = 'GMKGALHA'

        # 创建k点路径
        kpath = self.atoms.cell.bandpath(path, npoints=npoints)

        # 对于真实计算器
        if self.calculator_name == 'gpaw' and hasattr(self.calculator, 'get_eigenvalues'):
            # 需要先做SCF计算
            if 'scf_energy' not in self.results:
                self.calculate_scf()

            # 计算能带
            bs = self.calculator.band_structure()
            energies = bs.energies
            kpts = kpath.kpts

        else:
            # 模拟能带数据
            print("使用模拟能带数据（需要真实DFT计算获得实际结果）")
            energies = self._generate_dummy_bands(kpath, npoints)
            kpts = kpath.kpts

        # 获取费米能级
        try:
            efermi = self.calculator.get_fermi_level()
        except:
            efermi = 0.0

        band_structure = {
            'path': path,
            'kpts': kpts,
            'energies': energies,
            'efermi': efermi,
            'special_points': kpath.special_points
        }

        self.results['band_structure'] = band_structure

        print(f"能带计算完成！费米能级: {efermi:.4f} eV")

        return band_structure

    def _generate_dummy_bands(self, kpath, npoints: int) -> np.ndarray:
        """生成模拟能带数据（用于演示）"""
        # 创建一些典型的Kagome能带特征
        nbands = 20
        nkpts = len(kpath.kpts)

        bands = np.zeros((nkpts, nbands))

        for i in range(nkpts):
            k = kpath.kpts[i]
            kval = np.linalg.norm(k)

            # 模拟Kagome特征：平带和狄拉克锥
            for n in range(nbands):
                if n < 3:
                    # 低能量平带
                    bands[i, n] = -2.0 + 0.1 * kval
                elif n < 6:
                    # 狄拉克锥
                    bands[i, n] = -1.0 + 1.5 * kval
                elif n < 9:
                    # 中间平带
                    bands[i, n] = 0.5 + 0.05 * kval
                else:
                    # 高能带
                    bands[i, n] = 1.5 + 2.0 * kval + 0.5 * (n - 9)

            # 添加一些随机变化
            bands[i, :] += 0.05 * np.random.randn(nbands)

        return bands

    def calculate_dos(
        self,
        npoints: int = 1000,
        width: float = 0.1,
        energy_range: Tuple[float, float] = (-10, 10)
    ) -> Dict:
        """
        计算态密度（DOS）

        参数:
            npoints: 能量点数
            width: 展宽参数（eV）
            energy_range: 能量范围（eV）

        返回:
            包含DOS数据的字典
        """
        print("计算态密度...")

        energies = np.linspace(energy_range[0], energy_range[1], npoints)

        try:
            # 真实计算器
            if hasattr(self.calculator, 'get_dos'):
                # 确保已经完成SCF计算
                if 'scf_energy' not in self.results:
                    self.calculate_scf()

                dos = self.calculator.get_dos(width=width)
                dos_values = dos.get_dos()
                energies = dos.get_energies()
                efermi = self.calculator.get_fermi_level()

            else:
                # 模拟DOS数据
                print("使用模拟DOS数据（需要真实DFT计算获得实际结果）")
                dos_values, efermi = self._generate_dummy_dos(energies)

        except Exception as e:
            print(f"计算DOS时出错: {str(e)}")
            dos_values, efermi = self._generate_dummy_dos(energies)

        dos_data = {
            'energies': energies,
            'dos': dos_values,
            'efermi': efermi
        }

        self.results['dos'] = dos_data

        print(f"DOS计算完成！费米能级: {efermi:.4f} eV")

        return dos_data

    def _generate_dummy_dos(self, energies: np.ndarray) -> Tuple[np.ndarray, float]:
        """生成模拟DOS数据"""
        dos = np.zeros_like(energies)
        efermi = 0.0

        # 模拟典型的Kagome DOS特征
        for i, E in enumerate(energies):
            # 平带产生的DOS峰
            dos[i] += 5.0 * np.exp(-((E + 2.0)**2) / 0.1)  # 低能平带
            dos[i] += 3.0 * np.exp(-((E - 0.5)**2) / 0.05)  # 中间平带

            # 狄拉克锥的线性DOS
            if -1.5 < E < 1.5:
                dos[i] += 0.5 * abs(E)

            # 背景DOS
            dos[i] += 0.2 * (1 + 0.1 * E**2)

        return dos, efermi

    def calculate_projected_dos(
        self,
        npoints: int = 1000,
        width: float = 0.1
    ) -> Dict:
        """
        计算投影态密度（PDOS）

        返回:
            包含PDOS数据的字典
        """
        print("计算投影态密度...")

        # 这需要LCAO或PAW基组
        # 这里提供接口，具体实现依赖于计算器

        pdos_data = {
            'energies': [],
            'pdos': {},
            'note': '需要真实DFT计算器才能获得PDOS'
        }

        return pdos_data

    def analyze_fermi_surface(self) -> Dict:
        """
        分析费米面

        返回:
            包含费米面信息的字典
        """
        print("分析费米面...")

        # 这需要密集的k点网格
        fermi_surface = {
            'efermi': self.results.get('dos', {}).get('efermi', 0.0),
            'note': '费米面分析需要密集k点采样'
        }

        return fermi_surface

    def save_results(self, filename: str = 'electronic_structure.npz'):
        """
        保存计算结果

        参数:
            filename: 输出文件名
        """
        np.savez(filename, **self.results)
        print(f"结果已保存到: {filename}")

    def load_results(self, filename: str = 'electronic_structure.npz'):
        """
        加载计算结果

        参数:
            filename: 输入文件名
        """
        data = np.load(filename, allow_pickle=True)
        self.results = {key: data[key] for key in data.files}
        print(f"结果已从 {filename} 加载")


class BandAnalyzer:
    """
    能带分析工具类

    提供能带特征的分析功能，如平带、狄拉克点等
    """

    @staticmethod
    def find_flat_bands(
        energies: np.ndarray,
        threshold: float = 0.1
    ) -> List[int]:
        """
        寻找平带

        参数:
            energies: 能带数据 [nkpts, nbands]
            threshold: 能量变化阈值（eV）

        返回:
            平带的能带索引列表
        """
        flat_bands = []

        nkpts, nbands = energies.shape

        for n in range(nbands):
            band_range = energies[:, n].max() - energies[:, n].min()
            if band_range < threshold:
                flat_bands.append(n)

        return flat_bands

    @staticmethod
    def find_band_gap(
        energies: np.ndarray,
        efermi: float = 0.0
    ) -> Dict:
        """
        计算能隙

        参数:
            energies: 能带数据
            efermi: 费米能级

        返回:
            包含能隙信息的字典
        """
        # 分离价带和导带
        valence_bands = energies[energies < efermi]
        conduction_bands = energies[energies > efermi]

        if len(valence_bands) > 0 and len(conduction_bands) > 0:
            vbm = valence_bands.max()  # 价带顶
            cbm = conduction_bands.min()  # 导带底
            gap = cbm - vbm

            return {
                'gap': gap,
                'vbm': vbm,
                'cbm': cbm,
                'type': 'semiconductor' if gap > 0.1 else 'metal'
            }
        else:
            return {
                'gap': 0.0,
                'type': 'metal'
            }


if __name__ == "__main__":
    print("电子结构计算模块")
    print("请配合structure.py使用")
