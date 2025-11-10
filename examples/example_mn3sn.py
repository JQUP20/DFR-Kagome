#!/usr/bin/env python3
"""
Mn3Sn Kagome材料的计算示例

Mn3Sn是一种反铁磁性Kagome材料，展现出非共线磁性和
大的反常霍尔效应
"""

import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from src.structure import CommonKagomeMaterials
from src.magnetic import MagneticProperties
from src.visualization import Visualizer
import numpy as np


def main():
    """主函数"""
    print("=" * 60)
    print("Mn3Sn 反铁磁Kagome材料计算")
    print("=" * 60)

    # 1. 创建Mn3Sn结构
    print("\n步骤 1: 创建Mn3Sn结构")
    print("-" * 60)

    kagome = CommonKagomeMaterials.Mn3Sn()
    print(f"材料: {kagome.formula}")
    print(f"晶格常数 a: {kagome.a:.3f} Å")
    print(f"晶格常数 c: {kagome.c:.3f} Å")

    # 2. 非共线磁性结构
    print("\n步骤 2: 创建非共线磁性结构")
    print("-" * 60)

    # Mn3Sn具有120度非共线反铁磁序
    atoms = kagome.create_magnetic_structure(
        magnetic_order='noncollinear',
        supercell=(1, 1, 1)
    )

    print(f"原子数: {len(atoms)}")
    print(f"磁序: 120度非共线反铁磁")

    # 显示初始磁矩
    magmoms = atoms.get_initial_magnetic_moments()
    print("\n初始磁矩配置:")

    if isinstance(magmoms[0], (list, np.ndarray)):
        # 非共线磁矩（向量）
        for i, (atom, mag) in enumerate(zip(atoms, magmoms)):
            if atom.symbol == 'Mn':
                mag_magnitude = np.linalg.norm(mag)
                print(f"  Mn {i}: ({mag[0]:.3f}, {mag[1]:.3f}, {mag[2]:.3f}) μB, "
                      f"|M| = {mag_magnitude:.3f} μB")

        # 计算净磁矩
        total_mag = np.sum(magmoms, axis=0)
        print(f"\n净磁矩: ({total_mag[0]:.3f}, {total_mag[1]:.3f}, {total_mag[2]:.3f}) μB")
        print(f"|M_total| = {np.linalg.norm(total_mag):.3f} μB")
    else:
        # 共线磁矩
        for i, (atom, mag) in enumerate(zip(atoms, magmoms)):
            print(f"  {atom.symbol} {i}: {mag:.3f} μB")

    # 3. 可视化
    print("\n步骤 3: 可视化")
    print("-" * 60)

    output_dir = os.path.join(os.path.dirname(__file__), '..', 'results')
    os.makedirs(output_dir, exist_ok=True)

    vis = Visualizer()

    # 结构图
    structure_fig = os.path.join(output_dir, 'Mn3Sn_structure.png')
    vis.plot_structure(atoms, filename=structure_fig)

    # 保存结构
    structure_file = os.path.join(output_dir, 'Mn3Sn_structure.vasp')
    kagome.save_structure(atoms, structure_file, format='vasp')

    # 4. 磁性计算
    print("\n步骤 4: 磁性计算")
    print("-" * 60)

    mag_calc = MagneticProperties(
        atoms,
        calculator='gpaw',
        xc='PBE',
        kpts=(4, 4, 4)
    )

    # 非共线磁性计算
    print("\n执行非共线磁性计算...")
    result = mag_calc.calculate_magnetic_properties(noncollinear=True)

    print(f"\n总能量: {result['energy']:.4f} eV")
    print(f"总磁矩: {result['total_moment']} μB")

    # 5. 磁性对称性分析
    print("\n步骤 5: 磁性对称性分析")
    print("-" * 60)

    from src.magnetic import MagneticSymmetry

    # 检查时间反演对称性
    if isinstance(magmoms[0], (list, np.ndarray)):
        is_t_symmetric = MagneticSymmetry.check_time_reversal_symmetry(
            np.array(magmoms)
        )
        print(f"\n时间反演对称性: {'保持' if is_t_symmetric else '破缺'}")

        if is_t_symmetric:
            print("  → Mn3Sn保持时间反演对称但破坏空间反演对称")
            print("  → 这导致了大的反常霍尔效应")

    # 6. 自旋手性分析
    print("\n步骤 6: 自旋手性分析")
    print("-" * 60)

    from src.magnetic import SpinTextureAnalyzer

    analyzer = SpinTextureAnalyzer()

    print("\nMn3Sn的120度非共线磁序特点:")
    print("  - 三个Mn子晶格上的磁矩夹角为120°")
    print("  - 形成非零的标量自旋手性 χ = S1·(S2×S3)")
    print("  - 导致倒空间的Berry曲率和反常霍尔效应")

    # 7. 比较不同磁构型
    print("\n步骤 7: 比较不同磁构型能量")
    print("-" * 60)

    configs = ['ferromagnetic', 'antiferromagnetic', 'noncollinear']

    print("\n计算不同磁构型...")
    energy_results = {}

    for config in configs:
        atoms_test = kagome.create_magnetic_structure(config)
        mag_test = MagneticProperties(atoms_test, kpts=(4, 4, 4))

        result = mag_test.calculate_magnetic_properties(
            noncollinear=(config == 'noncollinear')
        )

        energy_results[config] = result['energy']
        print(f"  {config:20s}: {result['energy']:.4f} eV")

    # 可视化能量对比
    energy_fig = os.path.join(output_dir, 'Mn3Sn_magnetic_energies.png')
    vis.plot_energy_comparison(energy_results, filename=energy_fig)

    # 8. 估算Néel温度
    print("\n步骤 8: 估算Néel温度")
    print("-" * 60)

    # Mn3Sn的实验Néel温度约为420 K
    TN_exp = 420

    print(f"\nMn3Sn的实验Néel温度: {TN_exp} K")
    print("(理论计算需要更精确的交换相互作用参数)")

    # 9. 总结
    print("\n" + "=" * 60)
    print("计算完成！")
    print("=" * 60)

    print(f"\n结果已保存到: {output_dir}/")

    print("\nMn3Sn的重要特征:")
    print("  1. 反铁磁Kagome金属")
    print("  2. 120度非共线磁序")
    print("  3. 保持时间反演但破坏空间反演对称")
    print("  4. 展现大的反常霍尔效应")
    print(f"  5. Néel温度: ~{TN_exp} K (室温以上)")
    print("  6. 具有非零的标量自旋手性")

    print("\n物理意义:")
    print("  - Mn3Sn是研究反铁磁自旋电子学的理想材料")
    print("  - 可用于开发新型磁性存储器件")
    print("  - 在拓扑磁性和外尔半金属研究中有重要地位")

    return 0


if __name__ == "__main__":
    exit(main())
