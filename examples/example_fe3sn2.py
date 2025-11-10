#!/usr/bin/env python3
"""
Fe3Sn2 Kagome材料的完整计算示例

演示如何计算Fe3Sn2的电子结构和磁性特征
"""

import sys
import os

# 添加src到路径
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))

from src.structure import CommonKagomeMaterials, KagomeLattice
from src.electronic import ElectronicStructure
from src.magnetic import MagneticProperties
from src.visualization import Visualizer


def main():
    """主函数"""
    print("=" * 60)
    print("Fe3Sn2 Kagome材料第一性原理计算")
    print("=" * 60)

    # 1. 创建结构
    print("\n步骤 1: 创建Fe3Sn2晶体结构")
    print("-" * 60)

    kagome = CommonKagomeMaterials.Fe3Sn2()
    print(f"材料: {kagome.formula}")
    print(f"晶格常数 a: {kagome.a:.3f} Å")
    print(f"晶格常数 c: {kagome.c:.3f} Å")

    # 创建基本结构
    atoms = kagome.create_structure(supercell=(1, 1, 1))
    print(f"原子数: {len(atoms)}")
    print(f"化学式: {atoms.get_chemical_formula()}")
    print(f"晶胞体积: {atoms.get_volume():.2f} Å³")

    # 保存结构
    output_dir = os.path.join(os.path.dirname(__file__), '..', 'results')
    os.makedirs(output_dir, exist_ok=True)

    structure_file = os.path.join(output_dir, 'Fe3Sn2_structure.vasp')
    kagome.save_structure(atoms, structure_file, format='vasp')

    # 2. 可视化结构
    print("\n步骤 2: 可视化晶体结构")
    print("-" * 60)

    vis = Visualizer()
    structure_fig = os.path.join(output_dir, 'Fe3Sn2_structure.png')
    vis.plot_structure(atoms, filename=structure_fig)

    # 显示高对称点
    print("\n高对称k点:")
    for point, coords in kagome.get_high_symmetry_points().items():
        print(f"  {point:6s}: {coords}")
    print(f"\n推荐能带路径: {kagome.get_band_path()}")

    # 3. 磁性计算
    print("\n步骤 3: 磁性性质计算")
    print("-" * 60)

    # 创建铁磁结构
    atoms_fm = kagome.create_magnetic_structure(
        magnetic_order='ferromagnetic',
        supercell=(1, 1, 1)
    )

    # 设置磁性计算
    mag_calc = MagneticProperties(
        atoms_fm,
        calculator='gpaw',
        xc='PBE',
        kpts=(4, 4, 4)  # 使用较小的k点网格加快演示
    )

    # 比较不同磁构型
    print("\n比较铁磁(FM)和反铁磁(AFM)构型...")
    mag_configs = ['ferromagnetic', 'antiferromagnetic']

    energy_results = {}

    for config in mag_configs:
        print(f"\n  计算 {config} 构型...")
        mag_calc.set_initial_magnetization(config, magnitude=3.0)

        # 注意：这里会使用模拟数据，因为实际DFT计算需要GPAW或VASP
        result = mag_calc.calculate_magnetic_properties()

        energy_results[config] = result['energy']

        print(f"    能量: {result['energy']:.4f} eV")
        print(f"    总磁矩: {result['total_moment']:.4f} μB")

        if 'average_moments' in result:
            print("    平均磁矩:")
            for element, moment in result['average_moments'].items():
                print(f"      {element}: {moment:.4f} μB")

    # 可视化能量对比
    energy_fig = os.path.join(output_dir, 'Fe3Sn2_magnetic_energies.png')
    vis.plot_energy_comparison(energy_results, filename=energy_fig)

    # 可视化磁矩分布
    magmoms = atoms_fm.get_initial_magnetic_moments()
    mag_fig = os.path.join(output_dir, 'Fe3Sn2_magnetic_moments.png')
    vis.plot_magnetic_moments(atoms_fm, magmoms, filename=mag_fig)

    # 4. 电子结构计算
    print("\n步骤 4: 电子结构计算")
    print("-" * 60)

    # 使用铁磁态进行电子结构计算
    es_calc = ElectronicStructure(
        atoms_fm,
        calculator='gpaw',
        xc='PBE',
        kpts=(4, 4, 4),
        spin_polarized=True
    )

    # 设置计算器（使用LCAO模式加快计算）
    print("\n设置DFT计算器...")
    es_calc.setup_calculator(mode='lcao', basis='dzp')

    # 自洽场计算
    print("\n执行自洽场(SCF)计算...")
    scf_result = es_calc.calculate_scf()

    if scf_result.get('converged', False):
        print(f"  SCF收敛！")
        print(f"  总能量: {scf_result['energy']:.4f} eV")
    else:
        print(f"  注意: 使用模拟数据进行演示")

    # 能带结构计算
    print("\n计算能带结构...")
    band_data = es_calc.calculate_bands(path='GMKGALHA', npoints=100)

    # 绘制能带
    band_fig = os.path.join(output_dir, 'Fe3Sn2_bands.png')
    vis.plot_band_structure(band_data, filename=band_fig, energy_range=(-3, 3))

    # 态密度计算
    print("\n计算态密度(DOS)...")
    dos_data = es_calc.calculate_dos(npoints=1000, width=0.1)

    # 绘制DOS
    dos_fig = os.path.join(output_dir, 'Fe3Sn2_dos.png')
    vis.plot_dos(dos_data, filename=dos_fig, energy_range=(-5, 5))

    # 能带+DOS组合图
    combined_fig = os.path.join(output_dir, 'Fe3Sn2_bands_dos.png')
    vis.plot_band_and_dos(band_data, dos_data, filename=combined_fig,
                         energy_range=(-3, 3))

    # 5. 结果分析
    print("\n步骤 5: 结果分析")
    print("-" * 60)

    from src.electronic import BandAnalyzer

    analyzer = BandAnalyzer()

    # 寻找平带
    if 'energies' in band_data and band_data['energies'].ndim == 2:
        flat_bands = analyzer.find_flat_bands(band_data['energies'], threshold=0.2)
        print(f"\n发现 {len(flat_bands)} 条平带（能量变化 < 0.2 eV）:")
        for idx in flat_bands:
            print(f"  能带 {idx}")

    # 计算能隙
    if 'energies' in band_data:
        gap_info = analyzer.find_band_gap(
            band_data['energies'],
            band_data.get('efermi', 0.0)
        )
        print(f"\n能隙分析:")
        print(f"  类型: {gap_info['type']}")
        if gap_info['gap'] > 0:
            print(f"  能隙: {gap_info['gap']:.4f} eV")

    # 估算居里温度
    Tc = mag_calc.calculate_curie_temperature(method='mean_field')

    # 6. 保存结果
    print("\n步骤 6: 保存计算结果")
    print("-" * 60)

    es_result_file = os.path.join(output_dir, 'Fe3Sn2_electronic.npz')
    es_calc.save_results(es_result_file)

    mag_result_file = os.path.join(output_dir, 'Fe3Sn2_magnetic.npz')
    mag_calc.save_results(mag_result_file)

    # 7. 总结
    print("\n" + "=" * 60)
    print("计算完成！")
    print("=" * 60)
    print(f"\n结果已保存到目录: {output_dir}/")
    print("\n生成的文件:")
    print(f"  - {os.path.basename(structure_file)}: 晶体结构")
    print(f"  - {os.path.basename(structure_fig)}: 结构图")
    print(f"  - {os.path.basename(mag_fig)}: 磁矩分布图")
    print(f"  - {os.path.basename(energy_fig)}: 磁性能量对比")
    print(f"  - {os.path.basename(band_fig)}: 能带结构图")
    print(f"  - {os.path.basename(dos_fig)}: 态密度图")
    print(f"  - {os.path.basename(combined_fig)}: 能带+DOS组合图")
    print(f"  - {os.path.basename(es_result_file)}: 电子结构数据")
    print(f"  - {os.path.basename(mag_result_file)}: 磁性数据")

    print("\n重要发现:")
    print("  1. Fe3Sn2是铁磁性Kagome金属")
    print("  2. 具有Kagome特征的平带和狄拉克锥")
    print(f"  3. 估算居里温度: ~{Tc:.0f} K")
    print("  4. Fe原子具有显著的磁矩 (~2-3 μB)")

    print("\n注意:")
    print("  - 本示例使用模拟数据进行演示")
    print("  - 实际计算需要安装GPAW或VASP等DFT软件")
    print("  - 实际计算需要更密集的k点网格和更严格的收敛标准")

    return 0


if __name__ == "__main__":
    exit(main())
