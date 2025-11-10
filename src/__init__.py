"""
Kagome晶格材料第一性原理计算包

这个包提供了计算Kagome晶格材料电子结构和磁性特征的工具。
"""

__version__ = '1.0.0'
__author__ = 'DFR-Kagome Team'

from .structure import KagomeLattice
from .electronic import ElectronicStructure
from .magnetic import MagneticProperties
from .visualization import Visualizer

__all__ = [
    'KagomeLattice',
    'ElectronicStructure',
    'MagneticProperties',
    'Visualizer',
]
