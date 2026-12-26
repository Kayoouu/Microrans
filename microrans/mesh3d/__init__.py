"""Maillages 3D volumes finis : hexaèdres (et prismes, tétraèdres, pyramides), pavé
structuré, extrusion d'un maillage 2D, trou rond avec sa chambre d'alimentation."""
from .generators import box_mesh, extrude
from .hole import hole_mesh
from .mesh import Mesh3D

__all__ = ["Mesh3D", "box_mesh", "extrude", "hole_mesh"]
