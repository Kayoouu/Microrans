"""Petits maillages de référence écrits par Gmsh, lus par tests/test_gmsh3d.py.

Gmsh n'est pas une dépendance de microrans : ce script sert seulement à refaire les fichiers.
Avec un environnement Python à part (Gmsh 5.0.0 pour les fichiers versionnés) :

    python -m venv /tmp/venv_gmsh && /tmp/venv_gmsh/bin/pip install gmsh
    /tmp/venv_gmsh/bin/python tests/donnees/generer_gmsh.py
"""
from pathlib import Path

import gmsh

ICI = Path(__file__).resolve().parent
m, opt = gmsh.model, gmsh.option.setNumber


def ecrire(nom, version, binaire):
    opt("Mesh.MshFileVersion", version)
    opt("Mesh.Binary", binaire)
    gmsh.write(str(ICI / f"{nom}.msh"))


def cotes(boites):
    """Surfaces extérieures d'un pavé [0, 1]³ repérées par leur côté."""
    out = {}
    for d, s in m.getBoundary([(3, b) for b in boites], combined=True, oriented=False):
        c = m.occ.getCenterOfMass(d, s)
        for a in range(3):
            for v in (0, 1):
                if abs(c[a] - v) < 1e-9:
                    out.setdefault("xyz"[a] + str(v), []).append(s)
    return out


def groupes(cote, volumes):
    m.addPhysicalGroup(2, cote["x0"], name="entrée")
    m.addPhysicalGroup(2, cote["x1"], name="sortie")
    m.addPhysicalGroup(2, [s for k in ("y0", "y1", "z0", "z1") for s in cote[k]], name="parois")
    m.addPhysicalGroup(3, volumes, name="fluide")


def taille(h):
    opt("Mesh.MeshSizeMin", h)
    opt("Mesh.MeshSizeMax", h)


gmsh.initialize()
opt("General.Verbosity", 1)
# 1. cube de tétraèdres, six écritures du même maillage
m.add("cube")
b = m.occ.addBox(0, 0, 0, 1, 1, 1)
m.occ.synchronize()
groupes(cotes([b]), [b])
taille(0.8)
m.mesh.generate(3)
for v in (2.2, 4.1, 4.2):
    for binaire in (0, 1):
        ecrire(f"cube_{str(v).replace('.', '')}_{'binaire' if binaire else 'texte'}", v, binaire)
# 2. x < 0.4 : hexaèdres ; 0.4 < x < 1, z < 0.5 : tétraèdres (pyramides à l'interface) ;
#    0.4 < x < 1, z > 0.5 : prismes (extrusion)
gmsh.clear()
m.add("mixte")
opt("Mesh.MeshSizeExtendFromBoundary", 1)
taille(0.5)
t = m.occ.addBox(0.4, 0, 0, 0.6, 1, 0.5)
h = m.occ.addBox(0, 0, 0, 0.4, 1, 0.5)
m.occ.fragment([(3, t)], [(3, h)])
m.occ.synchronize()
haut = [s for d, s in m.getEntities(2) if abs(m.occ.getCenterOfMass(2, s)[2] - 0.5) < 1e-9]
ext = m.occ.extrude([(2, s) for s in haut], 0, 0, 0.5, numElements=[2], recombine=True)
m.occ.synchronize()
vols = [v for _, v in m.getEntities(3)]
bas_h = [v for v in vols if m.occ.getCenterOfMass(3, v)[0] < 0.4 and
         m.occ.getCenterOfMass(3, v)[2] < 0.5]
for d, c in m.getBoundary(m.getBoundary([(3, bas_h[0])], oriented=False), combined=False,
                          oriented=False):
    m.mesh.setTransfiniteCurve(c, 3)
for d, s in m.getBoundary([(3, bas_h[0])], oriented=False):
    m.mesh.setTransfiniteSurface(s)
    m.mesh.setRecombine(2, s)
m.mesh.setTransfiniteVolume(bas_h[0])
groupes(cotes(vols), vols)
m.mesh.generate(3)
ecrire("mixte_41_texte", 4.1, 0)
print({gmsh.model.mesh.getElementProperties(int(t))[0]: len(e)
       for t, e in zip(*m.mesh.getElements(3)[:2])})
# 3. 2D : triangles et quadrilatères, binaire
gmsh.clear()
m.add("plan")
r = m.occ.addRectangle(0, 0, 0, 1, 1)
q = m.occ.addRectangle(1, 0, 0, 1, 1)
m.occ.fragment([(2, r)], [(2, q)])
m.occ.synchronize()
taille(0.5)
m.mesh.setRecombine(2, q)
for d, c in m.getBoundary([(2, q)], oriented=False):
    m.mesh.setTransfiniteCurve(c, 3)
m.mesh.setTransfiniteSurface(q)
bord = {}
for d, c in m.getBoundary(m.getEntities(2), combined=True, oriented=False):
    x = m.occ.getCenterOfMass(1, c)[0]
    bord.setdefault("entrée" if x < 1e-9 else "sortie" if x > 2 - 1e-9 else "parois", []).append(c)
for nom, c in bord.items():
    m.addPhysicalGroup(1, c, name=nom)
m.addPhysicalGroup(2, [r, q], name="fluide")
m.mesh.generate(2)
for v in (2.2, 4.2):
    ecrire(f"plan_{str(v).replace('.', '')}_binaire", v, 1)
gmsh.finalize()
