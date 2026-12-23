"""Lecture des maillages Gmsh (.msh), 2D et 3D, sans dépendre de Gmsh.

Formats : MSH 2.x (2.0 à 2.2), 4.1 et 4.2 (défaut de Gmsh 5), texte et binaire. Éléments
d'ordre 1 : triangles et quadrilatères (2D), tétraèdres, pyramides, prismes et hexaèdres
(3D), mélangés ou non. Le fichier est en 3D dès qu'il contient un élément de volume.

Frontières : groupes physiques d'arêtes (2D) ou de surfaces (3D), nom du groupe → nom de la
frontière. Tableaux NumPy de bout en bout (pas d'objet Python par élément).

    load(path)            contenu du fichier (MshFile), gardé pour l'appel suivant
    mesh_from_msh(path)   Mesh2D ou Mesh3D
    file_dim(path)        2 ou 3

Rien n'est corrigé en silence : groupes manquants, faces sans groupe, faces intérieures,
éléments retournés, nœuds inutilisés… sont signalés (avertissement) ou refusés (ValueError).
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# type Gmsh -> (dimension, nombre de sommets) : ordre 1. Même numérotation des sommets que
# VTK (et Mesh3D) pour ces éléments.
ELEMENTS = {15: (0, 1), 1: (1, 2), 2: (2, 3), 3: (2, 4), 4: (3, 4), 5: (3, 8), 6: (3, 6),
            7: (3, 5)}
# types d'ordre supérieur les plus courants, pour le message
_HIGH = {8: "arêtes à 3 nœuds", 9: "triangles à 6 nœuds", 10: "quadrilatères à 9 nœuds",
         16: "quadrilatères à 8 nœuds", 11: "tétraèdres à 10 nœuds",
         12: "hexaèdres à 27 nœuds", 17: "hexaèdres à 20 nœuds", 13: "prismes à 18 nœuds",
         18: "prismes à 15 nœuds", 14: "pyramides à 14 nœuds", 19: "pyramides à 13 nœuds",
         21: "triangles à 10 nœuds", 23: "triangles à 15 nœuds", 26: "arêtes à 4 nœuds",
         27: "arêtes à 5 nœuds", 28: "arêtes à 6 nœuds", 29: "tétraèdres à 20 nœuds",
         30: "tétraèdres à 35 nœuds"}
# caractères interdits dans un nom de fichier Windows ou Linux (wall_<frontière>.csv)
_BAD_NAME = '/\\:*?"<>|'


@dataclass
class _Run:
    """Éléments consécutifs de même type : num (n,), phys (n,) (0 : hors groupe), entity
    (n,), nodes (n, k) en numéros du fichier."""
    etype: int
    num: np.ndarray
    phys: np.ndarray
    entity: np.ndarray
    nodes: np.ndarray


@dataclass
class MshFile:
    name: str
    version: str
    binary: bool
    physical: dict = field(default_factory=dict)      # {(dim, numéro): nom}
    node_tags: np.ndarray | None = None
    coords: np.ndarray | None = None                  # (n, 3)
    runs: list = field(default_factory=list)
    several: dict = field(default_factory=dict)       # {(dim, entité): [groupes]} si ≥ 2

    def of_dim(self, dim: int) -> list:
        return [r for r in self.runs if ELEMENTS[r.etype][0] == dim]

    def n_elements(self, dim: int) -> int:
        return sum(len(r.num) for r in self.of_dim(dim))

    @property
    def dim(self) -> int:
        """3 si le fichier contient des volumes, 2 sinon ; ValueError si ni l'un ni
        l'autre, ou si les surfaces ne sont pas dans un plan z = cte (maillage de volume
        oublié)."""
        if self.of_dim(3):
            return 3
        flat = self.of_dim(2)
        if not flat:
            raise ValueError(f"{self.name} : aucun élément de surface ni de volume. Dans "
                             "Gmsh : générer le maillage (Mesh → 2D ou 3D) avant "
                             "d'enregistrer ; si des groupes physiques existent, Gmsh "
                             "n'enregistre que leurs éléments : il faut aussi un groupe "
                             "pour le domaine (Physical Surface en 2D, Physical Volume en "
                             "3D).")
        X = self.coords[_index(self, np.concatenate([r.nodes.ravel() for r in flat]))]
        ext = np.ptp(X, axis=0)
        if ext[2] > 1e-6 * ext.max():
            raise ValueError(
                f"{self.name} : seulement des surfaces, et pas dans un plan z = constante (z "
                f"de {X[:, 2].min():g} à {X[:, 2].max():g}) : le maillage de volume manque. "
                "Dans Gmsh : 1) générer le maillage 3D (Mesh → 3D, ou gmsh -3) ; 2) mettre le "
                "volume dans un groupe physique (Physical Volume(\"fluide\") = {1};) : dès "
                "qu'un groupe physique existe, Gmsh n'enregistre que les éléments des "
                "groupes. Pour un calcul 2D : dessiner la surface dans le plan z = 0.")
        return 2


# ------------------------------------------------------------------------- lecture du fichier
class _Bin:
    """Curseur de lecture binaire ; data-size : taille des entiers longs (4 ou 8 octets)."""

    def __init__(self, data: bytes, pos: int, order: str, size: int, name: str):
        self.data, self.pos, self.name = data, pos, name
        self.i4, self.f8 = np.dtype(order + "i4"), np.dtype(order + "f8")
        self.sz = np.dtype(f"{order}u{size}")

    def take(self, dtype, n: int) -> np.ndarray:
        nb = int(n) * dtype.itemsize
        if n < 0 or self.pos + nb > len(self.data):
            raise ValueError(f"{self.name} : fichier Gmsh binaire tronqué ou abîmé.")
        out = np.frombuffer(self.data, dtype, int(n), self.pos)
        self.pos += nb
        return out

    def ints(self, n: int) -> list:
        return [int(v) for v in self.take(self.i4, n)]

    def size(self) -> int:
        return int(self.take(self.sz, 1)[0])

    def line(self) -> bytes:
        j = self.data.find(b"\n", self.pos)
        if j < 0:
            raise ValueError(f"{self.name} : fichier Gmsh binaire tronqué ou abîmé.")
        out, self.pos = self.data[self.pos:j].strip(), j + 1
        return out


def _text(raw: bytes) -> str:
    """Noms des groupes : UTF-8, sinon Windows-1252 (fichier .geo ancien sous Windows)."""
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("cp1252", errors="replace")


def _numbers(raw: bytes, name: str, section: str) -> np.ndarray:
    """Tous les nombres d'une section texte. Numéros entiers exacts jusqu'à 2⁵³."""
    with warnings.catch_warnings():                # texte illisible : selon la version de
        warnings.simplefilter("error")             # NumPy, avertissement ou ValueError
        try:
            return np.fromstring(raw.decode("ascii"), dtype=float, sep=" ")
        except (ValueError, UnicodeDecodeError, DeprecationWarning):
            raise ValueError(f"{name} : section ${section} illisible (texte inattendu parmi "
                             "les nombres).") from None


def _short(name: str, section: str) -> ValueError:
    return ValueError(f"{name} : section ${section} incomplète (fichier tronqué ?).")


def _parse(path: Path) -> MshFile:
    name = path.name
    data = path.read_bytes()
    if data[:3] == b"\xef\xbb\xbf":
        data = data[3:]
    i = data.find(b"$MeshFormat")
    if i < 0:
        raise ValueError(f"{name} : pas un fichier Gmsh .msh (section $MeshFormat absente).")
    cur = _Bin(data, i, "<", 8, name)
    cur.line()
    fmt = cur.line().split()
    try:
        version, kind, size = float(fmt[0]), int(fmt[1]), int(fmt[2])
    except (IndexError, ValueError):
        raise ValueError(f"{name} : section $MeshFormat illisible.") from None
    v4 = version >= 4.0
    if not (2.0 <= version < 3.0 or version in (4.1, 4.2)):
        raise ValueError(f"{name} : format MSH {fmt[0].decode()} non lu (lus : 2.2, 4.1 et "
                         "4.2). Le réexporter depuis Gmsh : File → Export, « Version 4.1 », "
                         "ou gmsh fichier.msh -save -format msh41 -o nouveau.msh.")
    binary = kind == 1
    if binary:                                     # entier 1 : ordre des octets
        if data[cur.pos:cur.pos + 4] == b"\x00\x00\x00\x01":
            cur = _Bin(data, cur.pos, ">", size, name)
        elif size != 8:
            cur = _Bin(data, cur.pos, "<", size, name)
        cur.take(cur.i4, 1)
    msh = MshFile(name, fmt[0].decode(), binary)
    ent_phys: dict = {}
    seen = {"MeshFormat"}
    while True:
        j = data.find(b"$", cur.pos)
        if j < 0:
            break
        cur.pos = j
        head = cur.line()[1:].decode("ascii", errors="replace")
        if head.startswith("End"):
            continue
        if head in ("PartitionedEntities", "GhostElements"):
            raise ValueError(f"{name} : maillage partitionné, non lu. Dans Gmsh : Mesh → "
                             "« Unpartition », puis réexporter.")
        if binary and head in ("Entities", "Nodes", "Elements"):
            {"Entities": _bin_entities, "Nodes": _bin_nodes4 if v4 else _bin_nodes2,
             "Elements": _bin_elements4 if v4 else _bin_elements2}[head](
                cur, msh, *([ent_phys] if v4 and head != "Nodes" else []))
            seen.add(head)
            continue
        end = data.find(b"$End" + head.encode(), cur.pos)
        if end < 0:
            raise _short(name, head)
        raw = data[cur.pos:end]
        cur.pos = end + 4
        seen.add(head)
        if head == "PhysicalNames":
            for ln in _text(raw).splitlines()[1:]:
                parts = ln.split(maxsplit=2)
                if len(parts) == 3:
                    msh.physical[(int(parts[0]), abs(int(parts[1])))] = \
                        parts[2].strip().strip('"')
        elif head == "Entities":
            _txt_entities(raw, msh, ent_phys)
        elif head == "Nodes":
            (_txt_nodes4 if v4 else _txt_nodes2)(_numbers(raw, name, head), msh)
        elif head == "Elements":
            if v4:
                _txt_elements4(_numbers(raw, name, head), msh, ent_phys)
            else:
                _txt_elements2(_numbers(raw, name, head), msh)
    missing = [k for k in ("Nodes", "Elements") if k not in seen]
    if missing:
        raise ValueError(f"{name} : section(s) Gmsh {', '.join(missing)} absente(s) "
                         "(fichier incomplet ou tronqué).")
    if not v4:
        _drop_repeated_groups(msh)
    return msh


def _set_entity(msh, ent_phys, dim, tag, groups):
    """Groupes physiques d'une entité (numéro < 0 : orientation inverse, sans objet ici)."""
    groups = [abs(int(g)) for g in groups]
    ent_phys[(dim, tag)] = groups[0] if groups else 0
    if len(groups) > 1:
        msh.several[(dim, tag)] = groups


def _txt_entities(raw, msh, ent_phys):
    lines = raw.split(b"\n")
    try:
        counts = [int(x) for x in lines[0].split()]
        row = 1
        for dim, cnt in enumerate(counts):
            k = 4 if dim == 0 else 7
            for _ in range(cnt):
                v = lines[row].split()
                row += 1
                nph = int(v[k])
                _set_entity(msh, ent_phys, dim, int(v[0]), v[k + 1:k + 1 + nph])
    except (IndexError, ValueError):
        raise _short(msh.name, "Entities") from None


def _bin_entities(cur, msh, ent_phys):
    counts = [cur.size() for _ in range(4)]
    for dim, cnt in enumerate(counts):
        for _ in range(cnt):
            tag = cur.ints(1)[0]
            cur.take(cur.f8, 3 if dim == 0 else 6)
            _set_entity(msh, ent_phys, dim, tag, cur.ints(cur.size()))
            if dim > 0:
                cur.ints(cur.size())                # entités du bord
                if msh.version == "4.2":            # entités incluses : (dim, numéro)
                    cur.ints(2 * cur.size())


def _txt_nodes2(v, msh):
    n = int(v[0]) if len(v) else 0
    if len(v) < 1 + 4 * n:
        raise _short(msh.name, "Nodes")
    a = v[1:1 + 4 * n].reshape(n, 4)
    msh.node_tags, msh.coords = a[:, 0].astype(np.int64), a[:, 1:].copy()


def _bin_nodes2(cur, msh):
    n = int(cur.line())
    rec = np.dtype([("t", cur.i4), ("x", cur.f8, 3)])
    a = cur.take(rec, n)
    msh.node_tags = a["t"].astype(np.int64)
    msh.coords = a["x"].astype(float).reshape(n, 3)


def _txt_nodes4(v, msh):
    p, tags, xyz = 4, [], []
    for _ in range(int(v[0]) if len(v) else 0):
        if len(v) < p + 4:
            raise _short(msh.name, "Nodes")
        dim, _, param, n = (int(x) for x in v[p:p + 4])
        p += 4
        w = 3 + (dim if param else 0)
        if len(v) < p + n * (1 + w):
            raise _short(msh.name, "Nodes")
        tags.append(v[p:p + n].astype(np.int64))
        xyz.append(v[p + n:p + n * (1 + w)].reshape(n, w)[:, :3])
        p += n * (1 + w)
    msh.node_tags = np.concatenate(tags) if tags else np.zeros(0, np.int64)
    msh.coords = np.vstack(xyz) if xyz else np.zeros((0, 3))


def _bin_nodes4(cur, msh):
    tags, xyz = [np.zeros(0, np.int64)], [np.zeros((0, 3))]
    nb = [cur.size() for _ in range(4)][0]
    for _ in range(nb):
        dim, _, param = cur.ints(3)
        n = cur.size()
        w = 3 + (dim if param else 0)
        tags.append(cur.take(cur.sz, n).astype(np.int64))
        xyz.append(cur.take(cur.f8, n * w).reshape(n, w)[:, :3].astype(float))
    msh.node_tags, msh.coords = np.concatenate(tags), np.vstack(xyz)


def _known(etype: int, msh) -> int:
    """Nombre de sommets d'un type d'élément ; ValueError si l'ordre est > 1."""
    if etype not in ELEMENTS:
        what = _HIGH.get(etype)
        raise ValueError(
            f"{msh.name} : éléments d'ordre 2 ou plus ({what}), non lus : microrans utilise "
            "des éléments à faces planes (ordre 1). Dans Gmsh : Mesh → « Set order 1 » "
            "(Mesh.ElementOrder = 1;), puis réexporter." if what else
            f"{msh.name} : éléments Gmsh de type {etype} non lus (lus : triangles, "
            "quadrilatères, tétraèdres, pyramides, prismes, hexaèdres d'ordre 1 ; "
            "Mesh.ElementOrder = 1;).")
    return ELEMENTS[etype][1]


def _txt_elements4(v, msh, ent_phys):
    p = 4
    for _ in range(int(v[0]) if len(v) else 0):
        if len(v) < p + 4:
            raise _short(msh.name, "Elements")
        dim, ent, etype, n = (int(x) for x in v[p:p + 4])
        p += 4
        k = 1 + _known(etype, msh)
        if len(v) < p + n * k:
            raise _short(msh.name, "Elements")
        _add_run(msh, etype, v[p:p + n * k].reshape(n, k).astype(np.int64), dim, ent, ent_phys)
        p += n * k


def _bin_elements4(cur, msh, ent_phys):
    nb = [cur.size() for _ in range(4)][0]
    for _ in range(nb):
        dim, ent, etype = cur.ints(3)
        n = cur.size()
        k = 1 + _known(etype, msh)
        _add_run(msh, etype, cur.take(cur.sz, n * k).reshape(n, k).astype(np.int64), dim, ent,
                 ent_phys)


def _add_run(msh, etype, a, dim, ent, ent_phys):
    n = len(a)
    msh.runs.append(_Run(etype, a[:, 0], np.full(n, ent_phys.get((dim, ent), 0)),
                         np.full(n, ent), a[:, 1:]))


def _txt_elements2(v, msh):
    """MSH 2.x texte : lignes « numéro type nb_tags tags… sommets… », lues par paquets de
    lignes consécutives de même type et de même nombre de tags."""
    n, p, done = (int(v[0]) if len(v) else 0), 1, 0
    while done < n:
        if len(v) < p + 3:
            raise _short(msh.name, "Elements")
        etype, nt = int(v[p + 1]), int(v[p + 2])
        w = 3 + nt + _known(etype, msh)
        run, size = 0, 256                         # paquets doublés tant que le type dure
        while True:
            m = min(size, n - done - run, (len(v) - p) // w - run)
            if m <= 0:
                break
            a = v[p + run * w:p + (run + m) * w].reshape(m, w)
            bad = np.nonzero((a[:, 1] != etype) | (a[:, 2] != nt))[0]
            run += int(bad[0]) if len(bad) else m
            if len(bad):
                break
            size *= 2
        if not run:
            raise _short(msh.name, "Elements")
        a = v[p:p + run * w].reshape(run, w).astype(np.int64)
        _add_run2(msh, etype, nt, a[:, 0], a[:, 3:])
        p += run * w
        done += run


def _bin_elements2(cur, msh):
    n, done, last = int(cur.line()), 0, None
    parts: list = []

    def flush():
        if parts:
            _add_run2(msh, last[0], last[1], *(lambda a: (a[:, 0], a[:, 1:]))(
                np.vstack(parts).astype(np.int64)))
            parts.clear()
    while done < n:
        etype, m, nt = cur.ints(3)                 # paquet de m éléments (souvent 1)
        w = 1 + nt + _known(etype, msh)
        if m < 1:
            raise _short(msh.name, "Elements")
        if last != (etype, nt):
            flush()
            last = (etype, nt)
        parts.append(cur.take(cur.i4, m * w).reshape(m, w))
        done += m
    flush()


def _add_run2(msh, etype, nt, num, rest):
    zero = np.zeros(len(num), np.int64)
    msh.runs.append(_Run(etype, num, np.abs(rest[:, 0]) if nt > 0 else zero,
                         rest[:, 1] if nt > 1 else zero, rest[:, nt:]))


def _drop_repeated_groups(msh):
    """MSH 2.2 : un élément d'une entité dans k groupes physiques est écrit k fois (volumes en
    double : « maillage non manifold »). Une seule copie gardée, celle du premier groupe."""
    groups: dict = {}
    for r in msh.runs:
        d = ELEMENTS[r.etype][0]
        if d >= 1 and len(r.num):
            for e, g in np.unique(np.column_stack([r.entity, r.phys]), axis=0).tolist():
                if e:
                    groups.setdefault((d, e), set()).add(g)
    msh.several = {k: sorted(g) for k, g in groups.items() if len(g) > 1}
    for r in msh.runs if msh.several else []:
        d = ELEMENTS[r.etype][0]
        keep = np.ones(len(r.num), dtype=bool)
        for (dd, e), g in msh.several.items():
            if dd == d:
                keep &= (r.entity != e) | (r.phys == g[0])
        r.num, r.phys, r.entity, r.nodes = (a[keep] for a in (r.num, r.phys, r.entity,
                                                              r.nodes))
    msh.runs = [r for r in msh.runs if len(r.num)]


# dernier fichier lu : la vérification du cas (dimension) et le maillage le lisent une fois
_last: tuple | None = None
_dims: dict = {}


def _stamp(path: Path):
    st = path.stat()
    return str(path.resolve()), st.st_mtime_ns, st.st_size


def load(path) -> MshFile:
    """Contenu du fichier ; relu seulement s'il a changé."""
    global _last
    path = Path(path)
    key = _stamp(path)
    last = _last                                  # une seule lecture : fils de l'interface
    if last is not None and last[0] == key:
        return last[1]
    msh = _parse(path)
    _last = (key, msh)
    return msh


def _forget():
    global _last
    _last = None


def file_info(path) -> tuple:
    """(dimension 2 ou 3, nombre de cellules) d'un fichier .msh ; ValueError s'il est
    illisible. Réponse gardée tant que le fichier ne change pas."""
    path = Path(path)
    key = _stamp(path)
    if key not in _dims:
        msh = load(path)
        _dims[key] = msh.dim, msh.n_elements(msh.dim)
    return _dims[key]


def file_dim(path) -> int:
    """Dimension (2 ou 3) du maillage d'un fichier .msh ou .su2."""
    if Path(path).suffix.lower() != ".msh":
        return 2                                  # .su2 : 3D refusé à la lecture (io.py)
    return file_info(path)[0]


# ------------------------------------------------------------------------- construction
def _index(msh: MshFile, nodes: np.ndarray) -> np.ndarray:
    """Numéros de nœuds du fichier → lignes de coords."""
    tags = msh.node_tags
    if not len(tags):
        raise ValueError(f"{msh.name} : aucun nœud dans le fichier.")
    top = int(tags.max())
    if int(tags.min()) >= 0 and top <= 4 * len(tags) + 1000:
        lut = np.full(top + 1, -1, dtype=np.int64)
        lut[tags] = np.arange(len(tags))
        out = np.where((nodes >= 0) & (nodes <= top), lut[np.clip(nodes, 0, top)], -1)
    else:                                         # numérotation à trous : table trop grande
        order = np.argsort(tags)
        pos = np.minimum(np.searchsorted(tags[order], nodes), len(tags) - 1)
        out = np.where(tags[order][pos] == nodes, order[pos], -1)
    if np.any(out < 0):
        bad = int(np.asarray(nodes)[out < 0].ravel()[0])
        raise ValueError(f"{msh.name} : un élément utilise le nœud {bad}, absent de la section "
                         "$Nodes (fichier abîmé).")
    return out


def _xyz(p) -> str:
    return "(" + ", ".join(f"{c:.4g}" for c in p) + ")"


def _group(msh, dim, tag) -> str:
    return msh.physical.get((dim, int(tag)), f"patch{int(tag)}")


def _several_groups(msh, dim, what, warn):
    for (d, e), g in msh.several.items():
        if d == dim:
            names = [f"« {_group(msh, d, t)} »" for t in g]
            warn(f"{what} n° {e} dans {len(g)} groupes physiques ({', '.join(names)}) : "
                 f"{names[0]} retenu (une seule frontière par face).")


def mesh_from_msh(path, patch_types: dict | None = None, scale: float = 1.0):
    """Mesh2D ou Mesh3D du fichier ; scale : facteur appliqué aux coordonnées (0.001 : fichier
    en mm)."""
    msh = load(path)
    try:
        if msh.dim == 3:
            return _build_3d(msh, patch_types, scale)
        return _build_2d(msh, patch_types, scale)
    finally:
        _forget()                                 # mémoire rendue pour le calcul


def _scaled(X, scale):
    return X if scale == 1.0 else X * float(scale)


def _build_2d(msh, patch_types, scale):
    from .mesh import Mesh2D

    def warn(text):
        warnings.warn(f"{msh.name} : {text}", stacklevel=5)
    _several_groups(msh, 1, "ligne", warn)
    cells, boundary = [], {}
    for r in msh.of_dim(2):
        cells.append(_index(msh, r.nodes))
    used = np.unique(np.concatenate([c.ravel() for c in cells]))
    remap = np.full(len(msh.coords), -1, dtype=np.int64)
    remap[used] = np.arange(len(used))
    for r in msh.of_dim(1):
        e = remap[_index(msh, r.nodes)]
        _, first = np.unique(r.phys, return_index=True)
        for tag in r.phys[np.sort(first)]:        # ordre d'apparition dans le fichier
            boundary.setdefault(_group(msh, 1, tag), []).append(e[r.phys == tag])
    return Mesh2D(_scaled(msh.coords[used, :2], scale), [row for c in cells for row in remap[c]],
                  {k: np.vstack(v) for k, v in boundary.items()}, patch_types)


# base (indices, sens trigonométrique vu du sommet ou de la face opposée), sommets opposés,
# permutation qui retourne l'élément
_ORIENT = {4: ((0, 1, 2), (3,), (0, 2, 1, 3)),
           5: ((0, 1, 2, 3), (4,), (0, 3, 2, 1, 4)),
           6: ((0, 1, 2), (3, 4, 5), (3, 4, 5, 0, 1, 2)),
           8: ((0, 1, 2, 3), (4, 5, 6, 7), (4, 5, 6, 7, 0, 1, 2, 3))}


def _orient(msh, X, c, num):
    """(sommets réorientés, nombre d'éléments retournés) ; ValueError si volume nul."""
    base, opp, flip = _ORIENT[c.shape[1]]
    B = [X[c[:, i]] for i in base]
    nrm = (np.cross(B[1] - B[0], B[2] - B[0]) if len(base) == 3
           else 0.5 * np.cross(B[2] - B[0], B[3] - B[1]))
    d = sum(X[c[:, i]] for i in opp) / len(opp) - sum(B) / len(B)
    vol = np.sum(nrm * d, axis=1)                 # ∝ volume (signe : orientation)
    P = X[c]
    size = np.max(P.max(axis=1) - P.min(axis=1), axis=1)
    flat = np.abs(vol) <= 1e-13 * size ** 3
    if np.any(flat):
        i = int(np.nonzero(flat)[0][0])
        raise ValueError(f"{msh.name} : {int(flat.sum())} élément(s) de volume nul (aplatis) ; "
                         f"le premier : n° {int(num[i])}, vers {_xyz(P[i].mean(axis=0))}. Dans "
                         "Gmsh : Mesh → « Optimize 3D », ou revoir les tailles de maille à "
                         "cet endroit.")
    neg = vol < 0
    if np.any(neg):
        c = c.copy()
        c[neg] = c[neg][:, list(flip)]
    return c, int(neg.sum())


def _face_groups(msh, warn) -> dict:
    """{frontière: faces (n, 4) en lignes de coords, −1 pour les triangles} ; faces hors groupe :
    « surface<numéro de la surface Gmsh> »."""
    out: dict = {}
    free: dict = {}
    grouped = False
    for r in msh.of_dim(2):
        f = _index(msh, r.nodes)
        if f.shape[1] == 3:
            f = np.column_stack([f, np.full(len(f), -1)])
        for tag in np.unique(r.phys):
            sel = r.phys == tag
            if tag:
                grouped = True
                out.setdefault(_group(msh, 2, tag), []).append(f[sel])
            else:
                for e in np.unique(r.entity[sel]):
                    free.setdefault(f"surface{int(e)}", []).append(f[sel & (r.entity == e)])
    if not out and not free:
        raise ValueError(
            f"{msh.name} : aucun groupe physique de surface (Physical Surface) : les frontières "
            "(entrée, sortie, parois) n'ont pas de nom et leurs faces ne sont pas dans le "
            "fichier. Dans Gmsh : Geometry → Physical groups → Add → Surface, ou dans le "
            "fichier .geo : Physical Surface(\"entree\") = {1};  un groupe par frontière, puis "
            "mailler et enregistrer à nouveau.")
    if not grouped:
        warn(f"aucun groupe physique de surface : {len(free)} frontière(s) nommée(s) par le "
             f"numéro de la surface dans Gmsh ({', '.join(list(free)[:6])}"
             f"{'…' if len(free) > 6 else ''}). Pour des noms clairs : Physical "
             "Surface(\"entree\") = {1}; dans le .geo.")
    for k, v in free.items():
        out.setdefault(k, []).extend(v)
    return {k: np.vstack(v) for k, v in out.items()}


def _build_3d(msh, patch_types, scale):
    from ..mesh3d.mesh import Mesh3D

    def warn(text):
        warnings.warn(f"{msh.name} : {text}", stacklevel=5)
    X = _scaled(msh.coords, scale)
    vols = msh.of_dim(3)
    names = sorted({_group(msh, 3, t) for r in vols for t in np.unique(r.phys) if t})
    if len(names) > 1:
        warn(f"{len(names)} groupes physiques de volume ({', '.join(f'« {n} »' for n in names)})"
             " : tous calculés comme un seul fluide (pas de zone solide). Pour n'en garder "
             "qu'un : retirer les autres groupes de volume dans Gmsh.")
    _several_groups(msh, 2, "surface", warn)
    # une table par type d'élément, dans l'ordre du fichier
    by_type: dict = {}
    for r in vols:
        by_type.setdefault(r.nodes.shape[1], []).append(r)
    cells, turned = [], 0
    for runs in by_type.values():
        c = np.vstack([_index(msh, r.nodes) for r in runs])
        c, n = _orient(msh, X, c, np.concatenate([r.num for r in runs]))
        cells.append(c)
        turned += n
    if turned:
        warn(f"{turned} élément(s) de volume retourné(s) (volume négatif) : réorientés, sans "
             "effet sur le calcul.")
    faces = _face_groups(msh, warn)
    for k in faces:
        if any(ch in _BAD_NAME for ch in k) or k in (".", ".."):
            raise ValueError(f"{msh.name} : groupe physique « {k} » : caractère interdit dans un "
                             f"nom de fichier ({' '.join(_BAD_NAME)}) ; le renommer dans Gmsh "
                             "(les résultats par frontière portent son nom).")
    used = np.zeros(len(X), dtype=bool)
    for c in cells:
        used[c.ravel()] = True
    if not used.all():
        warn(f"{int((~used).sum())} nœud(s) sans élément de volume (points de construction, "
             "surfaces isolées) : ignorés, sans effet sur le calcul.")
    # faces dont un sommet n'est dans aucune cellule : hors du volume maillé
    out_of_mesh = {}
    for k, f in list(faces.items()):
        ok = np.all(used[np.maximum(f, 0)] | (f < 0), axis=1)
        if not ok.all():
            out_of_mesh[k] = int((~ok).sum())
            faces[k] = f[ok]
    remap = np.cumsum(used) - 1
    cells = [remap[c] for c in cells]
    boundary = {k: np.where(f >= 0, remap[np.maximum(f, 0)], -1) for k, f in faces.items()}
    mesh = Mesh3D(X[used], cells, boundary, patch_types,
                  default_hint=" : surfaces absentes des groupes physiques. Les ajouter à un "
                               "groupe (Physical Surface) dans Gmsh, ou donner leur condition "
                               "dans [boundary.defaultFaces].")
    unmatched = dict(mesh.unmatched_faces)
    for k, n in out_of_mesh.items():
        i, o = unmatched.get(k, (0, 0))
        unmatched[k] = (i, o + n)
    for k, (inside, outside) in unmatched.items():
        if inside and k.startswith("surface") and k not in msh.physical.values():
            continue                              # surface intérieure hors groupe : normal
        if inside:
            warn(f"groupe « {k} » : {inside} face(s) à l'intérieur du fluide (entre deux "
                 "cellules), ignorées : le fluide les traverse. Une paroi mince doit avoir une "
                 "épaisseur dans la géométrie.")
        if outside:
            warn(f"groupe « {k} » : {outside} face(s) qui ne bordent aucun élément de volume, "
                 "ignorées.")
    _check_connected(msh, mesh)
    return mesh


def _check_connected(msh, mesh):
    """Volumes voisins maillés séparément (nœuds non partagés) : la face commune serait une
    paroi invisible, et la pression indéterminée dans un morceau fermé."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    P, N, nc = mesh.owner[:mesh.n_internal], mesh.neighbour, mesh.n_cells
    n, lab = connected_components(coo_matrix((np.ones(len(P), np.int8), (P, N)), (nc, nc)),
                                  directed=False)
    if n == 1:
        return
    size = np.bincount(lab)
    big = np.argsort(-size)[:4]
    where = ", ".join(f"{size[k]} cellules vers "
                      f"{_xyz(mesh.cell_centers[lab == k].mean(axis=0))}" for k in big)
    raise ValueError(
        f"{msh.name} : maillage en {n} morceaux sans face commune ({where}"
        f"{'…' if n > 4 else ''}). Volumes qui se touchent mais maillés séparément : dans "
        "Gmsh, écrire « Coherence; » (ou BooleanFragments) avant de mailler, pour qu'ils "
        "partagent leurs surfaces. Volumes vraiment séparés : un calcul par volume.")
