"""Échantillonnage des champs : sondes (points de suivi), profils le long d'une ligne,
moyennes temporelles (moyenne et écart-type des fluctuations) en instationnaire.

Valeur en un point : cellule qui le contient, puis reconstruction linéaire
φ_P + ∇φ_P·(x − x_P) avec le gradient de Green-Gauss du solveur (ordre 2, cohérent avec
les volumes finis ; valeurs de paroi respectées à l'ordre 2, sauf avec une loi de paroi : la
vitesse reconstruite SUR la paroi n'y est pas nulle, 0.25 |U|max en médiane sur l'exemple
plaque_plane_loi_de_paroi). Point sur une face, une arête
ou un sommet : moyenne des cellules qui le contiennent (Cells). Points hors du domaine (dans
un corps, hors maillage) : NaN.
"""
from __future__ import annotations

import re

import numpy as np


_DECIMAL_COMMA = re.compile(r"^[+-]?(\d+(,\d*)?|,\d+)([eE][+-]?\d+)?$")


def _point_values(text: str, dim: int) -> list:
    """Un point « x y » : virgule décimale acceptée quand les coordonnées sont séparées
    par des espaces (« 0,25 0,75 », U16) ; sinon la virgule sépare (« 0.25, 0.75 »)."""
    mots = text.split()
    if (len(mots) == dim and any("," in m for m in mots)
            and all(_DECIMAL_COMMA.match(m) for m in mots)):
        return [float(m.replace(",", ".")) for m in mots]
    try:
        return [float(v) for v in text.replace(",", " ").split()]
    except ValueError:
        raise ValueError(f"Points invalides : « {text.strip()} » n'est pas une liste de "
                         "nombres.") from None


def parse_points(spec, dim: int = 2) -> np.ndarray:
    """[[x, y], ...] ou « x y ; x y » / « x, y ; x, y » (3D : x y z)."""
    if spec is None:
        return np.zeros((0, dim))
    if isinstance(spec, str):
        pts = [_point_values(p, dim) for p in spec.split(";") if p.strip()]
    else:
        pts = [[float(v) for v in p] for p in spec]
    if any(len(p) != dim for p in pts):
        raise ValueError(f"Points invalides : {spec!r} (attendu : "
                         + ("x y ; x y …)" if dim == 2 else "x y z ; x y z … en 3D)"))
    return np.asarray(pts, float).reshape(-1, dim)


def locate(mesh, pts, k: int = 12) -> np.ndarray:
    """Indice de la cellule contenant chaque point (−1 si aucune)."""
    from scipy.spatial import cKDTree
    dim = getattr(mesh, "dim", 2)
    pts = np.asarray(pts, float).reshape(-1, dim)
    if not len(pts):
        return np.zeros(0, dtype=int)
    k = min(k, mesh.n_cells)
    _, cand = cKDTree(mesh.cell_centers).query(pts, k=k)
    cand = cand.reshape(len(pts), k)
    out = -np.ones(len(pts), dtype=int)
    P = mesh.points
    cn, nv = mesh.cell_nodes, mesh.cell_nv
    for j in range(k):
        todo = out < 0
        if not todo.any():
            break
        c = cand[todo, j]
        inside = (_inside(P, cn[c], nv[c], pts[todo]) if dim == 2
                  else _inside3d(P, cn[c], nv[c], pts[todo]))
        idx = np.nonzero(todo)[0][inside]
        out[idx] = c[inside]
    # mailles allongées à côté de mailles plus étroites : la cellule contenante peut ne pas
    # être parmi les k centres les plus proches (sans cela, points intérieurs déclarés hors
    # du domaine) → boîtes englobantes
    left = np.nonzero(out < 0)[0]
    if len(left):
        lo, hi = _boxes(mesh)
        near = np.nonzero(np.all((lo <= pts[left].max(axis=0))
                                 & (hi >= pts[left].min(axis=0)), axis=1))[0]
        lo, hi = lo[near], hi[near]
        for i in left:
            c = near[np.all((lo <= pts[i]) & (pts[i] <= hi), axis=1)]
            x = np.broadcast_to(pts[i], (len(c), dim))
            c = c[_inside(P, cn[c], nv[c], x) if dim == 2 else _inside3d(P, cn[c], nv[c], x)]
            if len(c):
                out[i] = c[0]
    return out


def _boxes(mesh):
    """Coins (min, max) de la boîte englobante de chaque cellule, à 1e-9 près."""
    P, cn, nv = mesh.points, mesh.cell_nodes, mesh.cell_nv
    lo = P[cn[:, 0]]
    hi = lo.copy()
    for j in range(1, cn.shape[1]):
        q = P[np.where(j < nv, cn[:, j], cn[:, 0])]
        lo, hi = np.minimum(lo, q), np.maximum(hi, q)
    e = 1e-9 * (hi - lo).max(axis=1)[:, None]
    return lo - e, hi + e


def containing(mesh, pts, cell):
    """Toutes les cellules qui contiennent chaque point : (indices de points, indices de
    cellules), à 1e-9 près de la taille de maille. cell : résultat de locate (−1 : point
    ignoré). Candidates : les cellules qui ont un sommet commun avec cell."""
    dim = getattr(mesh, "dim", 2)
    P, cn, nv = mesh.points, mesh.cell_nodes, mesh.cell_nv
    ip = np.nonzero(cell >= 0)[0]
    c0 = cell[ip]
    if not len(ip):
        return ip, c0
    valid = np.arange(cn.shape[1])[None, :] < nv[:, None]
    # sommet → cellules, sur les seules cellules voisines de celles des points
    mark = np.zeros(len(P), dtype=bool)
    mark[cn[c0][valid[c0]]] = True
    row, col = np.nonzero(valid & mark[np.where(valid, cn, 0)])
    node = cn[row, col]
    order = np.argsort(node, kind="stable")
    row, node = row[order], node[order]
    r, col = np.nonzero(valid[c0])
    v = cn[c0[r], col]
    first = np.searchsorted(node, v, "left")
    n = np.searchsorted(node, v, "right") - first
    k = np.repeat(np.arange(len(v)), n)
    c = row[np.arange(len(k)) - np.repeat(np.cumsum(n) - n, n) + first[k]]
    pairs = np.unique(ip[r[k]] * np.int64(mesh.n_cells) + c)
    i, c = pairs // mesh.n_cells, pairs % mesh.n_cells
    ok = (_inside(P, cn[c], nv[c], pts[i], 1e-9) if dim == 2
          else _inside3d(P, cn[c], nv[c], pts[i]))
    return i[ok], c[ok]


def _inside3d(P, cn, nv, x):
    """Point dans la cellule 3D : du côté intérieur de chacune de ses faces (plan moyen de
    la face, normale sortante), tolérance relative 1e-9 (point sur une face : accepté)."""
    from ..mesh3d.mesh import CELL_FACES, face_geometry
    ok = np.zeros(len(cn), dtype=bool)
    for k, faces in CELL_FACES.items():
        sel = np.nonzero(nv == k)[0]
        if not len(sel):
            continue
        arr = cn[sel, :k]
        cc = P[arr].mean(axis=1)
        good = np.ones(len(sel), dtype=bool)
        for f in faces:
            fn = -np.ones((len(sel), 4), dtype=np.int64)
            fn[:, :len(f)] = arr[:, list(f)]
            fc, S = face_geometry(P, fn)
            S = S * np.sign(np.sum(S * (fc - cc), axis=1))[:, None]        # sortante
            magS = np.linalg.norm(S, axis=1)
            good &= np.sum((x[sel] - fc) * S, axis=1) <= 1e-9 * magS ** 1.5
        ok[sel] = good
    return ok


def _inside(P, cn, nv, x, tol=1e-12):
    """Point dans le polygone (orienté trigonométrique, convexe ou non) : nombre
    d'enroulement non nul, tolérance aux arêtes (tol × longueur de l'arête)."""
    m = cn.shape[1]
    idx = np.arange(m)[None, :]
    valid = idx < nv[:, None]
    nxt = np.where(idx + 1 < nv[:, None], idx + 1, 0)
    rows = np.arange(len(cn))[:, None]
    a = P[np.where(valid, cn, 0)]
    b = P[np.where(valid, cn[rows, nxt], 0)]
    ax, ay = a[..., 0] - x[:, None, 0], a[..., 1] - x[:, None, 1]
    bx, by = b[..., 0] - x[:, None, 0], b[..., 1] - x[:, None, 1]
    cross = ax * by - ay * bx
    scale = np.hypot(b[..., 0] - a[..., 0], b[..., 1] - a[..., 1])
    up = (ay <= 0) & (by > 0) & (cross > 0)
    down = (ay > 0) & (by <= 0) & (cross < 0)
    wind = np.sum(np.where(valid, up.astype(int) - down.astype(int), 0), axis=1)
    on_edge = np.any(valid & (np.abs(cross) <= tol * scale ** 2 + 1e-300)
                     & (ax * bx + ay * by <= tol * scale ** 2), axis=1)
    return (wind != 0) | on_edge


class Cells:
    """Cellules qui contiennent des points fixes, et reconstruction en ces points.

    Une ligne posée sur des faces (symétrie d'un maillage à nombre pair de mailles, bord
    d'une zone poreuse) appartient à deux cellules, ou quatre et plus aux sommets : chacune
    donne une valeur différente en O(h²). N'en garder qu'une rendait le choix arbitraire
    (arrondi) : profil en dents de scie (filtre poreux 160 × 24, x = 3 : sauts de 8 % de
    |U|max) et vitesse normale non nulle sur un plan de symétrie. Ici : leur moyenne. Hors
    des faces, une seule cellule : valeur inchangée."""

    def __init__(self, mesh, pts):
        self.mesh = mesh
        self.pts = np.asarray(pts, float).reshape(-1, getattr(mesh, "dim", 2))
        self.cell = locate(mesh, self.pts)
        self.ok = self.cell >= 0
        self.i, self.c = containing(mesh, self.pts, self.cell)
        self.n = np.maximum(np.bincount(self.i, minlength=len(self.pts)), 1)
        self.d = self.pts[self.i] - mesh.cell_centers[self.c]

    def mean(self, v):
        """Moyenne par point de valeurs données par couple (point, cellule) ; hors : NaN."""
        return np.where(self.ok, np.bincount(self.i, v, len(self.pts)) / self.n, np.nan)

    def values(self, phi):
        """Valeurs de cellule, sans gradient."""
        return self.mean(np.asarray(phi)[self.c])

    def rec(self, phi, grad):
        """Reconstruction linéaire φ_P + ∇φ_P·(x − x_P)."""
        return self.mean(phi[self.c] + np.sum(grad[self.c] * self.d, axis=1))

    def slip_normals(self, slip):
        """[(point, normale)] : points posés sur un plan de symétrie ou sur l'axe (slip :
        indices de ces faces parmi les faces frontières). La cellule image contient aussi le
        point : la moyenne avec elle annule la vitesse normale (remove_normal)."""
        m = self.mesh
        f = m.n_internal + np.asarray(slip, dtype=np.int64)
        f = f[np.argsort(m.owner[f], kind="stable")]
        first = np.searchsorted(m.owner[f], self.c, "left")
        n = np.searchsorted(m.owner[f], self.c, "right") - first
        out = []
        for k in np.nonzero(n)[0]:
            i = int(self.i[k])
            for j in f[first[k]:first[k] + n[k]]:
                size = m.magSf[j] ** (1.0 / (self.pts.shape[1] - 1))
                if abs((self.pts[i] - m.face_centers[j]) @ m.nf[j]) <= 1e-9 * size:
                    out.append((i, m.nf[j]))
        return out

    @staticmethod
    def remove_normal(U, normals):
        """U (n points, dim), modifié : composante selon chaque normale annulée."""
        for i, n in normals:
            U[i] -= (U[i] @ n) * n
        return U


class Sampler:
    """Valeurs des champs du solveur en des points fixes (cellules + gradient)."""

    def __init__(self, solver, pts):
        self.solver = solver
        self.dim = getattr(solver.mesh, "dim", 2)
        self.cells = Cells(solver.mesh, pts)
        self.pts, self.cell, self.ok = self.cells.pts, self.cells.cell, self.cells.ok
        kind = np.asarray(solver.backend.to_host(solver.kindU))
        self._slip = self.cells.slip_normals(np.nonzero(kind == 2)[0])

    def _rec(self, phi, grad):
        h = self.solver.backend.to_host
        return self.cells.rec(np.asarray(h(phi)), np.asarray(h(grad)))

    def sample(self, fields=None) -> dict:
        """{nom: valeurs aux points} : Ux, Uy (, Uz), U_mag, p, variables de turbulence, T,
        moyennes temporelles si elles existent (fields : sous-ensemble à calculer)."""
        s = self.solver
        fvm = s.fvm
        want = (lambda k: True) if fields is None else (lambda k: k in fields)
        out = {}
        comps = ("Ux", "Uy", "Uz")[:self.dim]
        if any(want(k) for k in comps) or want("U_mag"):
            gU = s.grad_U(s.U)
            U = np.stack([self._rec(s.U[:, c], gU[:, c, :]) for c in range(self.dim)], axis=1)
            out.update(zip(comps, self.cells.remove_normal(U, self._slip).T))
            out["U_mag"] = np.sqrt(sum(out[k] ** 2 for k in comps))
        if want("p"):
            p = s.static_p()
            out["p"] = self._rec(p, fvm.grad(p, s.static_p_b()))
        for k, v in s.state.items():
            if want(k):
                a, b, _, _ = s.scalar_bc(k)
                out[k] = self._rec(v, fvm.grad(v, a * v[fvm.Pb] + b))
        if s.energy is not None and want("T"):
            out["T"] = self._rec(s.T, fvm.grad(s.T, s.boundary_T(s.T)))
        for k, v in s.scalars.items():
            if want(k):
                out[k] = self._rec(v, fvm.grad(v, s.boundary_scalar(k)))
        if s.rheology is not None and want("viscosity"):
            out["viscosity"] = self.cells.values(s.backend.to_host(s.nu_lam))
        for k, v in s.mean_fields().items():
            if want(k):
                # moyennes : valeur de la cellule (pas de gradient stocké)
                out[k] = self.cells.values(s.backend.to_host(v))
        if fields is not None:
            out = {k: out[k] for k in fields if k in out}
        return out


def line_points(start, end, n: int = 200):
    start, end = np.asarray(start, float), np.asarray(end, float)
    t = np.linspace(0.0, 1.0, int(n))
    pts = start[None, :] + t[:, None] * (end - start)[None, :]
    return t * np.linalg.norm(end - start), pts


NOISE, SMALL = 1e-9, 1e-2


def profile_note(key, values, u_ref=None, p_ref=None):
    """L9 : (valeurs à tracer, mention ou None) pour le profil de la grandeur key.
    Composante de vitesse : max |v| rapporté à u_ref (plus grande vitesse du champ) ;
    pression : son étendue rapportée à p_ref (pression dynamique maximale). Sous NOISE
    (1e-9) : bruit d'arrondi, tracé constant (0 pour une vitesse, la moyenne pour p) ; sous
    SMALL (1e-2) : tracé tel quel, la mention donne sa taille relative (l'échelle
    automatique l'agrandit). Avant : U_y à 1e-15 du canal 3D dessiné comme une courbe qui
    varie fortement. Autres grandeurs, ou référence absente : inchangées."""
    v = np.asarray(values, dtype=float)
    fin = v[np.isfinite(v)]
    vel = key in ("Ux", "Uy", "Uz")
    ref = u_ref if vel else p_ref if key == "p" else None
    if not ref or not ref > 0 or not fin.size:
        return v, None
    r = float(np.max(np.abs(fin)) if vel else np.ptp(fin)) / ref
    if r < NOISE:
        c = 0.0 if vel else float(fin.mean())
        c = 0.0 if abs(c) < NOISE * ref else c    # canal 3D : p = −5.5e-14, bruit lui aussi
        flat = np.where(np.isfinite(v), c, np.nan)
        return flat, (f"nul : bruit d'arrondi (max |{key}| = {r:.0e} |U|max)" if vel else
                      f"constant : variation = bruit d'arrondi ({r:.0e} × q max)")
    if r < SMALL:
        return v, (f"petit : max |{key}| = {r:.1e} |U|max" if vel else
                   f"variation = {r:.1e} × q max")
    return v, None


def write_lines(solver, lines, out_dir, plot=True):
    """[[output.lines]] : name, start, end, n (défaut 200) → line_<name>.csv (+ .png)."""
    from pathlib import Path
    out_dir = Path(out_dir)
    written = []
    U = np.asarray(solver.backend.to_host(solver.U))
    u_ref = float(np.sqrt(np.max(np.sum(U * U, axis=1)))) if len(U) else 0.0
    for i, ln in enumerate(lines or []):
        import re
        name = str(ln.get("name", f"ligne{i + 1}"))
        if not re.fullmatch(r"[\w-]{1,64}", name):
            raise ValueError(f"[[output.lines]] name = {name!r} : lettres, chiffres, _ ou - "
                             f"seulement (nom de fichier).")
        s, pts = line_points(ln["start"], ln["end"], ln.get("n", 200))
        if pts.shape[1] != getattr(solver.mesh, "dim", 2):
            raise ValueError(f"[[output.lines]] « {name} » : start et end à "
                             f"{getattr(solver.mesh, 'dim', 2)} composantes attendus.")
        vals = Sampler(solver, pts).sample()
        cols = {"s": s, **dict(zip("xyz", pts.T)), **vals}
        path = out_dir / f"line_{name}.csv"
        np.savetxt(path, np.column_stack(list(cols.values())), delimiter=",",
                   header=",".join(cols), comments="", encoding="utf-8")
        written.append(path)
        if plot:
            _plot_line(cols, out_dir / f"line_{name}.png", name, u_ref, 0.5 * u_ref ** 2)
    return written


def _plot_line(cols, path, name, u_ref=None, p_ref=None):
    from matplotlib.figure import Figure
    keys = [k for k in cols if k not in ("s", "x", "y", "z", "U_mag") and "_mean" not in k
            and "_rms" not in k and k not in ("k", "omega", "epsilon", "nu_tilde")][:6]
    fig = Figure(figsize=(4.0 * len(keys), 3.4), layout="constrained")
    axes = np.atleast_1d(fig.subplots(1, len(keys)))
    for ax, k in zip(axes, keys):
        v, note = profile_note(k, cols[k], u_ref, p_ref)
        ax.plot(cols["s"], v, color="#2a78d6", lw=1.6)
        ax.set(xlabel="abscisse s le long de la ligne", ylabel=k)
        if note:
            ax.set_title(note, fontsize=8, color="#52514e")
        ax.grid(True, alpha=0.3)
    fig.suptitle(f"Profil « {name} »")
    fig.savefig(path, dpi=120)


class TimeAverage:
    """Moyenne temporelle pondérée par Δt et écart-type des fluctuations (RMS) de U, p (, T),
    à partir de t_start — comme fieldAverage d'OpenFOAM."""


    def __init__(self, solver, t_start: float):
        self.solver, self.t_start = solver, float(t_start)
        self.weight = 0.0
        self.sum, self.sumsq = {}, {}

    def _values(self):
        s = self.solver
        v = {k: s.U[:, c] for c, k in enumerate(("Ux", "Uy", "Uz")[:s.U.shape[1]])}
        v["p"] = s.static_p()
        if s.energy is not None:
            v["T"] = s.T
        v.update(s.scalars)
        return v

    def update(self):
        s = self.solver
        if s.time <= self.t_start + 1e-12:
            return
        dt = min(s.dt, s.time - self.t_start)
        for k, v in self._values().items():
            self.sum[k] = self.sum.get(k, 0.0) + dt * v
            self.sumsq[k] = self.sumsq.get(k, 0.0) + dt * v * v
        self.weight += dt

    def fields(self) -> dict:
        if self.weight <= 0.0:
            return {}
        xp = self.solver.xp
        out = {}
        for k in self.sum:
            m = self.sum[k] / self.weight
            out[f"{k}_mean"] = m
            out[f"{k}_rms"] = xp.sqrt(xp.maximum(self.sumsq[k] / self.weight - m * m, 0.0))
        return out

    # sauvegarde / reprise
    def state(self) -> dict:
        h = self.solver.backend.to_host
        d = {"avg_t_start": np.array(self.t_start), "avg_weight": np.array(self.weight)}
        for k in self.sum:
            d[f"avg_sum_{k}"] = h(self.sum[k])
            d[f"avg_sumsq_{k}"] = h(self.sumsq[k])
        return d

    def load(self, d: dict):
        A = self.solver.backend.asarray
        self.weight = float(d["avg_weight"])
        for k in self._values():
            if f"avg_sum_{k}" in d:
                self.sum[k] = A(d[f"avg_sum_{k}"].copy())
                self.sumsq[k] = A(d[f"avg_sumsq_{k}"].copy())
