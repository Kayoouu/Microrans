"""Maillages Gmsh (.msh) : lecture 2D et 3D (msh.py), puis solveur sur tétraèdres et
pyramides (gradient.py). Les fichiers de tests/donnees sont écrits par Gmsh
(generer_gmsh.py) ; les cas pièges sont écrits ici, élément par élément."""
import itertools
import warnings
from pathlib import Path

import numpy as np
import pytest

from microrans.fv2d.fvm import FVM
from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.io import read_mesh
from microrans.mesh3d import Mesh3D, box_mesh

D = Path(__file__).parent / "donnees"
VARIANTES = [f"cube_{v}_{b}" for v in ("22", "41", "42") for b in ("texte", "binaire")]


# ---------------------------------------------------------------- lecture (fichiers de Gmsh)
@pytest.mark.parametrize("nom", VARIANTES)
def test_same_mesh_in_all_msh_versions(nom):
    from microrans.mesh2d.msh import file_info
    with warnings.catch_warnings():
        warnings.simplefilter("error")                     # aucun avertissement
        m, ref = read_mesh(D / f"{nom}.msh"), read_mesh(D / "cube_41_texte.msh")
    assert m.n_cells == ref.n_cells == 93 and set(m.cell_nv) == {4}
    assert np.array_equal(m.cell_nodes, ref.cell_nodes)
    assert np.abs(m.points - ref.points).max() < 1e-15
    assert [p.name for p in m.patches] == ["entrée", "sortie", "parois"]
    assert m.cell_volumes.sum() == pytest.approx(1.0, rel=1e-12)
    assert file_info(D / f"{nom}.msh") == (3, 93)


def _outward(m, name):
    """Vecteur surface sortant (somme) d'une frontière."""
    return m.Sf[[p for p in m.patches if p.name == name][0].faces].sum(axis=0)


def test_mixed_elements_closed_and_groups_in_place():
    m = read_mesh(D / "mixte_41_texte.msh", {"parois": "wall"})
    assert m.quality()["cell_types"] == {"tétraèdres": 56, "pyramides": 4, "hexaèdres": 16,
                                         "prismes": 12}
    assert m.cell_volumes.min() > 0 and m.cell_volumes.sum() == pytest.approx(1.0)
    assert np.allclose(_outward(m, "entrée"), [-1, 0, 0]) and np.allclose(
        _outward(m, "sortie"), [1, 0, 0])
    assert m.patch_types["parois"] == "wall"
    # cellules fermées : Σ S_f = 0
    s = np.zeros((m.n_cells, 3))
    np.add.at(s, m.owner, m.Sf)
    np.add.at(s, m.neighbour, -m.Sf[:m.n_internal])
    assert np.abs(s).max() < 1e-14


@pytest.mark.parametrize("nom", ["plan_22_binaire", "plan_42_binaire"])
def test_binary_2d(nom):
    m = read_mesh(D / f"{nom}.msh")
    assert m.n_cells == 18 and m.cell_volumes.sum() == pytest.approx(2.0)
    assert {p.name: p.size for p in m.patches} == {"parois": 8, "entrée": 2, "sortie": 2}


def test_scale_and_windows_line_ends(tmp_path):
    p = tmp_path / "mm.msh"
    p.write_bytes((D / "cube_42_texte.msh").read_bytes().replace(b"\n", b"\r\n"))
    m = read_mesh(p, scale=0.001)
    assert m.cell_volumes.sum() == pytest.approx(1e-9) and m.points.max() == pytest.approx(1e-3)


@pytest.mark.parametrize("coupe", [40, 400, 3000, 9000])
def test_truncated_binary_is_refused_clearly(tmp_path, coupe):
    p = tmp_path / "coupe.msh"
    p.write_bytes((D / "cube_42_binaire.msh").read_bytes()[:coupe])
    with pytest.raises(ValueError, match="coupe.msh"):
        read_mesh(p)


# ---------------------------------------------------------------- cas pièges (écrits ici)
TYPE = {("t", 3): 2, ("t", 4): 3, ("v", 4): 4, ("v", 5): 7, ("v", 6): 6, ("v", 8): 5}


def _ecrire(path, P, vol, surf, names=None, extra=""):
    """MSH 2.2 : vol [(groupe, sommets)], surf [(groupe, sommets)] ; numéros à partir de 0 ;
    entité = groupe (1 hors groupe)."""
    names = {(2, 1): "bord", (3, 9): "fluide"} if names is None else names
    out = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(names))]
    out += [f'{d} {t} "{n}"' for (d, t), n in names.items()] + ["$EndPhysicalNames"]
    out += ["$Nodes", str(len(P))]
    out += [f"{i + 1} {x:.17g} {y:.17g} {z:.17g}" for i, (x, y, z) in enumerate(P)]
    E = [("t", *e) for e in surf] + [("v", *e) for e in vol]
    out += ["$EndNodes", "$Elements", str(len(E))]
    out += [f"{i + 1} {TYPE[k, len(n)]} 2 {g} {g or 1} " + " ".join(str(a + 1) for a in n)
            for i, (k, g, n) in enumerate(E)]
    path.write_text("\n".join(out + ["$EndElements", extra]) + "\n", encoding="utf-8")
    return path


def _boite(n=1):
    """Cube unité découpé en 6 n³ tétraèdres : (points, tétraèdres, triangles du bord)."""
    m = kuhn(n)
    return m.points, m.cell_nodes[:, :4], m.face_nodes[m.n_internal:, :3]


def kuhn(n, L=(1.0, 1.0, 1.0), nx=None, jit=0.0):
    """Pavé en tétraèdres (6 par cube) ; frontières x0, x1… comme box_mesh ; jit : sommets
    intérieurs déplacés au hasard (fraction de maille)."""
    k = (nx or n, n, max(1, round(n * L[2] / L[1])))
    g = [np.linspace(0, a, i + 1) for a, i in zip(L, k)]
    P = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)
    inner = np.all((P > 1e-12) & (P < np.array(L) - 1e-12), axis=1)
    P[inner] += np.random.default_rng(0).uniform(-jit, jit, (inner.sum(), 3)) * [
        a / i for a, i in zip(L, k)]
    cubes = np.stack(np.meshgrid(*[np.arange(i) for i in k], indexing="ij"), -1).reshape(-1, 3)
    num = lambda q: (q[:, 0] * (k[1] + 1) + q[:, 1]) * (k[2] + 1) + q[:, 2]    # noqa: E731
    T = []
    for p in itertools.permutations(range(3)):
        q = cubes.copy()
        ch = [num(q)]
        for a in p:
            q = q.copy()
            q[:, a] += 1
            ch.append(num(q))
        odd = np.linalg.det(np.eye(3)[list(p)]) < 0          # sens direct
        T.append(np.column_stack(ch if not odd else [ch[0], ch[2], ch[1], ch[3]]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                      # frontières nommées ensuite
        m = Mesh3D(P, list(np.vstack(T)))
    fn, X = m.face_nodes[m.n_internal:], m.face_centers[m.n_internal:]
    side = {f"{'xyz'[a]}{j}": np.abs(X[:, a] - j * L[a]) < 1e-9 for a in range(3) for j in (0, 1)}
    return Mesh3D(P, list(np.vstack(T)), {s: fn[i] for s, i in side.items()})


def pyramides(n, L=(1.0, 1.0, 1.0), nx=None):
    """Pavé en pyramides (6 par cube, sommet au centre)."""
    nm = dict(left="x0", right="x1", bottom="y0", top="y1", back="z0", front="z1")
    b = box_mesh(0, L[0], 0, L[1], 0, L[2], nx or n, n, max(1, round(n * L[2] / L[1])), names=nm)
    cn = b.cell_nodes
    c = np.arange(len(cn)) + b.n_points
    F = [[1, 2, 3, 0], [7, 6, 5, 4], [4, 5, 1, 0], [5, 6, 2, 1], [6, 7, 3, 2], [7, 4, 0, 3]]
    return Mesh3D(np.vstack([b.points, b.points[cn].mean(axis=1)]),
                  [row for f in F for row in np.column_stack([cn[:, f], c])],
                  {p.name: b.face_nodes[p.faces] for p in b.patches})


def _avertis(path, **k):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        m = read_mesh(path, **k)
    return m, " | ".join(str(x.message) for x in w)


def test_reversed_elements_are_turned(tmp_path):
    P, T, F = _boite(2)
    T = T.copy()
    T[::3] = T[::3][:, [0, 2, 1, 3]]                       # volume négatif
    m, w = _avertis(_ecrire(tmp_path / "a.msh", P, [(9, t) for t in T], [(1, f) for f in F]))
    assert "16 élément(s) de volume retourné(s)" in w
    assert m.cell_volumes.min() > 0 and m.cell_volumes.sum() == pytest.approx(1.0)


@pytest.mark.parametrize("nv,sommets", [
    (4, [0, 1, 3, 4]), (5, [0, 1, 2, 3, 4]), (6, [0, 1, 3, 4, 5, 7]),
    (8, [0, 1, 2, 3, 4, 5, 6, 7])])
def test_each_element_type_reversed_or_not(tmp_path, nv, sommets):
    """Un élément seul, à l'endroit puis en miroir (z → −z) : même volume positif."""
    P = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1],
                  [0, 1, 1]], float)
    vol = {4: 1 / 6, 5: 1 / 3, 6: 0.5, 8: 1.0}[nv]
    for k, Q in enumerate((P, P * [1, 1, -1])):
        f = _ecrire(tmp_path / f"e{k}.msh", Q, [(9, sommets)], [(1, sommets[:3] if nv in (4, 6)
                                                                  else sommets[:4])])
        m, w = _avertis(f)
        assert m.cell_volumes == pytest.approx([vol]) and ("retourné" in w) == bool(k)
        assert np.allclose(m.Sf.sum(axis=0), 0.0)


def test_flat_element_refused_with_position(tmp_path):
    P, T, F = _boite(1)
    P = np.vstack([P, [0.5, 0.5, 0.5], [0.6, 0.5, 0.5], [0.5, 0.6, 0.5], [0.6, 0.6, 0.5]])
    with pytest.raises(ValueError, match=r"volume nul \(aplatis\).*n° 19, vers \(0.55, 0.55, 0.5\)"):
        read_mesh(_ecrire(tmp_path / "a.msh", P, [(9, t) for t in T] + [(9, [8, 9, 10, 11])],
                          [(1, f) for f in F]))


def test_orphans_missing_and_internal_faces(tmp_path):
    P, T, F = _boite(2)
    m = kuhn(2)
    inner = m.face_nodes[0, :3]
    P = np.vstack([P, [5.0, 5.0, 5.0]])
    keep = np.abs(P[F][:, :, 0] - 1.0).max(axis=1) > 1e-9        # face x = 1 oubliée
    f = _ecrire(tmp_path / "a.msh", P, [(9, t) for t in T],
                [(1, q) for q in F[keep]] + [(2, inner)],
                {(2, 1): "bord", (2, 2): "plaque", (3, 9): "fluide"})
    m, w = _avertis(f)
    assert "1 nœud(s) sans élément de volume" in w
    assert "groupe « plaque » : 1 face(s) à l'intérieur du fluide" in w
    assert "defaultFaces" in w and "[boundary.defaultFaces]" in w
    assert {p.name: p.size for p in m.patches} == {"bord": 40, "defaultFaces": 8}
    assert m.points.max() == 1.0


def test_no_group_order2_and_separate_volumes(tmp_path):
    P, T, F = _boite(1)
    m, w = _avertis(_ecrire(tmp_path / "a.msh", P, [(0, t) for t in T], [(0, f) for f in F], {}))
    assert "aucun groupe physique de surface" in w and [p.name for p in m.patches] == ["surface1"]
    with pytest.raises(ValueError, match="Physical Surface"):
        read_mesh(_ecrire(tmp_path / "b.msh", P, [(9, t) for t in T], []))
    # deux cubes accolés, nœuds non partagés
    two = _ecrire(tmp_path / "c.msh", np.vstack([P, P + [1, 0, 0]]),
                  [(9, t) for t in np.vstack([T, T + 8])],
                  [(1, f) for f in np.vstack([F, F + 8])])
    with pytest.raises(ValueError, match="2 morceaux.*Coherence"):
        read_mesh(two)
    # ordre 2 : tétraèdre à 10 nœuds (type 11)
    s = (tmp_path / "a.msh").read_text(encoding="utf-8").replace(
        "$Elements\n18", "$Elements\n19").replace("$EndElements", "19 11 2 0 1 "
                                                  + " ".join("1234567812") + "\n$EndElements")
    (tmp_path / "d.msh").write_text(s, encoding="utf-8")
    with pytest.raises(ValueError, match="ordre 2.*ElementOrder = 1"):
        read_mesh(tmp_path / "d.msh")
    # surfaces d'une géométrie 3D sans volume
    with pytest.raises(ValueError, match="le maillage de volume manque"):
        read_mesh(_ecrire(tmp_path / "e.msh", P, [], [(1, f) for f in F]))
    # nom de groupe impossible comme nom de fichier de résultats
    with pytest.raises(ValueError, match="caractère interdit"):
        read_mesh(_ecrire(tmp_path / "f.msh", P, [(9, t) for t in T], [(1, f) for f in F],
                          {(2, 1): "bord/haut"}))


# ---------------------------------------------------------------- opérateurs
def _exact(X):
    x, y, z = X.T
    return np.exp(x) * np.sin(2 * y) * (1 + z * z)


def _grad_exact(X):
    x, y, z = X.T
    e = np.exp(x)
    return np.column_stack([_exact(X), 2 * e * np.cos(2 * y) * (1 + z * z),
                            2 * z * e * np.sin(2 * y)])


def _source(X):
    x, y, z = X.T
    return np.exp(x) * np.sin(2 * y) * (-3.0 * (1 + z * z) + 2.0)


def _l2(e, V):
    e = np.asarray(e).reshape(len(V), -1)
    return float(np.sqrt(np.sum(np.sum(e * e, axis=1) * V) / V.sum()))


def _errors(m, gradient="auto"):
    """(gradient d'un champ linéaire, gradient, laplacien) : erreurs L2 relatives."""
    f = FVM(m, gradient=gradient)
    C, Cb, V = m.cell_centers, m.face_centers[f.ni:], f.V
    g0 = np.array([2.0, -3.0, 0.5])
    lin = _l2(f.grad(1 + C @ g0, 1 + Cb @ g0) - g0, V) / np.linalg.norm(g0)
    gr = _l2(f.grad(_exact(C), _exact(Cb)) - _grad_exact(C), V) / _l2(_grad_exact(C), V)
    phib, phi = _exact(Cb), np.zeros(m.n_cells)
    bc = (np.zeros(f.nb), phib, -1.0 / f.dperp, phib / f.dperp)
    z = (np.zeros(f.ni), np.zeros(f.nb), np.ones(f.ni), np.ones(f.nb))
    for _ in range(100):                                   # correction non orthogonale
        d, u, lo, r = f.assemble(*z, bc, grad_phi=f.grad(phi, phib), phi=phi, tangent=True)
        new = f.lin.solve(f.matrix(d, u, lo), r - _source(C) * V, phi, "amg", rtol=1e-3,
                          symmetric=True)
        done = np.abs(new - phi).max() < 1e-6
        phi = new
        if done:
            break
    else:
        raise AssertionError("correction non orthogonale : pas de convergence")
    return lin, gr, _l2(phi - _exact(C), V) / _l2(_exact(C), V)


@pytest.mark.parametrize("famille,grad_fin,lap_fin", [
    (lambda n: kuhn(n, jit=0.2), 0.076, 1.7e-3), (pyramides, 0.053, 2.5e-3)],
    ids=["tétraèdres", "pyramides"])
def test_gradient_order1_and_laplacian_order2(famille, grad_fin, lap_fin):
    """Mesuré (n = 4, 8) : tétraèdres déformés, gradient ordre 0.89 (7.3 % à n = 8), laplacien
    1.61 (1.59e-3) ; pyramides 0.99 (5.1 %) et 1.91 (2.39e-3). Avant (Green-Gauss) : gradient
    faux de 61 et 62 % aux deux finesses, laplacien en tétraèdres 2.8e-2 (ordre 0.7)."""
    a, b = _errors(famille(4)), _errors(famille(8))
    assert max(a[0], b[0]) < 1e-3                           # champ linéaire (6.3e-4)
    assert np.log2(a[1] / b[1]) > 0.85 and b[1] < grad_fin
    assert np.log2(a[2] / b[2]) > 1.55 and b[2] < lap_fin


def test_green_gauss_wrong_at_any_refinement_on_tets_and_pyramids():
    """Raison d'être de gradient.py : l'erreur de Green-Gauss ne diminue pas."""
    for fam, low in ((kuhn, 0.24), (pyramides, 0.6)):
        e = [_errors(fam(n), "gauss")[0] for n in (3, 6)]
        assert min(e) > low and e[1] > 0.9 * e[0]


def test_default_gradient_by_mesh_skewness():
    assert FVM(box_mesh(0, 1, 0, 1, 0, 1, 3, 3, 3)).skew is None
    assert FVM(pyramides(2)).skew is not None and FVM(kuhn(2)).skew is not None
    assert FVM(kuhn(2), gradient="gauss").skew is None
    with pytest.raises(ValueError, match="corrected"):
        FVM(kuhn(2), gradient="least_squares")


def test_momentum_pressure_gradient_is_conservative():
    """Σ V ∇p = résultante de la pression sur les frontières."""
    m = kuhn(3, jit=0.2)
    f = FVM(m)
    p, pb = _exact(m.cell_centers), _exact(m.face_centers[f.ni:])
    total = np.sum(f.V[:, None] * f.grad_p(p, pb), axis=0)
    assert total == pytest.approx(np.sum(pb[:, None] * f.Sb, axis=0), rel=1e-12)
    lin = 1 + m.cell_centers @ [1, 2, 3], 1 + m.face_centers[f.ni:] @ [1, 2, 3]
    assert _l2(f.grad_p(*lin) - [1, 2, 3], f.V) < 1e-3 * 14 ** 0.5
    f.skew.passes = 60                                     # correction menée à convergence
    assert _l2(f.grad_p(*lin) - [1, 2, 3], f.V) < 1e-13
    assert _l2(f.grad(*lin) - [1, 2, 3], f.V) < 1e-13


# ---------------------------------------------------------------- écoulement connu
def _canal(m, Re=20.0, **reglages):
    """Poiseuille plan entre y = 0 et 1 : profil exact en entrée ; (erreur L2 de U relative,
    écart relatif du gradient de pression, solveur)."""
    W, S = {"type": "wall"}, {"type": "symmetry"}
    s = Solver2D(m, 1.0 / Re, {"x0": {"type": "inlet", "U": ["6*y*(1-y)", 0.0, 0.0]},
                               "x1": {"type": "outlet", "p": 0.0}, "y0": W, "y1": W, "z0": S,
                               "z1": S}, initial_U=(1.0, 0, 0),
                 settings=Settings(max_iter=600, tol=1e-5, **reglages))
    assert s.run_steady()
    C = m.cell_centers
    ue = np.zeros((m.n_cells, 3))
    ue[:, 0] = 6 * C[:, 1] * (1 - C[:, 1])
    i = (C[:, 0] > 0.4) & (C[:, 0] < 1.1)
    slope = np.polyfit(C[i, 0], s.p[i], 1)[0]
    return _l2(s.U - ue, m.cell_volumes) / _l2(ue, m.cell_volumes), -slope * Re / 12 - 1, s


@pytest.mark.parametrize("famille,err,gain", [
    (lambda: kuhn(6, (1.5, 1, 1 / 3), 9, 0.15), 0.010, 4.0),
    (lambda: pyramides(6, (1.5, 1, 1 / 3), 9), 0.010, 1.6)], ids=["tétraèdres", "pyramides"])
def test_poiseuille_on_tets_and_pyramids(famille, err, gain):
    """Mesuré, 648 cellules, Re = 20 : erreur de vitesse 0.85 % en tétraèdres (3.93 % avant,
    avec Green-Gauss), 0.92 % en pyramides (1.60 %)."""
    m = famille()
    e, dp, s = _canal(m)
    assert e < err and abs(dp) < 0.025
    assert _canal(m, gradient="gauss")[0] > gain * e
    assert np.abs(s.fvm.div(s.F_i, s.F_b)).max() < 1e-10       # continuité


def test_uniform_flow_kept_exactly_on_tets():
    m = kuhn(3, jit=0.2)
    U = [1.0, 0.5, -0.25]
    bc = {k: {"type": "farfield", "U": U, "p": 0.0} for k in ("x0", "x1", "y0", "y1", "z0", "z1")}
    s = Solver2D(m, 0.01, bc, initial_U=U, settings=Settings(max_iter=20, tol=1e-12))
    s.run_steady()
    assert np.abs(s.U - U).max() < 1e-12 and np.abs(s.p).max() < 1e-12


@pytest.mark.parametrize("D", [0.0, 1e-3])
def test_linear_scalar_on_tets(D):
    """Champ linéaire (c = y) porté par un courant uniforme : juste à 1e-4 près (5e-5 mesuré),
    sortie comprise. Sans la valeur au centre des faces de sortie : erreur 0.039 (D = 0)."""
    m = kuhn(4, (1.0, 1.0, 0.5), jit=0.15)
    U = [1.0, 0.0, 0.0]
    w = {"type": "wall", "U": U, "scalars": {"c": "y"}}
    bc = {k: w for k in ("y0", "y1", "z0", "z1")}
    bc["x0"] = {"type": "inlet", "U": U, "scalars": {"c": "y"}}
    bc["x1"] = {"type": "outlet", "p": 0.0}
    s = Solver2D(m, 0.05, bc, initial_U=U,
                 scalars={"c": {"diffusivity": D, "scheme": "linearUpwind"}},
                 settings=Settings(max_iter=120, tol=1e-14))
    s.run_steady()
    assert np.abs(s.scalars["c"] - m.cell_centers[:, 1]).max() < 1e-4
    # bilan du scalaire : somme des flux aux frontières nulle
    f = s.scalar_fluxes("c")
    assert sum(v["flux"] for v in f.values() if isinstance(v, dict)) == pytest.approx(0, abs=1e-9)


def test_conduction_on_tets():
    """Plaque chauffée (T = 0 en bas, 1 en haut, côtés adiabatiques), fluide au repos : T = y."""
    m = kuhn(4, (1.0, 1.0, 0.5), jit=0.15)
    bc = {k: {"type": "wall"} for k in ("x0", "x1", "z0", "z1")}
    bc.update(y0={"type": "wall", "T": 0.0}, y1={"type": "wall", "T": 1.0})
    s = Solver2D(m, 0.05, bc, energy={"Pr": 0.7, "beta": 0.0},
                 settings=Settings(max_iter=250, tol=1e-14))
    s.run_steady()
    assert np.abs(s.T - m.cell_centers[:, 1]).max() < 3e-4       # mesuré : 2.0e-4


@pytest.mark.parametrize("modele", ["ke", "kw"])
def test_turbulence_models_converge_on_tets(modele):
    """Correction non orthogonale bornée pour k, ε et ω en 3D : sans borne, k-ε divergeait à la 5e
    itération et k-ω oscillait sans converger en 400."""
    w, s = {"type": "wall"}, {"type": "symmetry"}
    bc = {"x0": {"type": "inlet", "U": ["6*y*(1-y)", 0.0, 0.0]}, "x1": {"type": "outlet", "p": 0.0},
          "y0": w, "y1": w, "z0": s, "z1": s}
    a = Solver2D(kuhn(6, (1.5, 1.0, 1 / 3), 9, 0.15), 1 / 2000, bc, model=modele,
                 initial_U=(1.0, 0, 0), settings=Settings(max_iter=300, tol=1e-6))
    assert a.run_steady() and np.abs(a.U).max() < 2.0


@pytest.mark.parametrize("schema,dt", [("euler", 0.05), ("backward", 0.05), ("rk3", 0.01)])
def test_unsteady_on_tets_reaches_the_steady_solution(schema, dt):
    m = kuhn(4, (1.0, 1.0, 0.25), jit=0.15)
    kw = dict(initial_U=(1.0, 0, 0))
    bc = {"x0": {"type": "inlet", "U": ["6*y*(1-y)", 0.0, 0.0]}, "x1": {"type": "outlet", "p": 0.0},
          "y0": {"type": "wall"}, "y1": {"type": "wall"}, "z0": {"type": "symmetry"},
          "z1": {"type": "symmetry"}}
    a = Solver2D(m, 0.1, bc, settings=Settings(max_iter=300, tol=1e-8), **kw)
    assert a.run_steady()
    b = Solver2D(m, 0.1, bc, settings=Settings(time_scheme=schema), **kw)
    b.run_transient(dt, 2.0)
    assert np.abs(b.fvm.div(b.F_i, b.F_b)).max() < 1e-4
    assert _l2(b.U - a.U, m.cell_volumes) < 0.006 * _l2(a.U, m.cell_volumes)
    # plans de symétrie : aucun débit à travers
    for k in ("z0", "z1"):
        assert np.abs(a.F_b[a.patch_slices[k]]).max() < 1e-15


@pytest.mark.parametrize("autre", ["fakegpu", "numba"])
def test_gpu_path_and_numba_give_the_same_result(autre):
    """Aucun tableau CPU mélangé (faux GPU) ; noyaux compilés identiques à l'arrondi près."""
    from fake_device import register_fake_gpu
    if autre == "numba":
        pytest.importorskip("numba")
    register_fake_gpu()
    m = kuhn(3, (1.0, 1.0, 2 / 3), jit=0.15)
    bc = {"x0": {"type": "inlet", "U": ["6*y*(1-y)", 0.0, 0.0]}, "x1": {"type": "outlet", "p": 0.0},
          "y0": {"type": "wall"}, "y1": {"type": "wall"}, "z0": {"type": "symmetry"},
          "z1": {"type": "symmetry"}}
    out = []
    for kw in ({}, {"backend": autre} if autre == "fakegpu" else {"numba": True}):
        s = Solver2D(m, 0.05, bc, model="sst", initial_U=(1.0, 0, 0),
                     settings=Settings(max_iter=8, tol=1e-12, solver_p="direct",
                                       solver_turb="direct", **kw))
        s.run_steady()
        s.to_cpu()
        out.append(np.column_stack([s.U, s.p]))
    assert np.abs(out[1] - out[0]).max() < 1e-6


# ---------------------------------------------------------------- toute la chaîne
def _cas(path="cube_41_texte.msh", **sections):
    c = {"mesh": {"type": "file", "path": str(D / path)}, "physics": {"nu": 0.1},
         "boundary": {"entrée": {"type": "inlet", "U": [1.0, 0.0, 0.0]},
                      "sortie": {"type": "outlet"}, "parois": {"type": "wall"}},
         "solver": {"max_iter": 3}}
    for k, v in sections.items():
        c[k] = {**c.get(k, {}), **v}
    return c


def test_check_case_reads_the_dimension_in_the_file():
    from microrans.fv2d.validate import case_dim, check_case
    assert check_case(_cas()) == []
    assert case_dim(_cas()) == 3 and case_dim(_cas("plan_42_binaire.msh")) == 2
    assert case_dim(_cas("absent.msh")) is None
    # relatif au dossier du cas
    c = _cas()
    c["mesh"]["path"] = "cube_41_texte.msh"
    assert case_dim(c, D) == 3 and case_dim(c, D / "..") is None
    for bad, msg in [
            (_cas(boundary={"entrée": {"type": "inlet", "U": [1.0, 0.0]}}),
             r"\[boundary.entrée\] U = \[1.0, 0.0\] : 3 composantes"),
            (_cas("plan_42_binaire.msh"), r"2 composantes.*est un maillage 2D"),
            (_cas(solver={"algorithm": "coupled"}), r"Maillage 3D \(fichier «.*couplé"),
            (_cas(physics={"nu": 0.1, "axisymmetric": True}), "axisymétrique disponible"),
            (_cas(mesh={"extrude": {"nz": 2}}), "déjà un maillage 3D"),
            (_cas(mesh={"cut_axis": True}), "cut_axis"),
            (_cas(mesh={"scale": 0}), "scale = 0 : doit être > 0"),
            (_cas(solver={"gradient": "lsq"}), "gradient = 'lsq' inconnu"),
            (_cas(output={"probes": [[0.5, 0.5]]}), "probes")]:
        with pytest.raises(ValueError, match=msg):
            check_case(bad)
    assert check_case(_cas("absent.msh")) == []        # signalé à la construction, comme avant


def test_unreadable_file_reported_by_check_case(tmp_path):
    from microrans.fv2d.validate import check_case
    P, T, F = _boite(1)
    f = _ecrire(tmp_path / "vide.msh", P, [], [(1, q) for q in F])
    with pytest.raises(ValueError, match=r"\[mesh\] path : vide.msh.*volume manque"):
        check_case(_cas(str(f)))


def test_cli_mesh_and_run_with_restart(tmp_path, capsys, monkeypatch):
    """Cas dans un dossier avec espace et accent, chemin relatif, calcul puis reprise."""
    import json

    from microrans.cli import main
    from microrans.tomlio import dumps
    d = tmp_path / "été 3D"
    d.mkdir()
    c = _cas(output={"probes": [[0.5, 0.5, 0.5]], "lines": [
        {"name": "axe", "start": [0.0, 0.5, 0.5], "end": [1.0, 0.5, 0.5], "n": 5}]})
    c["mesh"]["path"] = "maillage.msh"
    (d / "maillage.msh").write_bytes((D / "cube_42_binaire.msh").read_bytes())
    (d / "cas.toml").write_text(dumps(c), encoding="utf-8")
    monkeypatch.chdir(tmp_path)
    assert main(["mesh", str(d / "cas.toml"), "-o", str(tmp_path / "m")]) == 0
    out = capsys.readouterr().out
    assert "93 tétraèdres" in out and "étendue : x de 0 à 1, y de 0 à 1, z de 0 à 1" in out
    assert (tmp_path / "m" / "cas.vtk").is_file()
    assert main(["run2d", str(d / "cas.toml"), "-o", str(tmp_path / "r")]) == 1   # 3 itérations
    r = tmp_path / "r"
    for f in ("U.png", "p.png", "vorticity.png", "fields.vtk", "line_axe.csv", "wall_parois.csv"):
        assert (r / f).is_file(), f
    s = json.loads((r / "summary.json").read_text(encoding="utf-8"))
    assert s["dimension"] == 3 and s["n_cells"] == 93
    # 3 + 3 itérations par reprise = 6 itérations d'un trait
    ck = str(r / "checkpoint.npz")
    for out, opt in (("r2", ["--restart", ck]), ("r6", ["--set", "solver.max_iter=6"])):
        main(["run2d", str(d / "cas.toml"), "-o", str(tmp_path / out), "--no-plot", "-q", *opt])
    a, b = (np.load(tmp_path / k / "checkpoint.npz") for k in ("r2", "r6"))
    assert np.abs(a["U"] - b["U"]).max() < 1e-12 and np.abs(a["p"] - b["p"]).max() < 1e-12


def test_z_slice_of_a_mesh_without_layers():
    from microrans.mesh3d.slice import PlaneSlice, ZSlice, slice_mesh
    m = read_mesh(D / "mixte_41_texte.msh")
    for axis in "xyz":
        for v in (None, 0.3, 0.77):
            s = slice_mesh(m, axis, v)
            X = s.points[np.maximum(s.cell_nodes, 0)]
            nx = np.roll(X, -1, axis=1)
            k = np.arange(X.shape[1])[None] == s.cell_nv[:, None] - 1
            nx = np.where(k[..., None], X[:, :1], nx)
            a = 0.5 * np.sum((s.cell_nodes >= 0) * (X[..., 0] * nx[..., 1]
                                                    - X[..., 1] * nx[..., 0]), axis=1)
            assert np.abs(a).sum() == pytest.approx(1.0) and isinstance(s, PlaneSlice)
    with pytest.raises(ValueError, match="hors du domaine"):
        slice_mesh(m, "z", 2.0)
    # maillage en couches : coupe exacte par couches, comme avant
    assert isinstance(slice_mesh(box_mesh(0, 1, 0, 1, 0, 1, 2, 2, 2), "z"), ZSlice)
    # prismes numérotés de haut en bas : cellules toutes présentes
    b = box_mesh(0, 1, 0, 1, 0, 1, 2, 2, 2)
    turned = Mesh3D(b.points, b.cell_nodes[:, [4, 7, 6, 5, 0, 3, 2, 1]],
                    {p.name: b.face_nodes[p.faces] for p in b.patches})
    assert slice_mesh(turned, "z", 0.3).n_cells == 4


def test_example_tube_against_hagen_poiseuille(tmp_path):
    """dp/dx = −32 ν U/D² : −2.2 % sur 1 599 tétraèdres (+22 % avec Green-Gauss)."""
    from microrans.cli import examples_dir, main
    from microrans.mesh2d.builder import load_config
    r = tmp_path / "r"
    assert main(["run2d", "tube_gmsh_3d", "-o", str(r), "--no-plot", "-q"]) == 0
    a = np.genfromtxt(r / "line_axe.csv", delimiter=",", names=True)
    i = (a["x"] > 0.5) & (a["x"] < 1.6)
    assert np.polyfit(a["x"][i], a["p"][i], 1)[0] == pytest.approx(-0.64, rel=0.03)
    # copie de l'exemple : maillage et géométrie suivent
    assert main(["examples", "tube_gmsh_3d", "-o", str(tmp_path / "copie")]) == 0
    assert sorted(f.suffix for f in (tmp_path / "copie").iterdir()) == [".geo", ".msh", ".toml"]
    assert load_config(examples_dir() / "tube_gmsh_3d.toml")["mesh"]["path"].endswith(".msh")


def test_restart_on_another_tet_mesh(tmp_path):
    """Reprise sur un maillage plus fin : champs interpolés (erreur 16 %, champ uniforme
    39 %), puis même solution que sans reprise."""
    from microrans.fv2d.restart import load_checkpoint, save_checkpoint
    bc = {"x0": {"type": "inlet", "U": ["6*y*(1-y)", 0.0, 0.0]}, "x1": {"type": "outlet", "p": 0.0},
          "y0": {"type": "wall"}, "y1": {"type": "wall"}, "z0": {"type": "symmetry"},
          "z1": {"type": "symmetry"}}
    a, b, c = (Solver2D(kuhn(n, (1.0, 1.0, 0.25), jit=0.15), 0.1, bc, initial_U=(1.0, 0, 0),
                        settings=Settings(max_iter=300, tol=1e-6)) for n in (3, 6, 6))
    assert a.run_steady() and b.run_steady()
    save_checkpoint(a, tmp_path / "a.npz")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        load_checkpoint(c, tmp_path / "a.npz")
    ue = 6 * c.mesh.cell_centers[:, 1] * (1 - c.mesh.cell_centers[:, 1])
    V = c.mesh.cell_volumes
    assert _l2(c.U[:, 0] - ue, V) < 0.2 * _l2(ue, V)
    assert c.run_steady()
    assert _l2(c.U - b.U, V) < 1e-4


def test_vtk_of_mixed_mesh(tmp_path):
    """Types VTK 10 (tétraèdre), 12 (hexaèdre), 13 (prisme), 14 (pyramide)."""
    from microrans.mesh2d.io import write_mesh
    m = read_mesh(D / "mixte_41_texte.msh")
    write_mesh(m, tmp_path / "m.vtk")
    raw = (tmp_path / "m.vtk").read_bytes()
    i = raw.index(b"CELL_TYPES")
    t = np.frombuffer(raw[raw.index(b"\n", i) + 1:][:4 * m.n_cells], ">i4")
    assert dict(zip(*np.unique(t, return_counts=True))) == {10: 56, 12: 16, 13: 12, 14: 4}


def test_guide_shows_the_files_of_the_example():
    """docs/maillage_3d_gmsh.md : le .geo et le cas montrés sont ceux de l'exemple fourni."""
    import re

    from microrans.cli import examples_dir
    from microrans.fv2d.validate import check_case
    from microrans.tomlio import loads
    doc = (Path(__file__).parents[1] / "docs" / "maillage_3d_gmsh.md").read_text(encoding="utf-8")
    ex = examples_dir()

    def code(text):
        lines = (re.sub(r"\s+", " ", ln.split("//")[0]).strip() for ln in text.splitlines())
        return sorted(ln for ln in lines if ln)
    geo = doc[doc.index("```\nSetFactory") + 4:]
    assert code(geo[:geo.index("```")]) == code((ex / "tube_gmsh_3d.geo").read_text("utf-8"))
    shown = loads(doc.split("```toml\n")[1].split("```")[0])
    ref = loads((ex / "tube_gmsh_3d.toml").read_text(encoding="utf-8"))
    for k in shown:
        assert {**ref[k], **shown[k]} == ref[k], k
    assert check_case(shown, base_dir=ex) == []
