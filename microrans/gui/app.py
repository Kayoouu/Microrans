"""Fenêtre principale de microrans (PySide6).

Parcours « à la Fluent / SimFlow » : Accueil → Maillage → Physique → Conditions limites →
Numérique → Calcul → Résultats, plus un module Canal 1D. Tout est stocké dans un cas au
format TOML (le même que la ligne de commande) : l'onglet « Fichier de cas » montre et
permet d'éditer ce TOML (fonctions avancées : maillage multi-blocs, raffinements...).
"""
from __future__ import annotations

import copy
import html
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt, QThread, QUrl
from PySide6.QtGui import QAction, QColor, QDesktopServices, QFont, QKeySequence
from PySide6.QtWidgets import (QApplication, QCheckBox, QFileDialog, QFormLayout, QGridLayout,
                               QGroupBox, QHBoxLayout,
                               QHeaderView, QLabel, QListWidget, QListWidgetItem, QMainWindow,
                               QMessageBox, QPlainTextEdit, QProgressBar, QPushButton,
                               QScrollArea, QSpinBox, QSplitter, QStackedWidget, QTableWidget,
                               QTableWidgetItem, QTabWidget, QTreeWidget, QTreeWidgetItem,
                               QVBoxLayout, QWidget)

from .. import VERSION
from ..catalog import catalog, header
from ..cli import examples_dir
from ..fv2d.compressible import COMP_BC_TYPES, CompressibleSettings
from ..fv2d.solver import BC_TYPES, TIME_SCHEMES
from ..linalg import SOLVERS
from ..mesh2d.builder import HOLE_KEYS
from ..mesh2d.plot import patch_label
from ..mesh3d.hole import hole_cells
from ..postprocess import is_probe_key, log_values
from ..solver import TIME_SCHEMES_1D
from ..tomlio import dumps, loads, read_text
from .widgets import (Binder, PlotCanvas, SciEdit, Vec2, Worker, _points_text,
                      apply_plot_style, combo, debounce, set_combo)

APP_NAME = "microrans"
PAGES = ["Accueil", "Canal 1D", "Maillage", "Physique", "Conditions limites", "Numérique",
         "Calcul", "Résultats"]
MODEL_LABELS = [("laminar", "Laminaire"), ("sa", "Spalart-Allmaras"), ("ke", "k-ε (Launder-Sharma)"),
                ("kw", "k-ω (Wilcox 2006)"), ("sst", "k-ω SST (Menter)"),
                ("sst_gamma", "k-ω SST + transition γ (Menter 2015)")]
BC_LABELS = {"wall": "Paroi", "inlet": "Entrée (vitesse)", "outlet": "Sortie (pression)",
             "symmetry": "Symétrie", "farfield": "Champ lointain",
             "axis": "Axe (axisymétrique)", "pressure_inlet": "Entrée (pression totale)"}
# cas compressibles ([physics] compressible = true) : voir fv2d/compressible.py
COMP_BC_LABELS = {"farfield": "Champ lointain (invariants de Riemann)",
                  "supersonic_inlet": "Entrée supersonique (état imposé)",
                  "inlet": "Entrée subsonique (p0, T0)", "outlet": "Sortie subsonique (p)",
                  "supersonic_outlet": "Sortie supersonique (extrapolation)",
                  "slip_wall": "Paroi glissante (Euler)", "symmetry": "Symétrie",
                  "wall": "Paroi adhérente (T : isotherme)"}
# tableau des conditions aux limites : (en-tête, info-bulle) ; colonnes utilisées par type
BC_COLUMNS = [
    ("Frontière", "Nom de la frontière (patch) dans le maillage"),
    ("Type", "Type de condition aux limites"),
    ("Ux", "Vitesse imposée, composante x (nombre ou formule en x, y) ; paroi : paroi mobile"),
    ("Uy", "Vitesse imposée, composante y (nombre ou formule en x, y)"),
    ("p", "Pression : sortie, champ lointain ; entrée en pression totale : p0 ; sortie d'une conduite "
          "tournante : moyenne=0 (p_mean, profil libre)"),
    ("T", "Température imposée (thermique) ; compressible : T paroi ou T0 d'entrée"),
    ("flux q", "Paroi : flux de chaleur imposé (si T vide)"),
    ("débit Q", "Entrée : débit (remplace U ; vitesse normale uniforme)"),
    ("scalaires", "Valeurs des scalaires, ex. c=1; age=0"),
    ("u_θ ou Ω=…", "Rotation propre : u_θ en entrée, Ω=… (rad/s) pour une paroi tournante"),
    ("Uz", "Vitesse imposée, composante z (cas 3D ; nombre ou formule en x, y, z)"),
    ("repère", "Repère tournant : « fixe » si la vitesse de la ligne est donnée dans le repère du laboratoire "
               "(paroi immobile autour d'une pièce tournante, air au repos à l'entrée) ; vide : vitesse relative"),
]
BC_UZ = 10                       # colonne Uz : affichée après Uy, cas 3D seulement
BC_FRAME = 11                    # colonne « repère » : avec [rotation] seulement
BC_USED = {"wall": {2, 3, 5, 6, 8, 9, 10, 11}, "inlet": {2, 3, 5, 7, 8, 9, 10, 11},
           "pressure_inlet": {4, 5, 8, 9}, "outlet": {4, 8}, "farfield": {2, 3, 4, 5, 8, 10},
           "symmetry": set(), "axis": set()}
COMP_BC_USED = {"outlet": {4}, "inlet": {4, 5}, "wall": {2, 3, 5}}
# clés des formulaires conservées pour un cas compressible (le reste est dans [flow],
# [initial], [boundary] et [solver] : onglet « Fichier de cas »)
COMP_FORM_KEYS = {("solver", "mode"), ("solver", "max_iter"), ("solver", "tol"),
                  ("solver", "t_end"), ("solver", "monitor_tol"),
                  ("physics", "angle_of_attack"), ("physics", "reference_length"),
                  ("initial", "restart")}
MESH_TYPES = [("rectangle", "Rectangle structuré"), ("ogrid", "Structuré en O autour d'un corps"),
              ("cgrid", "Structuré en C autour d'un profil (expérimental)"),
              ("unstructured", "Triangles (non structuré)"),
              ("hybrid", "Hybride : couches de quadrilatères + triangles"),
              ("file", "Importer un fichier (.msh Gmsh 2D ou 3D, .su2)"),
              ("blocks", "Multi-blocs (édition dans l'onglet TOML)"),
              ("box", "Pavé 3D (hexaèdres)"),
              ("disk", "Section circulaire (conduite)"),
              ("hole", "Trou rond avec sa chambre d'entrée (3D)")]
# faces z = z0 / z = z1 d'une extrusion 3D : (valeur, libellé)
EXTRUDE_ENDS = [("periodic", "Périodiques (écoulement invariant ou périodique en z)"),
                ("symmetry", "Symétrie (plans de glissement)"),
                ("wall", "Parois"), ("patch", "Frontières à régler (page Conditions limites)")]
BODY_TYPES = [("circle", "Cercle"), ("rectangle", "Rectangle"), ("ellipse", "Ellipse"),
              ("naca", "Profil NACA 4 chiffres"), ("file", "Contour importé (.dat .csv .svg .dxf)")]
FIELD_LABELS = {"T": "température T", "U_mag": "|U|", "Ux": "U_x", "Uy": "U_y", "Uz": "U_z",
                "p": "pression p", "vorticity":
                "vorticité ω_z", "nut_over_nu": "ν_t / ν", "k": "k", "omega": "ω", "eps": "ε",
                "nu_tilde": "ν̃", "wall_distance": "distance à la paroi",
                "viscosity": "viscosité ν (non newtonien)", "shear_rate": "taux de cisaillement γ̇",
                "U_theta": "vitesse de rotation u_θ", "Mach": "nombre de Mach",
                "rho": "masse volumique ρ", "Cp": "coefficient de pression Cp",
                "entropy": "écart d'entropie (p/p∞)/(ρ/ρ∞)^γ − 1"}
VISCOSITY_MODELS = [("newtonian", "Newtonien (ν constante)"), ("power_law", "Loi puissance"),
                    ("carreau", "Carreau"), ("cross", "Cross"),
                    ("herschel_bulkley", "Herschel-Bulkley (seuil)"), ("bingham", "Bingham (seuil)"),
                    ("casson", "Casson (sang…)")]
# paramètres (clé, libellé) de chaque loi ; nu_min / nu_max communs
VISCOSITY_PARAMS = {"power_law": ("K", "n"), "carreau": ("nu0", "nu_inf", "lambda", "n"),
                    "cross": ("nu0", "nu_inf", "m", "n"), "herschel_bulkley": ("tau_y", "K", "n"),
                    "bingham": ("tau_y", "K"), "casson": ("tau_y", "nu_inf")}
VISCOSITY_LABELS = {"K": "K (consistance, m²/sⁿ⁻¹…)", "n": "n (indice)", "nu0": "ν₀ (γ̇ → 0)",
                    "nu_inf": "ν∞ (γ̇ → ∞)", "lambda": "λ (temps, s)", "m": "m (temps, s)",
                    "tau_y": "τ_y / ρ (seuil)", "nu_max": "ν max (bouchon / borne)",
                    "nu_min": "ν min (borne)"}
VISCOSITY_FORMULAS = {
    "power_law": "ν = K γ̇ⁿ⁻¹ (n < 1 : rhéofluidifiant, n > 1 : rhéoépaississant).",
    "carreau": "ν = ν∞ + (ν₀ − ν∞) [1 + (λγ̇)²]^((n−1)/2) : plateau ν₀ aux faibles "
               "cisaillements, ν∞ aux forts.",
    "cross": "ν = ν∞ + (ν₀ − ν∞) / [1 + (m γ̇)ⁿ].",
    "herschel_bulkley": "ν = (τ_y + K γ̇ⁿ) / γ̇ : ne s'écoule qu'au-delà du seuil τ_y.",
    "bingham": "ν = τ_y / γ̇ + K : seuil τ_y, puis viscosité plastique K.",
    "casson": "ν = (√(τ_y / γ̇) + √ν∞)² (sang, chocolat…)."}

DEFAULT_CASE = {
    "mesh": {"type": "rectangle", "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0, "nx": 48,
             "ny": 48, "names": {"left": "walls", "right": "walls", "bottom": "walls",
                                  "top": "lid"}},
    "physics": {"nu": 0.01, "model": "laminar", "reference_length": 1.0},
    "boundary": {"lid": {"type": "wall", "U": [1.0, 0.0]}, "walls": {"type": "wall"}},
    "solver": {"mode": "steady", "max_iter": 2000, "tol": 1e-6},
    "output": {"directory": "results/nouveau_cas"},
}


# erreurs dont le message est écrit pour l'utilisateur (validation des cas, conditions…)
_USER_ERRORS = ("ValueError", "RuntimeError", "FileNotFoundError", "FloatingPointError",
                "TOMLDecodeError", "MemoryError")


def user_message(msg: str) -> str:
    """Message d'erreur lisible à partir de « Type : message\n\ntrace » (Worker)."""
    head = msg.split("\n\n")[0].strip()
    m = re.match(r"^(\w+)\s*:\s*(.*)$", head, re.S)
    kind, text = (m.group(1), m.group(2)) if m else ("", head)
    if kind == "MemoryError":
        text = ("mémoire insuffisante : réduire le nombre de cellules (ou fermer d'autres "
                "programmes).")
    elif kind == "KeyError":
        text = (f"paramètre manquant dans le cas : {text}. Vérifier l'onglet « Fichier de "
                "cas (TOML) » ou repartir d'un exemple.")
    elif kind not in _USER_ERRORS:
        text = (f"erreur interne inattendue ({head}). Ce n'est probablement pas une erreur "
                "de votre part : merci de la signaler (GitHub → Issues) avec le contenu de "
                "l'onglet « Journal ».")
    text = text[:1].upper() + text[1:]
    return f"{text}\n\nDétails techniques : onglet « Journal »."


def results_root() -> Path:
    return Path(os.environ.get("MICRORANS_RESULTS", Path.home() / "microrans_resultats"))


def _form(parent=None):
    box = QGroupBox(parent) if isinstance(parent, str) else QGroupBox()
    if isinstance(parent, str):
        box.setTitle(parent)
    lay = QFormLayout(box)
    lay.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
    lay.setRowWrapPolicy(QFormLayout.WrapLongRows)       # champ sous le libellé si étroit
    return box, lay


def _note(text):
    lab = QLabel(text)
    lab.setWordWrap(True)
    lab.setStyleSheet("color:#52514e;")
    return lab


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"{APP_NAME} {VERSION} — écoulements 2D et 3D, canal 1D")
        self.resize(1400, 860)
        apply_plot_style()
        self.cfg = copy.deepcopy(DEFAULT_CASE)
        self.case_path: Path | None = None
        self.mesh = None
        self._mesh_of = None                  # réglages du maillage affiché (U14)
        self.solver = None
        self.summary = None
        self.history: list = []
        self.thread = None
        self.worker = None
        self._syncing = False
        self.errors: list[str] = []
        self.quiet = False                      # pas de boîtes de dialogue (auto-test)
        self._build_ui()
        self._build_menu()
        self.assistant = None
        self.load_cfg(self.cfg)
        from .assistant import Assistant                  # arbre du cas, maillage proposé, diagnostic
        self.assistant = Assistant(self)
        self.nav.setCurrentRow(0)

    # ================================================================== interface
    def _build_ui(self):
        self.nav = QListWidget()
        self.nav.setMaximumWidth(190)
        f = QFont()
        f.setPointSize(f.pointSize() + 1)
        self.nav.setFont(f)
        for i, p in enumerate(PAGES):
            self.nav.addItem(QListWidgetItem(f"{i}. {p}" if i else p))
        self.pages = QStackedWidget()
        self.binder = Binder(self)
        self.binder.changed.connect(self._form_changed)
        builders = [self._page_home, self._page_1d, self._page_mesh, self._page_physics,
                    self._page_bc, self._page_numerics, self._page_run, self._page_results]
        for b in builders:
            w = b()
            sc = QScrollArea()
            sc.setWidgetResizable(True)
            sc.setWidget(w)
            self.pages.addWidget(sc)
        self.nav.currentRowChanged.connect(self.pages.setCurrentIndex)
        # thermique, scalaires ou rotation activés ailleurs : colonnes du tableau à jour
        self.nav.currentRowChanged.connect(lambda r: r == 4 and self._style_bc_table())
        self.pages.setMinimumWidth(480)

        self.canvas = PlotCanvas()
        self.toml_edit = QPlainTextEdit()
        self.toml_edit.setFont(QFont("Monospace"))
        tb = QWidget()
        tl = QVBoxLayout(tb)
        tl.addWidget(_note("Fichier de cas complet (même format que « microrans run2d »). "
                           "Modifiez-le puis cliquez « Appliquer » : toutes les options "
                           "avancées sont accessibles ici (maillage multi-blocs, "
                           "raffinements, expressions de vitesse en x, y...)."))
        tl.addWidget(self.toml_edit, 1)
        row = QHBoxLayout()
        b = QPushButton("Appliquer le TOML")
        b.clicked.connect(self._apply_toml)
        row.addWidget(b)
        row.addStretch(1)
        tl.addLayout(row)
        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setFont(QFont("Monospace"))
        self.log_view.setMaximumBlockCount(20000)
        self.tabs = QTabWidget()
        self.tabs.addTab(self.canvas, "Visualisation")
        self.tabs.addTab(tb, "Fichier de cas (TOML)")
        self.tabs.addTab(self.log_view, "Journal")

        split = QSplitter(Qt.Horizontal)
        split.addWidget(self.nav)
        split.addWidget(self.pages)
        split.addWidget(self.tabs)
        split.setStretchFactor(1, 2)                       # réglages : 2/5 de l'espace
        split.setStretchFactor(2, 3)                       # en plus, tracé : 3/5
        split.setSizes([150, 640, 610])
        self.setCentralWidget(split)
        self.progress = QProgressBar()
        self.progress.setMaximumWidth(260)
        self.progress.setVisible(False)
        self.statusBar().addPermanentWidget(self.progress)
        self._toml_timer = debounce(self, 250, self._refresh_toml)
        self.canvas.message("Bienvenue !\nOuvrez un exemple ou créez un cas.")

    def _build_menu(self):
        m = self.menuBar().addMenu("&Fichier")
        for text, key, fn in [("Nouveau cas 2D", QKeySequence.New, self.new_case),
                              ("Ouvrir un cas…", QKeySequence.Open, self.open_case),
                              ("Enregistrer", QKeySequence.Save, self.save_case),
                              ("Enregistrer sous…", QKeySequence.SaveAs, self.save_case_as)]:
            a = QAction(text, self)
            a.setShortcut(key)
            a.triggered.connect(fn)
            m.addAction(a)
        ex = m.addMenu("Exemples")
        for f in sorted(examples_dir().glob("*.toml")):
            a = QAction(f.stem, self)
            a.triggered.connect(lambda _=False, p=f: self.open_case(p))
            ex.addAction(a)
        m.addSeparator()
        a = QAction("Quitter", self)
        a.setShortcut(QKeySequence.Quit)
        a.triggered.connect(self.close)
        m.addAction(a)
        h = self.menuBar().addMenu("&Aide")
        docs = "https://github.com/Kayoouu/Microrans/blob/HEAD/docs/"
        for text, url in [("Premier calcul (tutoriel)", docs + "tutoriel.md"),
                          ("Dépannage : divergence, erreurs, résultats douteux",
                           docs + "depannage.md"),
                          ("Glossaire des termes", docs + "glossaire.md"),
                          ("Toutes les clés du fichier de cas", docs + "reference_cas.md"),
                          ("Maillage 3D avec Gmsh (pas à pas)", docs + "maillage_3d_gmsh.md"),
                          ("Documentation complète (GitHub)",
                           "https://github.com/Kayoouu/Microrans#readme")]:
            a = QAction(text, self)
            a.triggered.connect(lambda _=False, u=url: QDesktopServices.openUrl(QUrl(u)))
            h.addAction(a)
        h.addSeparator()
        a = QAction("À propos", self)
        a.triggered.connect(lambda: QMessageBox.about(self, "À propos", about_text()))
        h.addAction(a)

    # ------------------------------------------------------------------ pages
    def _page_home(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        title = QLabel(f"<h2>{APP_NAME}</h2><p>Simulation d'écoulements en 2D (volumes "
                       "finis) : laminaires ou turbulents (RANS / URANS), thermique, "
                       "scalaires, fluides non newtoniens, compressible ; et canal turbulent "
                       "1D pour comparer les modèles.</p>")
        title.setWordWrap(True)
        lay.addWidget(title)
        lay.addWidget(_note("Pour débuter : ouvrez un exemple de « Commencer ici », puis "
                            "suivez les étapes de la colonne de gauche : « Maillage » "
                            "(Générer le maillage), « Calcul » (Lancer), « Résultats »."))
        # exemples classés, durée indiquée (avant : 22 noms de fichiers en vrac, maillages
        # seuls mélangés aux calculs)
        self.examples = QTreeWidget()
        self.examples.setColumnCount(2)
        self.examples.setHeaderLabels(["Exemple", "Durée"])
        self.examples.headerItem().setToolTip(1, "Ordre de grandeur mesuré (maillage compris) ; "
                                                 "variable selon la machine.")
        self.examples.setRootIsDecorated(False)
        h = self.examples.header()
        h.setSectionResizeMode(0, QHeaderView.Stretch)
        h.setSectionResizeMode(1, QHeaderView.ResizeToContents)
        h.setStretchLastSection(False)
        bold = QFont()
        bold.setBold(True)
        for group, rows in catalog(examples_dir()):
            g = QTreeWidgetItem([group])
            g.setFont(0, bold)
            g.setFlags(Qt.ItemIsEnabled)                     # titre de groupe : pas un cas
            self.examples.addTopLevelItem(g)
            for f, text, dur in rows:
                it = QTreeWidgetItem([text, dur])
                it.setData(0, Qt.UserRole, str(f))
                it.setToolTip(0, f.name)
                it.setTextAlignment(1, Qt.AlignRight | Qt.AlignVCenter)
                g.addChild(it)
            g.setExpanded(True)
        self.examples.itemDoubleClicked.connect(lambda it, _c: self._open_example(it))
        self.examples.currentItemChanged.connect(self._example_selected)
        lay.addWidget(QLabel("<b>Exemples</b>"))
        lay.addWidget(self.examples, 1)
        self.example_info = _note("Sélectionnez un exemple pour voir sa description.")
        lay.addWidget(self.example_info)
        row = QHBoxLayout()
        self.example_open = QPushButton("Ouvrir l'exemple")
        self.example_open.setEnabled(False)
        self.example_open.clicked.connect(lambda: self._open_example(self.examples.currentItem()))
        row.addWidget(self.example_open)
        for text, fn in [("Nouveau cas 2D", self.new_case), ("Ouvrir un cas…", self.open_case),
                         ("Canal 1D", lambda: self.nav.setCurrentRow(1))]:
            b = QPushButton(text)
            b.clicked.connect(fn)
            row.addWidget(b)
        lay.addLayout(row)
        return w

    def _example_selected(self, it, _prev=None):
        path = it.data(0, Qt.UserRole) if it is not None else None
        self.example_open.setEnabled(bool(path))
        if path:
            text = header(Path(path), commands=False)
            if len(text) > 500:                     # suite : onglet « Fichier de cas »
                cut = text.rfind(". ", 0, 500)
                text = text[:cut + 1 if cut > 0 else 500] + " […]"
            self.example_info.setText(f"<b>{html.escape(Path(path).name)}</b> — "
                                      f"{html.escape(text)}")

    def _open_example(self, it):
        path = it.data(0, Qt.UserRole) if it is not None else None
        if path:
            self.open_case(Path(path))

    def _page_1d(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.addWidget(_note("Canal plan turbulent pleinement développé (1D) : RANS stationnaire "
                            "ou URANS à gradient de pression pulsé. Très rapide : idéal pour "
                            "comparer les modèles de turbulence."))
        box, f = _form("Modèles")
        self.c1d_models = {}
        grid = QGridLayout()                               # 2 colonnes (pas de débordement)
        for i, (key, label) in enumerate(MODEL_LABELS[1:]):
            cb = self._check(label, key == "sa")
            self.c1d_models[key] = cb
            grid.addWidget(cb, i // 2, i % 2)
        f.addRow(grid)
        lay.addWidget(box)
        box, f = _form("Écoulement et maillage")
        self.c1d_retau = SciEdit(395.0)
        self.c1d_n = SciEdit(192)
        self.c1d_y1 = SciEdit(0.2)
        f.addRow("Re_τ = u_τ h / ν", self.c1d_retau)
        f.addRow("Nombre de mailles", self.c1d_n)
        f.addRow("y⁺ de la 1re maille", self.c1d_y1)
        self.c1d_mode = combo([("rans", "RANS stationnaire"), ("urans", "URANS pulsé")])
        f.addRow("Calcul", self.c1d_mode)
        lay.addWidget(box)
        box, f = _form("URANS : forçage f = 1 + A sin(ωt)")
        self.c1d_omega = SciEdit(0.01)
        self.c1d_amp = SciEdit(10.0)
        self.c1d_steps = SciEdit(64)
        self.c1d_scheme = combo([(k, f"{k} — {v}") for k, v in TIME_SCHEMES_1D.items()])
        set_combo(self.c1d_scheme, "sdirk2")
        f.addRow("ω⁺ (pulsation, unités de paroi)", self.c1d_omega)
        f.addRow("Amplitude A", self.c1d_amp)
        f.addRow("Pas par période", self.c1d_steps)
        f.addRow("Schéma en temps", self.c1d_scheme)
        lay.addWidget(box)
        b = QPushButton("Lancer le calcul 1D")
        b.clicked.connect(self.run_1d)
        lay.addWidget(b)
        self.c1d_status = _note("")
        lay.addWidget(self.c1d_status)
        lay.addStretch(1)
        return w

    def _page_mesh(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        B = self.binder
        box, f = _form("Type de maillage")
        self.mesh_type = B.combo(("mesh", "type"), MESH_TYPES, "rectangle")
        self.mesh_type.currentIndexChanged.connect(self._mesh_type_changed)
        f.addRow(self.mesh_type)
        lay.addWidget(box)
        # rectangle
        self.box_rect, f = _form("Rectangle")
        f.addRow("x min / x max", self._pair(B.sci(("mesh", "x0"), 0.0), B.sci(("mesh", "x1"), 1.0)))
        f.addRow("y min / y max", self._pair(B.sci(("mesh", "y0"), 0.0), B.sci(("mesh", "y1"), 1.0)))
        f.addRow("Cellules nx / ny", self._pair(B.int(("mesh", "nx"), 48, 1), B.int(("mesh", "ny"), 48, 1)))
        # 2 composantes (rectangle) ou 3 (pavé) : voir _mesh_type_changed
        self.grading_edit = B.vec(("mesh", "grading"), (1.0, 1.0), follow_dim=True,
                                   z_default=1.0)
        self.grading_label = QLabel("Progression (dernière/1re) x, y")
        f.addRow(self.grading_label, self.grading_edit)
        for side, lab in [("left", "gauche"), ("right", "droite"), ("bottom", "bas"), ("top", "haut")]:
            f.addRow(f"Nom du bord {lab}", B.text(("mesh", "names", side), side))
        lay.addWidget(self.box_rect)
        # pavé 3D : x, y et noms du groupe rectangle, plus z
        self.box_z, f = _form("Pavé 3D : direction z")
        f.addRow("z min / z max", self._pair(B.sci(("mesh", "z0"), 0.0), B.sci(("mesh", "z1"), 1.0)))
        f.addRow("Cellules nz", B.int(("mesh", "nz"), 16, 1))
        for side, lab in [("back", "arrière (z min)"), ("front", "avant (z max)")]:
            f.addRow(f"Nom de la face {lab}", B.text(("mesh", "names", side), side))
        lay.addWidget(self.box_z)
        # O-grid
        self.box_ogrid, f = _form("Maillage en O (un seul corps)")
        f.addRow("Cellules autour du corps", B.int(("mesh", "n_around"), 128, 8))
        f.addRow("Cellules radiales", B.int(("mesh", "n_radial"), 64, 4))
        f.addRow("Rayon du champ lointain", B.sci(("mesh", "farfield_radius"), 20.0))
        f.addRow("Épaisseur 1re maille", B.sci(("mesh", "first_height"), 1e-3))
        self.wake_row = B.int(("mesh", "n_wake"), 32, 1)
        f.addRow("Cellules le long du sillage (en C)", self.wake_row)
        lay.addWidget(self.box_ogrid)
        # section circulaire
        self.box_disk, f = _form("Section circulaire")
        f.addRow("Rayon", B.sci(("mesh", "radius"), 0.5))
        f.addRow("Cellules par côté du carré central (tour : 4 fois plus)", B.int(("mesh", "n_side"), 12, 2))
        f.addRow("Couches autour du carré", B.int(("mesh", "n_radial"), 12, 1))
        f.addRow("Épaisseur 1re maille (vide = couches égales)",
                 B.sci(("mesh", "first_height"), None, True, "couches égales"))
        f.addRow("Nom de la paroi", B.text(("mesh", "name"), "wall"))
        f.addRow(_note("Pour une conduite : cocher l'extrusion 3D plus bas."))
        lay.addWidget(self.box_disk)
        # trou rond et sa chambre d'alimentation (3D)
        self.box_hole, f = _form("Trou rond d'axe z et sa chambre d'entrée (3D)")
        f.addRow("Trou : diamètre / longueur",
                 self._pair(B.sci(("mesh", "diameter"), 1.0), B.sci(("mesh", "length"), 10.0)))
        f.addRow("Chambre : diamètre / longueur (vide = 4 et 2 diamètres du trou)",
                 self._pair(B.sci(("mesh", "chamber_diameter"), None, True, "4 diamètres"),
                            B.sci(("mesh", "chamber_length"), None, True, "2 diamètres")))
        f.addRow("Mailles par côté du carré central (tour : 4 fois plus)", B.int(("mesh", "n_side"), 8, 2))
        f.addRow("Couches autour du carré / couronnes de la chambre",
                 self._pair(B.int(("mesh", "n_radial"), 12, 1), B.int(("mesh", "n_chamber"), 12, 1)))
        f.addRow("Mailles selon z : trou / chambre",
                 self._pair(B.int(("mesh", "nz"), 40, 1), B.int(("mesh", "nz_chamber"), 16, 1)))
        f.addRow("1re maille : paroi du trou / face percée",
                 self._pair(B.sci(("mesh", "first_height"), None, True, "diamètre / 50"),
                            B.sci(("mesh", "first_dz"), None, True, "comme la paroi")))
        self.hole_note = _note("")
        f.addRow(self.hole_note)
        f.addRow(_note("Le trou va de z = 0 (arête vive) à z = longueur, la chambre est en z < 0. Frontières : inlet "
                       "(entrée de la chambre), chamber (sa paroi), plate (face percée), hole (paroi du trou), "
                       "outlet. Trou radial tournant : page Physique, axe de rotation perpendiculaire à z (par "
                       "exemple 0, 1, 0) passant par un point (0, 0, −rayon de l'entrée)."))
        lay.addWidget(self.box_hole)
        # non structuré / hybride
        self.box_unst, f = _form("Tailles (triangles)")
        f.addRow("Taille max (loin)", B.sci(("mesh", "h_max"), 1.0))
        f.addRow("Taille sur les corps", B.sci(("mesh", "h_surface"), 0.05))
        f.addRow("Angle max entre mailles des corps (°)",
                 B.sci(("mesh", "surface_angle"), 6.0))
        f.addRow("Croissance avec la distance", B.sci(("mesh", "growth"), 0.2))
        lay.addWidget(self.box_unst)
        self.box_layers, f = _form("Couches limites (hybride)")
        f.addRow("Nombre de couches", B.int(("mesh", "layers", "n"), 10, 1))
        f.addRow("Épaisseur 1re couche", B.sci(("mesh", "layers", "first_height"), 1e-3))
        f.addRow("Raison géométrique", B.sci(("mesh", "layers", "ratio"), 1.2))
        lay.addWidget(self.box_layers)
        self.box_domain, f = _form("Domaine de calcul (rectangle)")
        f.addRow("x min / x max", self._pair(B.sci(("domain", "x0"), -10.0), B.sci(("domain", "x1"), 30.0)))
        f.addRow("y min / y max", self._pair(B.sci(("domain", "y0"), -10.0), B.sci(("domain", "y1"), 10.0)))
        for side, lab, d in [("left", "gauche", "inlet"), ("right", "droite", "outlet"),
                             ("bottom", "bas", "bottom"), ("top", "haut", "top")]:
            f.addRow(f"Nom du bord {lab}", B.text(("domain", "names", side), d))
        lay.addWidget(self.box_domain)
        self.box_file, f = _form("Fichier de maillage")
        self.mesh_path = B.text(("mesh", "path"), "")
        bb = QPushButton("Parcourir…")
        bb.clicked.connect(self._browse_mesh)
        self.mesh_path.editingFinished.connect(self._mesh_path_changed)
        f.addRow(self._pair(self.mesh_path, bb))
        self.mesh_scale = B.sci(("mesh", "scale"), 1.0)
        self.mesh_scale.setToolTip("Facteur appliqué aux coordonnées du fichier : 0.001 pour une "
                                   "géométrie dessinée en mm (calcul en m). Vérifier "
                                   "l'étendue affichée après « Générer le maillage ».")
        f.addRow("Échelle", self.mesh_scale)
        self.file_note = _note("")
        f.addRow(self.file_note)
        lay.addWidget(self.box_file)
        # corps
        self.box_bodies = QGroupBox("Objets (corps solides)")
        bl = QVBoxLayout(self.box_bodies)
        self.body_list = QListWidget()
        self.body_list.setMaximumHeight(110)
        self.body_list.currentRowChanged.connect(self._body_selected)
        bl.addWidget(self.body_list)
        row = QHBoxLayout()
        self.body_buttons = []
        for text, fn in [("Ajouter", self._body_add), ("Supprimer", self._body_remove)]:
            b = QPushButton(text)
            b.clicked.connect(fn)
            row.addWidget(b)
            self.body_buttons.append(b)
        bl.addLayout(row)
        bf = QFormLayout()
        self.b_type = combo(BODY_TYPES)
        self.b_name = QLineEdit_("body")
        self.b_center = Vec2((0.0, 0.0))
        self.b_radius = SciEdit(0.5)
        self.b_ab = Vec2((1.0, 0.5))
        self.b_corners = Vec2((-0.5, -0.5))
        self.b_corners2 = Vec2((0.5, 0.5))
        self.b_code = QLineEdit_("0012")
        self.b_chord = SciEdit(1.0)
        self.b_path = QLineEdit_("")
        self.b_inc = SciEdit(0.0)
        self.b_translate = Vec2((0.0, 0.0))
        self.b_rows = {}
        for key, label, wdg in [("type", "Type", self.b_type), ("name", "Nom du patch", self.b_name),
                                ("center", "Centre", self.b_center), ("radius", "Rayon", self.b_radius),
                                ("ab", "Demi-axes a, b", self.b_ab), ("c0", "Coin (x0, y0)", self.b_corners),
                                ("c1", "Coin (x1, y1)", self.b_corners2), ("code", "Code NACA", self.b_code),
                                ("chord", "Corde", self.b_chord), ("path", "Fichier du contour", self.b_path),
                                ("incidence", "Incidence (°)", self.b_inc),
                                ("translate", "Translation", self.b_translate)]:
            lab = QLabel(label)
            bf.addRow(lab, wdg)
            self.b_rows[key] = (lab, wdg)
        bl.addLayout(bf)
        for wdg in (self.b_center, self.b_radius, self.b_ab, self.b_corners, self.b_corners2,
                    self.b_chord, self.b_inc, self.b_translate):
            wdg.valueChanged.connect(self._body_changed)
        for wdg in (self.b_name, self.b_code, self.b_path):
            wdg.textChanged.connect(self._body_changed)
        self.b_type.currentIndexChanged.connect(self._body_changed)
        lay.addWidget(self.box_bodies)
        # extrusion 3D de n'importe quel maillage 2D ([mesh.extrude])
        self.box_extrude, f = _form("3D : extrusion selon z")
        self.extrude_on = self._check("Extruder le maillage 2D en 3D (hexaèdres, prismes)",
                                      False)
        self.extrude_on.toggled.connect(self._extrude_toggled)
        f.addRow(self.extrude_on)
        self.ext_z0, self.ext_z1 = SciEdit(0.0), SciEdit(1.0)
        self.ext_nz = QSpinBox()
        self.ext_nz.setRange(1, 10 ** 5)
        self.ext_nz.setValue(8)
        self.ext_ends = combo(EXTRUDE_ENDS)
        f.addRow("z min / z max", self._pair(self.ext_z0, self.ext_z1))
        f.addRow("Couches nz", self.ext_nz)
        f.addRow("Faces z min / z max", self.ext_ends)
        f.addRow(_note("Une couche entre deux plans de symétrie redonne exactement le 2D ; "
                       "plusieurs couches : écoulement 3D (voir README, limites 3D)."))
        for wdg in (self.ext_z0, self.ext_z1):
            wdg.valueChanged.connect(self._form_changed)
        self.ext_nz.valueChanged.connect(self._form_changed)
        self.ext_ends.currentIndexChanged.connect(self._form_changed)
        self.ext_widgets = (self.ext_z0, self.ext_z1, self.ext_nz, self.ext_ends)
        lay.addWidget(self.box_extrude)
        self.cut_axis = cut = self.binder.check(("mesh", "cut_axis"), False,
                                                "Couper à l'axe y = 0")
        cut.setToolTip("Axisymétrique : ne garder que la moitié y > 0 du maillage ; la coupe "
                       "devient la frontière « axis ».")
        lay.addWidget(cut)
        row = QHBoxLayout()
        b = QPushButton("Générer le maillage")
        b.clicked.connect(self.generate_mesh)
        row.addWidget(b)
        b = QPushButton("Exporter…")
        b.clicked.connect(self.export_mesh)
        row.addWidget(b)
        lay.addLayout(row)
        self.mesh_info = _note("")
        lay.addWidget(self.mesh_info)
        lay.addStretch(1)
        return w

    def _page_physics(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        B = self.binder
        self.comp_info = _note("")
        self.comp_info.setStyleSheet("color:#0b0b0b; background:#fff4d6; padding:8px;")
        self.comp_info.setVisible(False)
        lay.addWidget(self.comp_info)
        box, f = _form("Fluide (incompressible, grandeurs cinématiques ρ = 1)")
        self.nu_mode = combo([("nu", "Viscosité ν"), ("reynolds", "Nombre de Reynolds")])
        self.nu_mode.currentIndexChanged.connect(self._nu_mode_changed)
        f.addRow("Définir par", self.nu_mode)
        # vide permis : loi non newtonienne sans ν = ν de référence de la loi (avant : 0.01
        # affiché puis écrit dans le cas à la première modification)
        self.nu_edit = B.sci(("physics", "nu"), None, True, "obligatoire")
        self.re_edit = B.sci(("physics", "reynolds"), 100.0)
        f.addRow("ν (m²/s)", self.nu_edit)
        f.addRow("Re = U L / ν", self.re_edit)
        # vide = automatique, même règle qu'en ligne de commande (avant : 1 écrit dans le
        # cas, C_d × 9 sur la conduite carrée par rapport à la ligne de commande, C15)
        uref = B.sci(("physics", "reference_velocity"), None, True,
                     "auto : vitesse d'entrée (ou de paroi mobile), sinon 1")
        uref.setToolTip("Sert à ν = U L / Re et aux coefficients (½ U² A). Vide : vitesse "
                        "d'entrée (moyenne sur la frontière, la plus grande s'il y en a "
                        "plusieurs), sinon vitesse de la paroi mobile, sinon 1.")
        f.addRow("Vitesse de référence U", uref)
        f.addRow("Longueur de référence L", B.sci(("physics", "reference_length"), 1.0))
        f.addRow("Incidence α (°)", B.sci(("physics", "angle_of_attack"), None, True, "0"))
        axi = B.check(("physics", "axisymmetric"), False, "Axisymétrique (x = axe, y = rayon)")
        axi.setToolTip("Écoulement de révolution autour de l'axe x : tuyau, jet, sphère… Le "
                       "maillage doit être dans le demi-plan y ≥ 0.")
        f.addRow(axi)
        swirl = B.check(("physics", "swirl"), False, "Rotation propre u_θ (axisymétrique)")
        swirl.setToolTip("Jet tournant, cyclone, rotor : vitesse azimutale transportée.")
        swirl.toggled.connect(lambda *_: self._syncing or self._bc_changed())
        f.addRow(swirl)
        f.addRow(_note("Incidence : l'écoulement amont (entrées, champ lointain, vitesse "
                       "initiale) est tourné de α ; Cd et Cl sont donnés dans les axes de "
                       "l'écoulement."))
        lay.addWidget(box)
        box, f = _form("Viscosité (fluide non newtonien)")
        self.visc_combo = B.combo(("physics", "viscosity", "model"), VISCOSITY_MODELS,
                                  "newtonian")
        self.visc_combo.currentIndexChanged.connect(self._visc_changed)
        f.addRow("Loi", self.visc_combo)
        self.visc_formula = _note("")
        f.addRow(self.visc_formula)
        # seuls les paramètres de la loi choisie sont affichés : ceux de la loi n'ont pas de
        # défaut (avant : 9 champs « défaut », refus au lancement)
        self.visc_form, self.visc_fields = f, {}
        for key in ("K", "n", "nu0", "nu_inf", "lambda", "m", "tau_y", "nu_max", "nu_min"):
            auto = key in ("nu_min", "nu_max")
            wdg = B.sci(("physics", "viscosity", key), None, True,
                        "auto" if auto else "obligatoire")
            if auto:
                wdg.setToolTip("Vide : 10⁻³ (ν min) ou 10³ (ν max) × ν au cisaillement de "
                               "référence U/L. Fluides à seuil : ν max est la viscosité de la "
                               "zone non cisaillée (bouchon) ; plus elle est grande, plus le "
                               "bouchon est rigide.")
            self.visc_fields[key] = wdg
            f.addRow(VISCOSITY_LABELS[key], wdg)
        self.visc_help = _note("Grandeurs cinématiques (divisées par ρ) ; laminaire "
                               "uniquement. Sans ν ci-dessus, ν de référence = ν(U/L). "
                               "Écoulement entraîné par une force (sans entrée) : relaxation "
                               "U = 1 conseillée.")
        f.addRow(self.visc_help)
        lay.addWidget(box)
        box, f = _form("Turbulence")
        self.model_combo = B.combo(("physics", "model"), MODEL_LABELS, "laminar")
        self.model_combo.currentIndexChanged.connect(self._turb_model_changed)
        f.addRow("Modèle", self.model_combo)
        self.turb_fields = [B.sci(("turbulence", "intensity"), 0.001),
                            B.sci(("turbulence", "viscosity_ratio"), 0.1)]
        f.addRow("Intensité turbulente amont", self.turb_fields[0])
        f.addRow("Rapport ν_t/ν amont", self.turb_fields[1])
        self.wall_treat_combo = B.combo(("solver", "wall_treatment"), [
            ("resolved", "Résolu jusqu'à la paroi (y⁺ ≈ 1)"),
            ("wall_function", "Lois de paroi, Spalding (y⁺ ≈ 30 à 300)")], "resolved")
        f.addRow("Traitement pariétal", self.wall_treat_combo)
        f.addRow(_note("SA : ν̃ = 3ν en amont (recommandation NASA TMR). Lois de paroi : SA, "
                       "k-ω, SST (ni le k-ε bas-Reynolds, ni la transition) ; maillages 3 à "
                       "10× plus légers près des parois, précision ~2-5 % (voir README)."))
        lay.addWidget(box)
        self.box_energy, f = _form("Thermique (équation de l'énergie, Boussinesq)")
        self.energy_on = self._check("Résoudre la température", False)
        self.energy_on.toggled.connect(self._energy_toggled)
        f.addRow(self.energy_on)
        self.energy_fields = [
            ("Prandtl Pr = ν/α", B.sci(("energy", "Pr"), 0.71)),
            ("Prandtl turbulent Pr_t", B.choice(("energy", "Pr_t"), [
                (None, "Automatique (Kays-Crawford ; k-ε : 0.85)"), ("kays-crawford", "Kays-Crawford (variable)"),
                ("kays", "Kays 1994 (métaux liquides)"), (0.85, "0.85"), (0.9, "0.9")])),
            ("β (dilatation ; 0 = sans flottabilité)", B.sci(("energy", "beta"), 0.0)),
            ("Gravité (gx, gy[, gz])", B.vec(("energy", "gravity"), (0.0, -9.81),
                                             follow_dim=True)),
            ("Température de référence", B.sci(("energy", "T_ref"), 0.0)),
            ("ΔT de référence (Nusselt)", B.sci(("energy", "delta_T"), 1.0)),
            ("Repère tournant : cp, J/(kg K)", B.sci(("energy", "cp"), None, True,
                                                     "vide : échauffement par compression négligé"))]
        self.gravity_edit, self.cp_edit = self.energy_fields[3][1], self.energy_fields[6][1]
        for lab, wdg in self.energy_fields:
            f.addRow(lab, wdg)
        f.addRow(_note("Conditions de paroi : colonne T (température imposée) ou q (flux "
                       "entrant) de la page Conditions limites ; sinon adiabatique."))
        lay.addWidget(self.box_energy)
        lay.addWidget(self._rotation_box())
        box, f = _form("Scalaires transportés (concentration, polluant, âge du fluide…)")
        self.scalar_table = QTableWidget(0, 5)
        self.scalar_table.setHorizontalHeaderLabels(["Nom", "Diffusivité D (m²/s)", "Sc_t",
                                                     "Source S", "Valeur initiale"])
        self.scalar_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.scalar_table.setMinimumHeight(110)
        self.scalar_table.itemChanged.connect(lambda *_: self._scalars_changed())
        f.addRow(self.scalar_table)
        row = QHBoxLayout()
        for text, fn in (("Ajouter", self._scalar_add), ("Supprimer", self._scalar_remove)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            row.addWidget(b)
        row.addStretch(1)
        f.addRow(row)
        f.addRow(_note("∂c/∂t + ∇·(Uc) = ∇·((D + ν_t/Sc_t)∇c) + S. Valeurs aux frontières : "
                       "colonne « scalaires » de la page Conditions limites (ex. c=1) ; "
                       "défaut 0 en entrée, flux nul ailleurs. Source S = 1 : âge moyen du "
                       "fluide (temps de séjour). Bilan par frontière dans summary.json."))
        lay.addWidget(box)
        box, f = _form("Zones poreuses (filtres, échangeurs, lits de particules…)")
        self.porous_table = QTableWidget(0, 5)
        self.porous_table.setHorizontalHeaderLabels(["Nom", "Zone", "Darcy d (1/m²)",
                                                     "Forchheimer f (1/m)", "Angle (°)"])
        self.porous_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.porous_table.setMinimumHeight(110)
        self.porous_table.itemChanged.connect(lambda *_: self._porous_changed())
        f.addRow(self.porous_table)
        row = QHBoxLayout()
        for text, fn in (("Ajouter", self._porous_add), ("Supprimer", self._porous_remove)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            row.addWidget(b)
        row.addStretch(1)
        f.addRow(row)
        f.addRow(_note("Zone : « rect x0 x1 y0 y1 », « cercle cx cy r » ou une condition en "
                       "x, y (ex. x > 2). Perte de charge par mètre : ν d U + ½ f U² (d = 1 / "
                       "perméabilité). Anisotrope : « d1, d2 » et « f1, f2 » selon les axes de "
                       "la zone tournés de l'angle. Vitesse reconstruite imprécise (±quelques %) "
                       "dans les 1-2 cellules voisines de la frontière de zone (voir README)."))
        lay.addWidget(box)
        box, f = _form("Disques actuateurs (hélice, éolienne, ventilateur)")
        self.disk_table = QTableWidget(0, 7)
        self.disk_table.setHorizontalHeaderLabels(["Nom", "x0", "x1", "Rayon R", "Moyeu",
                                                   "Poussée T ou CT=…", "Couple Q"])
        self.disk_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.disk_table.setMinimumHeight(90)
        self.disk_table.itemChanged.connect(lambda *_: self._disk_changed())
        f.addRow(self.disk_table)
        row = QHBoxLayout()
        for text, fn in (("Ajouter", self._disk_add), ("Supprimer", self._disk_remove)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            row.addWidget(b)
        row.addStretch(1)
        f.addRow(row)
        f.addRow(_note("Zone mince x0 ≤ x ≤ x1, rayon ≤ R (axe x ; en plan : |y| ≤ R). Poussée T "
                       "(> 0 : pousse le fluide vers +x, hélice ; < 0 : éolienne) en N/(kg/m³), "
                       "ou « CT=0.5 » (éolienne) / « CT=0.3 helice ». Couple Q : axisymétrique "
                       "avec rotation propre. Vitesse au disque et puissance dans summary.json."))
        lay.addWidget(box)
        box, f = _form("Conditions initiales et forces")
        f.addRow("Vitesse initiale (Ux, Uy[, Uz])", B.vec(("initial", "U"), (0.0, 0.0),
                                                          follow_dim=True))
        f.addRow(_note("(0, 0) en stationnaire avec un champ lointain : départ à la vitesse du champ lointain."))
        f.addRow("Perturbation du sillage", B.sci(("initial", "perturbation"), None, True, "0"))
        f.addRow("Force volumique (fx, fy[, fz])", B.vec(("physics", "body_force"), (0.0, 0.0),
                                                          follow_dim=True))
        self.restart_path = B.text(("initial", "restart"), "")
        self.restart_path.setPlaceholderText("vide : démarrer de l'état initial ci-dessus")
        bb = QPushButton("Parcourir…")
        bb.clicked.connect(self._browse_restart)
        f.addRow("Repartir d'un calcul (checkpoint.npz)", self._pair(self.restart_path, bb))
        f.addRow(_note("Même maillage : reprise exacte. Maillage différent : les champs sont "
                       "interpolés (ex. démarrer un maillage fin depuis un calcul grossier)."))
        lay.addWidget(box)
        lay.addStretch(1)
        return w

    def _page_bc(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.addWidget(_note("Une ligne par frontière (patch) du maillage. Paroi : adhérence "
                            "(U = paroi mobile) ; Entrée : U imposée, ou débit Q (vitesse "
                            "normale uniforme ; U ignorée) ; Entrée (pression totale) : colonne "
                            "p = p0 ; Sortie : p imposée ; Champ lointain : U∞ en entrée, p∞ en "
                            "sortie selon le signe de U∞·n. Les composantes de U acceptent des "
                            "expressions en x, y (3D : et z ; ex. 6*y*(1-y)). Cas 3D : colonne "
                            "Uz en plus."))
        self.bc_table = QTableWidget(0, len(BC_COLUMNS))
        self.bc_table.setHorizontalHeaderLabels([c[0] for c in BC_COLUMNS])
        for i, (_, tip) in enumerate(BC_COLUMNS):
            self.bc_table.horizontalHeaderItem(i).setToolTip(tip)
        h = self.bc_table.horizontalHeader()
        h.setSectionResizeMode(QHeaderView.Interactive)
        h.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        h.setDefaultSectionSize(58)
        h.setStretchLastSection(True)
        h.moveSection(BC_UZ, 4)                          # Ux, Uy, Uz côte à côte
        self.bc_table.verticalHeader().setVisible(False)
        self.bc_table.setWordWrap(False)                 # formule longue : info-bulle
        self.bc_table.itemChanged.connect(lambda *_: self._bc_changed())
        lay.addWidget(self.bc_table, 1)
        return w

    def _page_numerics(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        B = self.binder
        box, f = _form("Type de calcul")
        self.mode_combo = B.combo(("solver", "mode"), [("steady", "Stationnaire"),
                                                       ("transient", "Instationnaire")],
                                  "steady")
        self.mode_combo.setToolTip("En turbulent : stationnaire = RANS, instationnaire = URANS. "
                                   "Instationnaire : sillage oscillant, démarrage, écoulement "
                                   "pulsé…")
        self.mode_combo.currentIndexChanged.connect(self._mode_changed)
        f.addRow(self.mode_combo)
        lay.addWidget(box)
        self.box_steady, f = _form("Stationnaire : SIMPLE / SIMPLEC / couplé")
        f.addRow("Algorithme", B.combo(("solver", "algorithm"), [
            ("auto", "Automatique (recommandé)"), ("coupled", "Couplé pression-vitesse (CPU)"),
            ("SIMPLEC", "SIMPLEC"), ("SIMPLE", "SIMPLE")], "auto"))
        f.addRow(_note("Couplé : vitesse et pression résolues ensemble. Mesuré : 2 à 27 fois "
                       "plus rapide en laminaire (plus le maillage est fin, plus le gain est "
                       "grand), 1,4 à 5 fois en turbulent ; plus lent en transition (SST-γ), "
                       "sans gain en convection naturelle. Mémoire : ~1 Go pour 100 000 "
                       "cellules."))
        f.addRow("Sous-relaxation U (vide = auto)", B.sci(("solver", "relax_U"), None, True, "auto"))
        f.addRow("Sous-relaxation turbulence (vide = auto)",
                 B.sci(("solver", "relax_turb"), None, True, "auto"))
        f.addRow("Itérations max", B.int(("solver", "max_iter"), 3000, 1))
        f.addRow("Tolérance des résidus", B.sci(("solver", "tol"), 1e-5))
        f.addRow("Arrêt sur efforts stabilisés (vide = non)",
                 B.sci(("solver", "monitor_tol"), None, True, "ex. 1e-5"))
        f.addRow("Pseudo-transitoire local, Courant (vide = non)",
                 B.sci(("solver", "pseudo_cfl"), None, True, "ex. 200 (canaux très fins)"))
        f.addRow("Démarrage multigrille (niveaux grossiers)",
                 B.int(("solver", "fmg_levels"), 0, 0, 4))
        f.addRow(_note("Multigrille : le cas est d'abord résolu sur des maillages 2, 4… fois "
                       "plus grossiers. Mesuré : cavité 128² 2.5× plus rapide, cylindre 1.4× ; "
                       "sans gain sur la plaque plane turbulente. Maillages générés seulement."))
        lay.addWidget(self.box_steady)
        self.box_transient, f = _form("Instationnaire")
        opts = [("auto", "auto — choix automatique (recommandé)")] + [
            (k, f"{k} — {v['label']}") for k, v in TIME_SCHEMES.items()]
        f.addRow("Schéma en temps", B.combo(("solver", "time_scheme"), opts, "auto"))
        f.addRow("Pas de temps Δt", B.sci(("solver", "dt"), 0.01))
        f.addRow("Temps final", B.sci(("solver", "t_end"), 10.0))
        f.addRow(B.check(("solver", "adjust_dt"), False, "Pas de temps adaptatif (Courant)"))
        f.addRow("Courant visé", B.sci(("solver", "max_co"), 1.0))
        f.addRow("PIMPLE : boucles externes / corrections p",
                 self._pair(B.int(("solver", "n_outer"), 2, 1), B.int(("solver", "n_corr"), 2, 1)))
        f.addRow(_note("Implicite (euler, backward, crankNicolson) : robuste, grands Δt. "
                       "Explicite (rk2-rk4, ab2) : moins cher par pas mais Δt limité par le "
                       "Courant et la diffusion près des parois. Voir docs/schemas_temps.png."))
        lay.addWidget(self.box_transient)
        box, f = _form("Schémas spatiaux et solveurs linéaires")
        f.addRow("Convection U", B.combo(("solver", "convection_U"),
                                         [("kappa", "kappa (κ = 1/3, le plus précis)"),
                                          ("linearUpwind", "linearUpwind (ordre 2)"),
                                          ("linearUpwindLimited",
                                           "linearUpwindLimited (ordre 2 limité)"),
                                          ("upwind", "upwind (ordre 1, robuste)")], "kappa"))
        f.addRow("Convection turbulence", B.combo(
            ("solver", "convection_turb"),
            [("upwind", "upwind (ordre 1, robuste)"),
             ("linearUpwindLimited", "linearUpwindLimited (ordre 2 limité, conseillé en transition)"),
             ("linearUpwind", "linearUpwind (ordre 2)"),
             ("kappa", "kappa (κ = 1/3)")], "upwind"))
        sol = [(s, s) for s in SOLVERS]
        f.addRow("Solveur pression", B.combo(("solver", "solver_p"), sol, "auto"))
        f.addRow("Solveur vitesse / turbulence", B.combo(("solver", "solver_U"), sol, "auto"))
        self.backend_combo = B.combo(("solver", "backend"), [
            ("cpu", "CPU (NumPy / SciPy)"),
            ("cuda", "Carte NVIDIA (CuPy, expérimental)"),
            ("rocm", "Carte AMD, Linux (CuPy-ROCm, expérimental)"),
            ("intel", "Carte / puce Intel Arc, Iris, UHD (dpnp oneAPI, expérimental)")],
            "cpu")
        from ..backend import available, frozen
        for i in range(self.backend_combo.count()):
            if not available(self.backend_combo.itemData(i)):
                item = self.backend_combo.model().item(i)
                item.setEnabled(False)
                item.setText(item.text() + (" — absent de l'exécutable" if frozen()
                                            else " — bibliothèque non installée"))
        f.addRow("Matériel de calcul", self.backend_combo)
        f.addRow(_note("L'exécutable calcule uniquement sur le processeur (CPU)." if frozen()
                       else "Cartes graphiques : bibliothèque à installer (CuPy ou dpnp), "
                       "double précision (FP64) indispensable. Gain seulement pour les gros "
                       "maillages, et PAS garanti (puce intégrée : mémoire partagée avec le "
                       "processeur). Mesurer sur votre machine : microrans devices, puis "
                       "microrans bench --backend intel. Voir le README § 5.3."))
        lay.addWidget(box)
        box, f = _form("Sorties")
        f.addRow("Dossier de résultats", B.text(("output", "directory"), "results/cas"))
        f.addRow(_note(f"Chemin relatif : placé dans {results_root()}"))
        self.probes_edit = B.points(("output", "probes"))
        self.probes_edit.setPlaceholderText("x y ; x y …  (vide : aucune)")
        f.addRow("Sondes (Ux, Uy, p à chaque itération)", self.probes_edit)
        f.addRow("Moyennes temporelles à partir de t =",
                 B.sci(("output", "average_from"), None, True, "vide : non (instationnaire)"))
        f.addRow("Animation GIF (instationnaire)", B.combo(
            ("output", "animate"), [(None, "aucune"), ("vorticity", "vorticité"),
                                    ("U_mag", "|U|"), ("p", "pression"),
                                    ("T", "température"), ("viscosity", "viscosité")], None))
        f.addRow(_note("Animation d'un scalaire : animate = \"nom\" dans l'onglet TOML."))
        lay.addWidget(box)
        lay.addStretch(1)
        return w

    def _page_run(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.addWidget(_note("Le calcul tourne en arrière-plan : l'interface reste utilisable. "
                            "Les résidus (stationnaire) ou les efforts (instationnaire) "
                            "s'affichent en direct."))
        row = QHBoxLayout()
        self.run_btn = QPushButton("Lancer le calcul")
        self.run_btn.clicked.connect(self.run_2d)
        self.stop_btn = QPushButton("Arrêter")
        self.stop_btn.setEnabled(False)
        self.stop_btn.clicked.connect(self.stop)
        self.continue_btn = QPushButton("Continuer le calcul précédent")
        self.continue_btn.setToolTip(
            "Repart de la sauvegarde checkpoint.npz du dossier de résultats. Stationnaire : "
            "« Itérations max » itérations de plus. Instationnaire : jusqu'au nouveau temps final.")
        self.continue_btn.clicked.connect(self.continue_2d)
        row.addWidget(self.run_btn)
        row.addWidget(self.continue_btn)
        row.addWidget(self.stop_btn)
        lay.addLayout(row)
        lay.addWidget(_note("Le calcul est sauvegardé (checkpoint.npz) toutes les 5 minutes, "
                            "à la fin et à l'arrêt : un calcul arrêté ou interrompu peut être "
                            "poursuivi avec « Continuer »."))
        box, f = _form("Polaire / balayage d'un paramètre")
        self.sweep_param = combo([("physics.angle_of_attack", "Incidence α (°) : polaire"),
                                  ("physics.reynolds", "Nombre de Reynolds"),
                                  ("physics.nu", "Viscosité ν")])
        self.sweep_values = QLineEdit_("-4:12:2")
        self.sweep_values.setToolTip("début:fin:pas (fin incluse, ex. -4:12:2) ou liste "
                                     "a, b, c (virgules décimales : a; b; c)")
        self.sweep_cont = QCheckBox("Continuation : chaque point part du précédent")
        self.sweep_cont.setChecked(True)
        self.sweep_jobs = QSpinBox()
        self.sweep_jobs.setRange(1, max(os.cpu_count() or 1, 2))
        self.sweep_jobs.setValue(1)
        self.sweep_jobs.setToolTip(
            "Nombre de points calculés en même temps (un cœur du processeur chacun). "
            f"Cet ordinateur : {os.cpu_count() or 1} cœurs logiques. Avec la continuation, "
            "les valeurs sont découpées en autant de blocs contigus (chacun en continuation).")
        self.sweep_btn = QPushButton("Lancer le balayage")
        self.sweep_btn.clicked.connect(self.run_sweep_gui)
        f.addRow("Paramètre", self.sweep_param)
        f.addRow("Valeurs", self.sweep_values)
        f.addRow(self.sweep_cont)
        f.addRow("Calculs en parallèle", self.sweep_jobs)
        f.addRow(self.sweep_btn)
        f.addRow(_note("Un calcul complet par valeur, sur le même maillage. Résultats : "
                       "balayage.csv, polaire.png et un sous-dossier par point. Points non "
                       "convergés (ex. après le décrochage) : marqueurs creux. Calculs en "
                       "parallèle : un point par cœur (mémoire × nombre de calculs)."))
        lay.addWidget(box)
        self.run_info = _note("")
        lay.addWidget(self.run_info)
        lay.addStretch(1)
        return w

    def _page_results(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        box, f = _form("Champ")
        self.field_combo = combo([("U_mag", "|U|")])
        self.cmap_combo = combo([(c, c) for c in ("viridis", "RdBu_r", "magma", "coolwarm",
                                                  "turbo", "cividis")])
        self.zoom_check = self._check("Zoom sur les corps", True)
        self.mesh_check = self._check("Superposer le maillage", False)
        self.vec_check = self._check("Vecteurs vitesse", False)
        f.addRow("Grandeur", self.field_combo)
        # cas 3D : plan de coupe des figures (axe, cote ; vide : plan médian)
        self.slice_axis = combo([("z", "z ="), ("x", "x ="), ("y", "y =")])
        self.slice_axis.setMinimumContentsLength(4)
        self.slice_axis.setToolTip("Cas 3D : plan de coupe des figures — z = cte (vue x, y), "
                                   "x = cte (vue y, z), y = cte (vue x, z).")
        self.slice_value = SciEdit(None, allow_empty=True, placeholder="plan médian")
        self.slice_value.setToolTip("Cas 3D : cote du plan de coupe (vide : plan médian). "
                                    "Champs complets : fields.vtk dans ParaView.")
        row = QWidget()
        hl = QHBoxLayout(row)
        hl.setContentsMargins(0, 0, 0, 0)
        hl.addWidget(self.slice_axis)
        hl.addWidget(self.slice_value, 1)
        for wid in (self.slice_axis, self.slice_value):
            wid.setEnabled(False)
        self.slice_axis.currentIndexChanged.connect(lambda *_: self._zoom_state())
        f.addRow("Plan de coupe (3D)", row)
        f.addRow("Palette", self.cmap_combo)
        f.addRow(self.zoom_check)
        f.addRow(self.mesh_check)
        f.addRow(self.vec_check)
        b = QPushButton("Tracer le champ")
        b.clicked.connect(self.plot_field)
        f.addRow(b)
        lay.addWidget(box)
        box, f = _form("Distributions pariétales")
        self.wall_combo = combo([])
        self.wall_q = combo([("Cp", "Coefficient de pression Cp"), ("Cf", "Frottement Cf"),
                             ("yplus", "y⁺"), ("q", "Flux de chaleur q"),
                             ("Tw", "Température de paroi")])
        f.addRow("Paroi", self.wall_combo)
        f.addRow("Grandeur", self.wall_q)
        b = QPushButton("Tracer")
        b.clicked.connect(self.plot_wall)
        f.addRow(b)
        lay.addWidget(box)
        box, f = _form("Profil le long d'une ligne (grandeur choisie ci-dessus)")
        self.line_start, self.line_end = Vec2((0.0, 0.0)), Vec2((1.0, 0.0))
        f.addRow("Début (x, y[, z])", self.line_start)
        f.addRow("Fin (x, y[, z])", self.line_end)
        b = QPushButton("Tracer le profil")
        b.clicked.connect(self.plot_line)
        f.addRow(b)
        lay.addWidget(box)
        b = QPushButton("Historique (résidus / efforts)")
        b.clicked.connect(lambda: self._plot_history(final=True))
        lay.addWidget(b)
        self.summary_view = QPlainTextEdit()
        self.summary_view.setReadOnly(True)
        self.summary_view.setFont(QFont("Monospace"))         # tableau des efforts aligné
        self.summary_view.setLineWrapMode(QPlainTextEdit.WidgetWidth)
        self.summary_view.setMinimumHeight(180)
        lay.addWidget(QLabel("<b>Résumé</b>"))
        lay.addWidget(self.summary_view)
        b = self.anim_btn = QPushButton("Ouvrir l'animation")
        b.clicked.connect(self.open_animation)
        # U19 : avant, actif aussi en 3D (pas d'animation) et sans calcul
        b.setEnabled(False)
        b.setToolTip("Calcul instationnaire 2D avec une grandeur animée (Numérique → Sorties "
                     "→ Animation).")
        lay.addWidget(b)
        b = QPushButton("Ouvrir le dossier de résultats")
        b.clicked.connect(lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(str(self.out_dir()))))
        lay.addWidget(b)
        lay.addStretch(1)
        return w

    # ------------------------------------------------------------------ petits outils
    def _check(self, text, value):
        from PySide6.QtWidgets import QCheckBox
        c = QCheckBox(text)
        c.setChecked(value)
        return c

    @staticmethod
    def _pair(a, b):
        w = QWidget()
        lay = QHBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(a)
        lay.addWidget(b)
        return w

    def log(self, text):
        self.log_view.appendPlainText(text)

    def out_dir(self) -> Path:
        d = Path(self.cfg.get("output", {}).get("directory") or "results/cas")
        return d if d.is_absolute() else results_root() / d

    def base_dir(self) -> Path:
        return self.case_path.parent if self.case_path else Path.cwd()

    # ================================================================== cas
    def load_cfg(self, cfg):
        self._syncing = True
        self.cfg = cfg
        ph = cfg.setdefault("physics", {})
        set_combo(self.nu_mode, "reynolds" if "reynolds" in ph and "nu" not in ph else "nu")
        if self._compressible() and cfg.get("solver", {}).get("mode", "steady") == "steady":
            # défauts du solveur compressible, pas ceux du formulaire (incompressible) : sans
            # tol dans le fichier, l'interface calculait à 1e-5, la ligne de commande à 1e-6
            for k in ("tol", "max_iter"):
                cfg.setdefault("solver", {}).setdefault(k, getattr(CompressibleSettings, k))
        self.binder.load(cfg)
        self._load_bodies()
        self._load_extrude()
        self._mesh_type_changed()
        self._nu_mode_changed()
        self._show_derived_nu()
        self._mode_changed()
        self._load_rotation()
        self.energy_on.setChecked("energy" in cfg)
        self._energy_fields_state()
        self._visc_changed()
        self._turb_model_changed()
        self._fill_scalar_table()
        self._fill_porous_table()
        self._fill_disk_table()
        self._fill_bc_table()
        self._show_compressible()
        self._load_sweep()
        self._syncing = False
        self._refresh_toml()
        if self._dim() == 3:
            self.log("Cas 3D : figures dans un plan x, y ou z = constante (page Résultats, "
                     "« Plan de coupe ») ; champs complets dans fields.vtk (ParaView).")

    def _load_sweep(self):
        """[sweep] du cas → page Calcul (avant : ignorée ; l'exemple de polaire ne lançait
        qu'un point avec « Lancer », et le balayage gardait les valeurs par défaut)."""
        sw = self.cfg.get("sweep")
        if not isinstance(sw, dict):
            self.run_info.setText("")
            return
        key = sw.get("parameter")
        if key:
            if self.sweep_param.findData(key) < 0:
                self.sweep_param.addItem(str(key), key)
            set_combo(self.sweep_param, key)
        vals = sw.get("values", sw.get("range"))

        def fmt(v):
            return f"{v:g}" if isinstance(v, (int, float)) else str(v)
        if isinstance(vals, (list, tuple)):
            sep = ":" if "values" not in sw and len(vals) == 3 else ", "
            self.sweep_values.setText(sep.join(fmt(v) for v in vals))
        elif vals is not None:
            self.sweep_values.setText(str(vals))
        if "continuation" in sw:
            self.sweep_cont.setChecked(bool(sw["continuation"]))
        if isinstance(sw.get("jobs"), int):
            self.sweep_jobs.setValue(sw["jobs"])
        self.run_info.setText("Ce cas définit un balayage ([sweep]) : « Lancer le balayage » "
                              "pour l'ensemble des points ; « Lancer » ne calcule qu'un point.")

    def _compressible(self) -> bool:
        return bool(self.cfg.get("physics", {}).get("compressible", False))

    def _show_compressible(self):
        comp = self._compressible()
        self.comp_info.setVisible(comp)
        if comp:
            fl = self.cfg.get("flow", {})
            desc = ", ".join(f"{k} = {fl[k]}" for k in ("mach", "velocity", "pressure",
                                                         "temperature", "density",
                                                         "viscosity", "reynolds", "mu")
                             if k in fl)
            self.comp_info.setText(
                "<b>Cas compressible</b> (solveur en densité, grandeurs SI) : " + desc
                + ". L'écoulement amont ([flow]), l'état initial et les réglages numériques "
                "(flux, limiteur, CFL, schéma implicite) se modifient dans l'onglet « Fichier "
                "de cas » ; les réglages incompressibles de cette page sont ignorés.")

    def _form_changed(self):
        if self._syncing:
            return
        self._store_forms()
        self._hole_size()
        self._toml_timer.start()

    def _hole_size(self):
        """Nombre de mailles du trou, sous le formulaire."""
        m = self.cfg.get("mesh", {})
        if m.get("type") == "hole":
            try:
                n = f"{hole_cells(m):,}".replace(",", " ")
            except (TypeError, ValueError):
                n = "?"
            self.hole_note.setText(f"<b>{n} mailles</b>")

    def _store_forms(self):
        if self._compressible():
            # cas compressible : seuls maillage, sorties et quelques clés génériques
            # viennent des formulaires (sinon ν, U initiale, Δt… incompressibles seraient
            # écrits dans le cas)
            only = {p for p, *_ in self.binder.items if p[0] in ("mesh", "domain", "output")
                    or p in COMP_FORM_KEYS}
            self.binder.store(self.cfg, only=only)
            self._store_extrude()
            self._prune_mesh_keys()
            return
        self.binder.store(self.cfg)
        self._store_extrude()
        self._fit_vectors_to_dim()
        if not self.energy_on.isChecked():
            self.cfg.pop("energy", None)
        self._store_rotation()
        ph = self.cfg.setdefault("physics", {})
        v = ph.get("viscosity") or {}
        model = v.get("model", "newtonian")
        if model == "newtonian":
            ph.pop("viscosity", None)
        else:
            keep = {"model", "nu_min", "nu_max", "relax", "a", "gamma_ref",
                    *VISCOSITY_PARAMS.get(model, ())}
            ph["viscosity"] = {k: val for k, val in v.items() if k in keep}
        if self.nu_mode.currentData() == "nu":
            ph.pop("reynolds", None)
        else:
            ph.pop("nu", None)
        self._show_derived_nu()
        self._prune_mesh_keys()

    def _prune_mesh_keys(self):
        m = self.cfg.setdefault("mesh", {})
        kind = m.get("type", "rectangle")
        keep = {"rectangle": {"x0", "x1", "y0", "y1", "nx", "ny", "grading", "names", "periodic",
                              "patch_types"},
                "box": {"x0", "x1", "y0", "y1", "z0", "z1", "nx", "ny", "nz", "grading", "names",
                        "periodic", "patch_types"},
                "ogrid": {"n_around", "n_radial", "farfield_radius", "first_height", "center",
                          "surface_points"},
                "cgrid": {"n_around", "n_radial", "farfield_radius", "first_height", "n_wake",
                          "wake_length", "surface_points"},
                "unstructured": {"h_max", "h_surface", "surface_angle", "growth", "refinements",
                                 "max_iter"},
                "hybrid": {"h_max", "h_surface", "surface_angle", "growth", "refinements",
                           "max_iter", "layers"},
                "file": {"path", "patch_types", "scale"},
                "disk": {"radius", "n_side", "n_radial", "first_height", "core", "center", "name"},
                "hole": set(HOLE_KEYS),
                "blocks": set()}.get(kind)              # blocs : onglet TOML seulement
        if keep is None:
            return
        managed = {"x0", "x1", "y0", "y1", "nx", "ny", "grading", "names", "n_around",
                   "n_radial", "farfield_radius", "first_height", "h_max", "h_surface", "growth",
                    "surface_angle", "layers", "path", "z0", "z1", "nz", "n_wake", "wake_length",
                    "scale", "surface_points", "radius", "n_side", "core", "name", *HOLE_KEYS}
        for k in list(m):
            if k in managed and k not in keep:
                m.pop(k)
        if kind != "box" and isinstance(m.get("names"), dict):
            for k in ("back", "front"):                  # faces z : pavé seulement
                m["names"].pop(k, None)
        if m.get("scale") == 1.0:                        # valeur par défaut : non écrite
            m.pop("scale")
        if kind in ("box", "hole") or (kind == "file" and self._file_dim() == 3):
            m.pop("extrude", None)
        if kind not in ("unstructured", "hybrid"):
            self.cfg.pop("domain", None)
        if kind in ("rectangle", "file", "blocks", "box", "disk", "hole"):
            self.cfg.pop("bodies", None)

    def _refresh_toml(self):
        self.toml_edit.setPlainText(dumps(self.cfg))

    def _apply_toml(self):
        try:
            cfg = loads(self.toml_edit.toPlainText())
        except Exception as exc:                     # noqa: BLE001
            QMessageBox.warning(self, "TOML invalide", str(exc))
            return
        from ..fv2d.validate import check_case
        try:                                         # structure : chargement impossible
            check_case(cfg, values=False)
        except ValueError as exc:
            QMessageBox.warning(self, "Réglages à corriger", str(exc))
            return
        try:                                         # valeurs : signalées, cas chargé
            notes = check_case(copy.deepcopy(cfg), base_dir=self.base_dir())
        except ValueError as exc:
            notes = [e.removeprefix("Remarque : ") if e.startswith("Remarque : ")
                     else f"À corriger avant de lancer : {e}" for e in str(exc).split("\n")]
        self.load_cfg(cfg)
        self.statusBar().showMessage("Cas mis à jour depuis le TOML", 4000)
        if notes and not self.quiet:
            QMessageBox.information(self, "À vérifier",
                                    "Le cas est chargé. Points à vérifier :\n\n• "
                                    + "\n• ".join(notes))

    def new_case(self):
        self.case_path = None
        self.assistant.reset()
        self._mesh_only_file = False
        self.mesh = None
        self._mesh_of = None                  # réglages du maillage affiché (U14)
        self.load_cfg(copy.deepcopy(DEFAULT_CASE))
        self.nav.setCurrentRow(2)

    def open_case(self, path=None):
        if not path:
            path, _ = QFileDialog.getOpenFileName(self, "Ouvrir un cas", str(examples_dir()),
                                                  "Cas (*.toml *.json)")
            if not path:
                return
        path = Path(path)
        try:
            text, note = read_text(path)             # BOM, Windows-1252 (M20)
            cfg = json.loads(text) if path.suffix == ".json" else loads(text)
        except Exception as exc:                     # noqa: BLE001
            QMessageBox.warning(self, "Lecture impossible", str(exc))
            return
        self.case_path = path
        self.assistant.reset()
        self.mesh = None
        self._mesh_of = None                  # réglages du maillage affiché (U14)
        self.solver = None
        # fichier de maillage seul (exemples mesh_*) : load_cfg y ajoute [physics]…
        mesh_only = not any(k in cfg for k in ("physics", "boundary", "flow"))
        self.load_cfg(cfg)
        self._mesh_only_file = mesh_only
        self.setWindowTitle(f"{APP_NAME} — {path.name}")
        self.log(f"Cas ouvert : {path}")
        if note:
            self.log(f"ATTENTION : {note}")
        self.nav.setCurrentRow(2)
        if cfg.get("mesh", {}).get("type") not in ("blocks",):
            self.canvas.message(f"{path.stem}\nCliquez « Générer le maillage ».")

    def save_case(self):
        if self.case_path is None or examples_dir() in self.case_path.parents:
            return self.save_case_as()
        self._store_forms()
        self.case_path.write_text(dumps(self.cfg), encoding="utf-8")
        self.statusBar().showMessage(f"Enregistré : {self.case_path}", 4000)

    def save_case_as(self):
        path, _ = QFileDialog.getSaveFileName(self, "Enregistrer le cas",
                                              str(results_root() / "cas.toml"), "Cas (*.toml)")
        if path:
            old = self.base_dir()
            self.case_path = Path(path)
            self._store_forms()
            self._follow_relative_files(old, self.case_path.parent)
            self.save_case()

    def _follow_relative_files(self, old: Path, new: Path):
        """U18 : enregistrement dans un autre dossier — fichiers d'entrée relatifs (maillage
        importé, contours [[bodies]] type = "file") copiés à côté du cas, comme `microrans
        examples` ; fichier de reprise (résultat) : chemin rendu absolu. Avant : introuvables
        au maillage suivant."""
        import shutil
        if old.resolve() == new.resolve():
            return
        m = self.cfg.get("mesh") or {}
        refs = [(m, "path", self.mesh_path)] if str(m.get("type")) == "file" else []
        refs += [(b, "path", None) for b in self.cfg.get("bodies") or []
                 if isinstance(b, dict) and b.get("type") == "file"]
        ini = self.cfg.get("initial") or {}
        for d, key, widget in refs + [(ini, "restart", self.restart_path)]:
            rel = Path(str(d.get(key) or ""))
            if not str(d.get(key) or "").strip() or rel.is_absolute():
                continue
            src, dst = old / rel, new / rel
            if not src.is_file():
                continue
            if (d is not ini and ".." not in rel.parts
                    and (not dst.exists() or dst.read_bytes() == src.read_bytes())):
                dst.parent.mkdir(parents=True, exist_ok=True)
                if not dst.exists():
                    shutil.copyfile(src, dst)
                self.log(f"Fichier du cas copié à côté du nouveau cas : {dst}")
            else:                                    # reprise, ou nom déjà pris : absolu
                d[key] = str(src.resolve())
                if widget is not None:
                    widget.blockSignals(True)
                    widget.setText(d[key])
                    widget.blockSignals(False)
                self.log(f"{key} = {d[key]} (chemin absolu : fichier laissé à sa place)")

    # ------------------------------------------------------------------ maillage
    def _mesh_type_changed(self):
        kind = self.mesh_type.currentData()
        box3d, hole = kind == "box", kind == "hole"
        self.box_rect.setTitle("Pavé 3D : directions x et y" if box3d else "Rectangle")
        self.box_z.setVisible(box3d)
        self.box_z.setEnabled(box3d)
        file3d = kind == "file" and self._file_dim() == 3
        self.box_extrude.setVisible(not (box3d or file3d or hole))   # U15 : multi-blocs compris
        if (file3d or hole) and self.extrude_on.isChecked():
            self.extrude_on.blockSignals(True)
            self.extrude_on.setChecked(False)
            self.extrude_on.blockSignals(False)
        self.cut_axis.setVisible(not (file3d or hole))
        if (file3d or hole) and self.cut_axis.isChecked():
            self.cut_axis.setChecked(False)
        self._file_note(kind)
        self.grading_edit.set_dim(3 if box3d else 2)
        self.grading_label.setText("Progression (dernière/1re) x, y" + (", z" if box3d else ""))
        if box3d:
            kind = "rectangle"                       # mêmes champs x, y que le rectangle
        self.box_rect.setVisible(kind == "rectangle")
        oc = kind in ("ogrid", "cgrid")
        self.box_ogrid.setVisible(oc)
        self.box_ogrid.setTitle("Maillage en C (un seul profil)" if kind == "cgrid"
                                else "Maillage en O (un seul corps)")
        self.wake_row.setEnabled(kind == "cgrid")
        self.box_disk.setVisible(kind == "disk")
        self.box_hole.setVisible(hole)
        self.box_unst.setVisible(kind in ("unstructured", "hybrid"))
        self.box_layers.setVisible(kind == "hybrid")
        self.box_domain.setVisible(kind in ("unstructured", "hybrid"))
        self.box_file.setVisible(kind == "file")
        self.box_bodies.setVisible(kind in ("ogrid", "cgrid", "unstructured", "hybrid"))
        for box, on in [(self.box_rect, kind == "rectangle"), (self.box_ogrid, oc),
                        (self.box_disk, kind == "disk"), (self.box_hole, hole),
                        (self.box_unst, kind in ("unstructured", "hybrid")),
                        (self.box_layers, kind == "hybrid"),
                        (self.box_domain, kind in ("unstructured", "hybrid")),
                        (self.box_file, kind == "file")]:
            box.setEnabled(on)
        if kind == "cgrid" and not self.cfg.get("bodies"):
            self.cfg["bodies"] = [{"type": "naca", "code": "0012", "chord": 1.0,
                                   "name": "airfoil"}]
            self._load_bodies()
        elif kind in ("ogrid", "unstructured", "hybrid") and not self.cfg.get("bodies"):
            self.cfg["bodies"] = [{"type": "circle", "center": [0.0, 0.0], "radius": 0.5,
                                   "name": "cylinder"}]
            self._load_bodies()
        self._body_buttons_state()
        self._dim_changed()
        self._hole_size()

    # ------------------------------------------------------------------ 3D
    def _dim(self) -> int:
        """Dimension du cas lue dans le formulaire du maillage (pavé, extrusion ou fichier
        3D : 3)."""
        kind = self.mesh_type.currentData()
        if kind in ("box", "hole") or self.extrude_on.isChecked():
            return 3
        if kind != "file":
            return 2
        dim = self._file_dim()
        if dim is None:                              # fichier absent : d'après le cas, pour ne
            bc = (self.cfg.get("boundary") or {}).values()        # pas couper ses vitesses
            dim = 3 if any(isinstance(s, dict) and isinstance(s.get("U"), list)
                           and len(s["U"]) == 3 for s in bc) else 2
        return dim

    def _file_dim(self):
        """Dimension du fichier de maillage du formulaire ; None s'il est absent ou
        illisible (réponse gardée tant que le fichier ne change pas)."""
        from ..fv2d.validate import case_dim
        path = self.mesh_path.text().strip()
        return case_dim({"mesh": {"type": "file", "path": path}}, self.base_dir()) if path \
            else None

    def _file_note(self, kind):
        """Ligne sous le chemin : dimension et taille du fichier, ou pourquoi il est refusé."""
        if kind != "file":
            return
        from ..fv2d.validate import _file_mesh
        path = self.mesh_path.text().strip()
        dim, n, bad = _file_mesh({"path": path}, self.base_dir())
        if bad:
            text = f"<b>Fichier non lu</b> : {html.escape(bad)}"
        elif dim is None:
            text = ("Fichier introuvable." if path else "Gmsh (.msh) : groupes physiques = "
                    "frontières ; pas à pas : docs/maillage_3d_gmsh.md.")
        else:
            text = f"Maillage {dim}D" + (f", {n} cellules." if n else ".")
        self.file_note.setText(text)

    def _mesh_path_changed(self):
        """Nouveau fichier de maillage : 2D ou 3D (vitesses, colonne Uz, plan de coupe,
        extrusion masquée)."""
        QApplication.setOverrideCursor(Qt.WaitCursor)       # gros fichier : quelques secondes
        try:
            self._mesh_type_changed()
        finally:
            QApplication.restoreOverrideCursor()
        self._form_changed()

    def _extrude_toggled(self, on=None):
        if self.extrude_on.isChecked():
            # U15 : avant, extrusion acceptée ici et refusée seulement au lancement
            from ..fv2d.validate import COMP, INC, _check_3d
            errs = []
            _check_3d(self.cfg, COMP if self._compressible() else INC, errs)
            if errs:
                self.extrude_on.blockSignals(True)
                self.extrude_on.setChecked(False)
                self.extrude_on.blockSignals(False)
                msg = (re.sub(r"^Maillage 3D \(.*?\) :", "Extrusion 3D impossible :", errs[0])
                       + " Retirer d'abord ces options (pages correspondantes ou onglet "
                       "« Fichier de cas (TOML) »).")
                self.errors.append(msg)
                if not self.quiet:
                    QMessageBox.information(self, "Extrusion 3D", msg)
                return
        for w in self.ext_widgets:
            w.setEnabled(self.extrude_on.isChecked())
        self._dim_changed()
        self._form_changed()

    def _dim_changed(self):
        """Champs vectoriels à 2 ou 3 composantes, colonne Uz, plan de coupe des résultats."""
        dim = self._dim()
        for _, w, _, kind in self.binder.items:
            if kind == "vec" and getattr(w, "follow_dim", False) and w is not self.grading_edit:
                w.set_dim(dim)
        self.rot_center.set_dim(dim)
        self._rotation_state()
        if hasattr(self, "slice_value"):             # page Résultats construite
            for w in (self.line_start, self.line_end):
                w.set_dim(dim)
            self.slice_axis.setEnabled(dim == 3)
            self.slice_value.setEnabled(dim == 3)
            self._zoom_state()
        if hasattr(self, "bc_table"):
            self._style_bc_table()

    def _zoom_state(self):
        """U19 : « Zoom sur les corps » grisé en coupe x / y (sans effet ; avant : coché, sans
        rien dire)."""
        on = self._dim() == 2 or (self.slice_axis.currentData() or "z") == "z"
        self.zoom_check.setEnabled(on)
        self.zoom_check.setToolTip("" if on else "Coupes x = cte et y = cte : vue complète "
                                   "(zoom pour les coupes z = cte seulement).")

    def _default_profile_line(self, mesh):
        """U19 : profil par défaut à travers le domaine, selon x par son centre (avant :
        (0, 0, 0) → (1, 0, 0), même hors du domaine) ; une ligne saisie est gardée."""
        cur = (tuple(self.line_start.value()), tuple(self.line_end.value()))
        if cur not in (((0.0, 0.0), (1.0, 0.0)), ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0)),
                       getattr(self, "_line_auto", None)):
            return
        lo, hi = mesh.points.min(axis=0), mesh.points.max(axis=0)
        n = 3 - int(np.floor(np.log10(float((hi - lo).max()))))     # 0.000214… → 0 (importé)
        mid = [round(float(c), n) + 0.0 for c in 0.5 * (lo[1:] + hi[1:])]
        self.line_start.set_value([float(lo[0]), *mid])
        self.line_end.set_value([float(hi[0]), *mid])
        self._line_auto = (tuple(self.line_start.value()), tuple(self.line_end.value()))

    def _load_extrude(self):
        e = self.cfg.get("mesh", {}).get("extrude")
        self.extrude_on.blockSignals(True)
        self.extrude_on.setChecked(isinstance(e, dict))
        self.extrude_on.blockSignals(False)
        e = e if isinstance(e, dict) else {}
        for w in self.ext_widgets:
            w.blockSignals(True)
        self.ext_z0.set_value(float(e.get("z0", 0.0)))
        self.ext_z1.set_value(float(e.get("z1", 1.0)))
        self.ext_nz.setValue(int(e.get("nz", 8)))
        ends = "patch"
        pt = e.get("patch_types") or {}
        # faces z renommées (canal_turbulent_3d : z0 / z1) : avant, comparées à back / front
        # littéraux, la périodicité était perdue et le canal calculé fermé (C13)
        names = e.get("names") or {}
        back, front = names.get("back", "back"), names.get("front", "front")
        if any(set(p[:2]) == {back, front} for p in e.get("periodic") or []):
            ends = "periodic"
        elif pt.get(back) == pt.get(front) and pt.get(back) in ("symmetry", "wall"):
            ends = pt[back]
        elif not e:
            ends = "periodic"
        set_combo(self.ext_ends, ends)
        for w in self.ext_widgets:
            w.blockSignals(False)
            w.setEnabled(self.extrude_on.isChecked())

    def _store_extrude(self):
        """[mesh.extrude] depuis le formulaire (faces z : noms back / front par défaut ;
        noms et réglages avancés de l'onglet TOML conservés)."""
        m = self.cfg.setdefault("mesh", {})
        if m.get("type") in ("box", "hole"):
            return
        if not self.extrude_on.isChecked():
            m.pop("extrude", None)
            return
        e = dict(m.get("extrude") or {})
        e.update(z0=self.ext_z0.value() or 0.0, z1=self.ext_z1.value() or 1.0,
                 nz=int(self.ext_nz.value()))
        names = e.get("names") or {}
        back, front = names.get("back", "back"), names.get("front", "front")
        ends = self.ext_ends.currentData()
        per = [p for p in e.get("periodic") or [] if set(p[:2]) != {back, front}]
        pt = {k: v for k, v in (e.get("patch_types") or {}).items() if k not in (back, front)}
        if ends == "periodic":
            per.append([back, front])
        elif ends in ("symmetry", "wall"):
            pt.update({back: ends, front: ends})
        for key, val in (("periodic", per), ("patch_types", pt)):
            if val:
                e[key] = val
            else:
                e.pop(key, None)
        m["extrude"] = e

    def _fit_vectors_to_dim(self):
        """Vitesses des conditions aux limites à 2 ou 3 composantes selon le cas (passage
        2D ↔ 3D : U = [1, 0] devient [1, 0, 0], et inversement)."""
        dim = self._dim()
        for spec in (self.cfg.get("boundary") or {}).values():
            U = spec.get("U") if isinstance(spec, dict) else None
            if isinstance(U, list) and len(U) in (2, 3) and len(U) != dim:
                spec["U"] = (U + [0.0])[:3] if dim == 3 else U[:2]
        # U15 : sondes et lignes de profil aussi (avant : refus au lancement, après le
        # maillage) ; z ajouté = milieu du domaine en z
        m = self.cfg.get("mesh") or {}
        e = m.get("extrude") if isinstance(m.get("extrude"), dict) else m
        try:
            zm = 0.5 * (float(e.get("z0", 0.0)) + float(e.get("z1", 1.0)))
            if m.get("type") == "file" and e is m:   # étendue connue une fois le maillage lu
                P = self.mesh.points if getattr(self.mesh, "dim", 2) == 3 else None
                zm = 0.0 if P is None else 0.5 * float(P[:, 2].min() + P[:, 2].max())
        except (TypeError, ValueError):
            zm = 0.0

        def fit(p):
            if (isinstance(p, list) and len(p) in (2, 3) and len(p) != dim
                    and all(isinstance(c, (int, float)) for c in p)):
                return [*p, zm] if dim == 3 else p[:2]
            return p
        oc = self.cfg.get("output") or {}
        pr = oc.get("probes")
        if isinstance(pr, list) and [fit(p) for p in pr] != pr:
            oc["probes"] = [fit(p) for p in pr]
            self.probes_edit.blockSignals(True)
            self.probes_edit.setText(_points_text(oc["probes"]))
            self.probes_edit.blockSignals(False)
        for ln in oc.get("lines") or []:
            if isinstance(ln, dict):
                for k in ("start", "end"):
                    if k in ln:
                        ln[k] = fit(ln[k])

    def _body_buttons_state(self):
        """Maillage en O ou en C : un seul corps (avant : « Ajouter » en créait un second,
        refusé seulement au maillage)."""
        add = self.body_buttons[0]
        one = (self.mesh_type.currentData() in ("ogrid", "cgrid")
               and len(self.cfg.get("bodies", [])) >= 1)
        add.setEnabled(not one)
        add.setToolTip("Le maillage en O ou en C entoure un seul corps : choisir « Non "
                       "structuré » ou « Hybride » pour en placer plusieurs." if one else
                       "Nouveau cercle placé à droite des corps existants, sans recouvrement.")

    def _browse_mesh(self):
        path, _ = QFileDialog.getOpenFileName(self, "Maillage", "", "Maillages (*.msh *.su2)")
        if path:
            self.mesh_path.setText(path)
            self._mesh_path_changed()

    def _load_bodies(self):
        self.body_list.blockSignals(True)
        self.body_list.clear()
        for b in self.cfg.get("bodies", []):
            kind = b.get("type") or "type manquant"     # cas écrit à la main (TOML)
            self.body_list.addItem(f"{b.get('name', kind)} ({kind})")
        self.body_list.blockSignals(False)
        if self.cfg.get("bodies"):
            self.body_list.setCurrentRow(0)
            self._body_selected(0)

    def _body_selected(self, row):
        bodies = self.cfg.get("bodies", [])
        if not 0 <= row < len(bodies):
            return
        b = bodies[row]
        self._body_sync = True
        set_combo(self.b_type, b.get("type", "circle"))
        self.b_name.setText(b.get("name", ""))
        self.b_center.set_value(b.get("center", (0.0, 0.0)))
        self.b_radius.set_value(b.get("radius", 0.5))
        self.b_ab.set_value((b.get("a", 1.0), b.get("b", 0.5)))
        self.b_corners.set_value((b.get("x0", -0.5), b.get("y0", -0.5)))
        self.b_corners2.set_value((b.get("x1", 0.5), b.get("y1", 0.5)))
        self.b_code.setText(str(b.get("code", "0012")))
        self.b_chord.set_value(b.get("chord", 1.0))
        self.b_path.setText(b.get("path", ""))
        self.b_inc.set_value(b.get("incidence", 0.0))
        self.b_translate.set_value(b.get("translate", (0.0, 0.0)))
        self._body_sync = False
        self._body_fields()

    def _body_fields(self):
        t = self.b_type.currentData()
        show = {"circle": {"center", "radius"}, "rectangle": {"c0", "c1"},
                "ellipse": {"center", "ab"}, "naca": {"code", "chord"}, "file": {"path"}}[t]
        for key, (lab, wdg) in self.b_rows.items():
            vis = key in ("type", "name", "incidence", "translate") or key in show
            lab.setVisible(vis)
            wdg.setVisible(vis)

    def _body_changed(self):
        self._body_fields()
        if getattr(self, "_body_sync", False):
            return
        row = self.body_list.currentRow()
        bodies = self.cfg.setdefault("bodies", [])
        if not 0 <= row < len(bodies):
            return
        t = self.b_type.currentData()
        if bodies[row].get("type") != t and t != "file":
            self._place_like(bodies[row], t)
        b = {"type": t, "name": self.b_name.text().strip() or t}
        if t == "circle":
            b.update(center=self.b_center.value(), radius=self.b_radius.value() or 0.5)
        elif t == "rectangle":
            (x0, y0), (x1, y1) = self.b_corners.value(), self.b_corners2.value()
            b.update(x0=x0, y0=y0, x1=x1, y1=y1)
        elif t == "ellipse":
            a, bb = self.b_ab.value()
            b.update(center=self.b_center.value(), a=a, b=bb)
        elif t == "naca":
            b.update(code=self.b_code.text().strip() or "0012", chord=self.b_chord.value() or 1.0)
        else:
            b.update(path=self.b_path.text().strip())
        if self.b_inc.value():
            b["incidence"] = self.b_inc.value()
        if any(self.b_translate.value()):
            b["translate"] = self.b_translate.value()
        bodies[row] = b
        self.body_list.item(row).setText(f"{b['name']} ({t})")
        self._toml_timer.start()

    def _place_like(self, old: dict, t: str):
        """Changement de type d'un corps : nouvelle forme au même endroit et de même taille
        (avant : valeurs par défaut des champs, souvent posées sur le premier corps)."""
        from ..mesh2d.geometry import shape_from_dict
        try:
            x0, y0, x1, y1 = shape_from_dict(dict(old)).bbox()
        except Exception:
            return                                  # ancienne forme incomplète
        cx, cy, h = 0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * max(x1 - x0, y1 - y0)

        def r(v):
            return float(f"{v:.6g}")
        self._body_sync = True
        try:
            self.b_inc.set_value(0.0)               # rotation autour de l'origine : déplacerait
            self.b_translate.set_value((0.0, 0.0))
            if t == "circle":
                self.b_center.set_value((r(cx), r(cy)))
                self.b_radius.set_value(r(h))
            elif t == "rectangle":
                self.b_corners.set_value((r(cx - h), r(cy - h)))
                self.b_corners2.set_value((r(cx + h), r(cy + h)))
            elif t == "ellipse":
                self.b_center.set_value((r(cx), r(cy)))
                self.b_ab.set_value((r(h), r(h / 2)))
            elif t == "naca":                       # bord d'attaque en (0, 0) avant translation
                self.b_chord.set_value(r(2 * h))
                self.b_translate.set_value((r(cx - h), r(cy)))
        finally:
            self._body_sync = False

    def _body_add(self):
        """Nouveau cercle à droite des corps existants, de taille comparable (avant : posé
        exactement sur le premier corps)."""
        from ..mesh2d.geometry import shape_from_dict
        bodies = self.cfg.setdefault("bodies", [])
        boxes = []
        for b in bodies:
            try:
                boxes.append(shape_from_dict(dict(b)).bbox())
            except Exception:
                continue                            # contour en fichier, cas incomplet
        if boxes:
            x1 = max(b[2] for b in boxes)
            y0, y1 = min(b[1] for b in boxes), max(b[3] for b in boxes)
            r = 0.25 * max(max(b[2] - b[0], b[3] - b[1]) for b in boxes)   # plus grand corps
            r = max(r, 1e-3)
            center = [float(f"{x1 + 3 * r:.6g}"), float(f"{0.5 * (y0 + y1):.6g}")]
            r = float(f"{r:.6g}")
        else:
            center, r = [0.0, 0.0], 0.5
        names = {b.get("name") for b in bodies}
        i = len(bodies) + 1
        while f"body{i}" in names:
            i += 1
        bodies.append({"type": "circle", "center": center, "radius": r, "name": f"body{i}"})
        self._load_bodies()
        self.body_list.setCurrentRow(len(bodies) - 1)
        self._body_buttons_state()
        self._toml_timer.start()

    def _body_remove(self):
        row = self.body_list.currentRow()
        if 0 <= row < len(self.cfg.get("bodies", [])):
            self.cfg["bodies"].pop(row)
            self._load_bodies()
            self._body_buttons_state()
            self._toml_timer.start()

    def generate_mesh(self):
        self._store_forms()
        cfg = copy.deepcopy(self.cfg)
        self._meshing_sig = self._mesh_sig()
        base = self.base_dir()
        if cfg.get("mesh", {}).get("type") == "file" and cfg["mesh"].get("path"):
            p = Path(cfg["mesh"]["path"])
            if not p.is_absolute() and self.case_path is None:
                cfg["mesh"]["path"] = str(p.resolve())
        if not self._case_ok(cfg, mesh_only=True):
            return

        def job(worker):
            from ..mesh2d.builder import build_mesh
            print("Génération du maillage…")
            return build_mesh(cfg, base_dir=base, verbose=True)
        self._start(job, self._mesh_done, "Maillage en cours…", what="Le maillage")

    def _mesh_done(self, mesh):
        from ..mesh2d.io import extent_text
        self.mesh = mesh
        self._mesh_of = getattr(self, "_meshing_sig", None)
        self.solver = None
        q = mesh.quality()
        types = ", ".join(f"{v} {k}" for k, v in q["cell_types"].items())
        self.mesh_info.setText(
            f"<b>{q['n_cells']} cellules</b> ({types})<br>non-orthogonalité max "
            f"{q['non_orthogonality_max_deg']:.1f}°, moyenne {q['non_orthogonality_mean_deg']:.1f}°"
            f"<br>asymétrie max {q['skewness_max']:.2f}, allongement max "
            f"{q['aspect_ratio_max']:.0f}<br>étendue : {extent_text(mesh)}<br>patches : "
            + ", ".join(patch_label(n, t) for n, t, _ in mesh.all_boundary_patches())
            + "".join(f"<br><b>ATTENTION : {html.escape(w)}</b> (seuil usuel : précision et "
                      "convergence dégradées)" for w in mesh.check()))
        self._sync_bc_with_mesh()
        self._default_profile_line(mesh)
        self.draw_mesh()
        self.log(f"Maillage : {q['n_cells']} cellules.")

    def draw_mesh(self):
        from ..mesh2d.plot import plot_mesh
        if self.mesh is None:
            return
        zoom = self._zoom() if self.zoom_check.isChecked() else None
        if getattr(self.mesh, "dim", 2) == 3:
            self._draw_mesh_3d(zoom)
            return
        ax = self.canvas.axes()
        plot_mesh(self.mesh, ax=ax, zoom=zoom,
                  linewidth=0.25 if self.mesh.n_cells < 30000 else 0.1)
        self.canvas.draw()
        self.tabs.setCurrentIndex(0)

    def _slice(self, mesh=None):
        """Coupe du maillage 3D au plan choisi (page Résultats : axe x, y ou z, cote ; vide :
        plan médian)."""
        from ..mesh3d.slice import slice_mesh
        return slice_mesh(mesh or self.mesh, self.slice_axis.currentData() or "z",
                          self.slice_value.value())

    def _draw_mesh_3d(self, zoom):
        """Maillage 3D : vue d'ensemble des frontières (perspective) avec le plan, et coupe
        x, y ou z = cte (page Résultats)."""
        from ..mesh2d.plot import plot_mesh
        m = self.mesh
        q = m.quality()
        types = ", ".join(f"{v} {k}" for k, v in q["cell_types"].items())
        ax1, ax2 = self.canvas.axes(2)
        self.canvas.fig.delaxes(ax1)
        ax1 = self.canvas.fig.add_subplot(1, 2, 1, projection="3d")
        from mpl_toolkits.mplot3d.art3d import Poly3DCollection
        colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7",
                  "#e34948"]
        for k, (name, ptype, fn) in enumerate(m.all_boundary_patches()):
            fn = np.asarray(fn)
            step = max(1, len(fn) // 4000)           # vue d'ensemble : faces échantillonnées
            polys = [m.points[f[f >= 0]] for f in fn[::step]]
            ax1.add_collection3d(Poly3DCollection(polys, facecolor=colors[k % 8], alpha=0.25,
                                                  edgecolor=colors[k % 8], linewidths=0.2,
                                                  label=patch_label(name, ptype)))
        lo, hi = m.points.min(axis=0), m.points.max(axis=0)
        ax1.set(xlim=(lo[0], hi[0]), ylim=(lo[1], hi[1]), zlim=(lo[2], hi[2]),
                xlabel="x", ylabel="y", zlabel="z")
        # domaine très plat (extrusion d'une couche) : épaisseur affichée ≥ 15 % (lisible)
        ax1.set_box_aspect(np.maximum(hi - lo, 0.15 * np.max(hi - lo)))
        ax1.locator_params(nbins=4)
        ax1.tick_params(labelsize=7, pad=0)
        # U19 : légende sous la vue (avant : sur le dessin), écart avec la coupe (avant :
        # étiquette z collée à la figure voisine)
        ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=7)
        self.canvas.fig.get_layout_engine().set(wspace=0.12)
        ax1.set_title(f"{q['n_cells']} cellules ({types})", fontsize=9)
        try:
            sl = self._slice()
        except ValueError as exc:
            import textwrap
            ax2.axis("off")
            ax2.text(0.5, 0.5, "Coupe impossible :\n" + textwrap.fill(str(exc), 32),
                     ha="center", va="center", fontsize=10, color="#52514e")
        else:
            # plan de coupe dans la vue en perspective (repère visuel)
            a = "xyz".index(sl.axis)
            u, v = [k for k in range(3) if k != a]
            corners = np.zeros((4, 3))
            corners[:, a] = sl.value
            corners[:, u] = [lo[u], hi[u], hi[u], lo[u]]
            corners[:, v] = [lo[v], lo[v], hi[v], hi[v]]
            ax1.add_collection3d(Poly3DCollection([corners], facecolor="#52514e", alpha=0.15,
                                                  edgecolor="#0b0b0b", linewidths=0.8))
            plot_mesh(sl, ax=ax2, zoom=zoom if sl.axis == "z" else None,
                      linewidth=0.25 if sl.n_cells < 30000 else 0.1,
                      show_patches=False, title=f"Coupe {sl.axis} = {sl.value:.4g}")
            ax2.set(xlabel=sl.labels[0], ylabel=sl.labels[1])
        self.canvas.draw()
        self.tabs.setCurrentIndex(0)

    def export_mesh(self):
        if self.mesh is None:
            QMessageBox.information(self, "Exporter", "Générez d'abord le maillage.")
            return
        if getattr(self.mesh, "dim", 2) == 3:          # 3D : VTK seulement
            path, filt = QFileDialog.getSaveFileName(
                self, "Exporter le maillage", str(results_root() / "maillage.vtk"),
                "VTK (*.vtk)")
        else:
            path, filt = QFileDialog.getSaveFileName(
                self, "Exporter le maillage", str(results_root() / "maillage.msh"),
                "Gmsh (*.msh);;SU2 (*.su2);;VTK (*.vtk);;OpenFOAM (dossier polyMesh) (*)")
        if not path:
            return
        from ..mesh2d.io import write_mesh, write_openfoam
        try:
            if "OpenFOAM" in filt:
                write_openfoam(self.mesh, Path(path))
            else:
                write_mesh(self.mesh, Path(path))
            self.statusBar().showMessage(f"Maillage exporté : {path}", 5000)
        except Exception as exc:                     # noqa: BLE001
            QMessageBox.warning(self, "Export impossible", str(exc))

    def _zoom(self):
        from ..fv2d.post import _zoom
        if self.solver is not None:
            steady = self.cfg.get("solver", {}).get("mode", "steady") == "steady"
            return _zoom(self.solver, 4.0 if steady else 14.0)
        if self.mesh is None:
            return None
        walls = [n for n, t, _ in self.mesh.all_boundary_patches()
                 if self.cfg.get("boundary", {}).get(n, {}).get("type") == "wall"
                 or t == "wall"]
        P = self.mesh.points
        pts = [P[np.asarray(e)[np.asarray(e) >= 0]][:, :2]
               for n, t, e in self.mesh.all_boundary_patches() if n in walls]
        if not pts:
            return None
        pts = np.vstack(pts)
        L = float(max(np.ptp(pts[:, 0]), np.ptp(pts[:, 1])))
        bb = (*P[:, :2].min(axis=0), *P[:, :2].max(axis=0))       # x, y (3D : projection)
        if L > 0.5 * max(bb[2] - bb[0], bb[3] - bb[1]):
            return None
        (x0, y0), (x1, y1) = pts.min(axis=0), pts.max(axis=0)
        return (x0 - L, x1 + 4 * L, y0 - 1.5 * L, y1 + 1.5 * L)

    # ------------------------------------------------------------------ physique / CL
    def _nu_mode_changed(self):
        by_nu = self.nu_mode.currentData() == "nu"
        self.nu_edit.setEnabled(by_nu)
        self.re_edit.setEnabled(not by_nu)
        if not self._syncing:
            self._form_changed()

    def _show_derived_nu(self):
        """Champ grisé : ν = U L / Re en mode Reynolds, Re = U L / ν sinon (avant : valeur
        périmée, ex. ν = 0.01 affichée pour Re = 20). Changer de mode garde donc la même
        viscosité."""
        ph = self.cfg.get("physics", {})
        U = self._reference_velocity_estimate()
        try:
            UL = None if U is None else U * float(ph.get("reference_length", 1.0))
        except (TypeError, ValueError):
            return
        by_nu = self.nu_mode.currentData() == "nu"
        given = ph.get("nu" if by_nu else "reynolds")
        ok = isinstance(given, (int, float)) and given > 0 and UL is not None
        (self.re_edit if by_nu else self.nu_edit).set_value(float(f"{UL / given:.6g}") if ok
                                                            else None)

    def _reference_velocity_estimate(self):
        """U_ref du calcul (fv2d.solver.choose_reference_velocity) pour l'affichage de ν
        ou de Re : exacte avec le maillage à jour ; sans maillage, à partir des vitesses
        constantes des conditions aux limites (None si un débit ou une formule décide)."""
        ph = self.cfg.get("physics", {})
        try:
            if ph.get("reference_velocity") is not None:
                return float(ph["reference_velocity"])
        except (TypeError, ValueError):
            return None
        bcs = self.cfg.get("boundary") or {}
        if self.mesh is not None and self._mesh_of == self._mesh_sig():
            from ..fv2d.solver import choose_reference_velocity
            try:
                return choose_reference_velocity(None, self.mesh, bcs,
                                                 bool(ph.get("axisymmetric")))[0]
            except Exception:                    # noqa: BLE001 — affichage seulement
                return None
        speeds = {"inflow": [], "wall": []}
        for spec in bcs.values():
            if not isinstance(spec, dict) or spec.get("type") not in ("inlet", "farfield",
                                                                      "wall"):
                continue
            U = spec.get("U")
            if spec.get("type") == "inlet" and ("flow_rate" in spec or U is None):
                return None
            if U is None:
                continue
            if not all(isinstance(c, (int, float)) for c in U):
                return None
            v = float(np.linalg.norm(U))
            if v > 0.0:
                speeds["wall" if spec["type"] == "wall" else "inflow"].append(v)
        found = speeds["inflow"] or speeds["wall"]
        return max(found) if found else 1.0

    def _energy_toggled(self, on=None):
        on = self.energy_on.isChecked()
        self._energy_fields_state()
        if self._syncing:
            return
        if on:
            self.cfg.setdefault("energy", {})
            self.binder.store(self.cfg)
        else:
            self.cfg.pop("energy", None)
        self._bc_changed()                       # T et q des frontières : écrits ou retirés
        self._toml_timer.start()

    def _energy_fields_state(self):
        on = self.energy_on.isChecked()
        for _, wdg in self.energy_fields:
            wdg.setEnabled(on)
        self.cp_edit.setEnabled(on and self.rot_on.isChecked())       # sans repère tournant : sans effet

    # ------------------------------------------------------------------ repère tournant
    def _rotation_box(self):
        """Page Physique : [rotation] (vitesse en tr/min ou rad/s, axe, centre)."""
        box, f = _form("Repère tournant (force centrifuge et Coriolis)")
        self.rot_on = self._check("Calculer dans un repère tournant", False)
        self.rot_speed = SciEdit(0.0)
        self.rot_unit = combo([("rpm", "tr/min"), ("omega", "rad/s")])
        self.rot_axis = Vec2((0.0, 0.0, 1.0))
        self.rot_center = Vec2((0.0, 0.0))
        f.addRow(self.rot_on)
        f.addRow("Vitesse de rotation", self._pair(self.rot_speed, self.rot_unit))
        f.addRow("Direction de l'axe (x, y, z)", self.rot_axis)
        f.addRow("Un point de l'axe", self.rot_center)
        f.addRow(_note("Vitesses relatives au repère tournant (paroi fixe dans ce repère : U = 0) ; p : pression "
                       "statique. Grandeurs SI si la vitesse est en tr/min. 2D : axe z. Sens : règle de la main "
                       "droite. Entrée ou paroi fixe dans le repère du laboratoire : colonne « repère » de la page "
                       "Conditions limites. Flottabilité centrifuge : β dans la thermique ; la pesanteur (0 par "
                       "défaut ici) doit alors être parallèle à l'axe."))
        self.rot_on.toggled.connect(self._rotation_toggled)
        for w in (self.rot_speed, self.rot_axis, self.rot_center):
            w.valueChanged.connect(self._rotation_changed)
        self.rot_unit.currentIndexChanged.connect(self._rotation_unit_changed)
        return box

    def _rotation_state(self):
        on = self.rot_on.isChecked()
        for w in (self.rot_speed, self.rot_unit, self.rot_center):
            w.setEnabled(on)
        self.rot_axis.setEnabled(on and self._dim() == 3)

    def _load_rotation(self):
        """[rotation] → formulaire ; sans [energy] gravity dans le cas, la pesanteur vaut 0 en repère tournant."""
        spec = self.cfg.get("rotation")
        on = isinstance(spec, dict) and bool(spec)
        self.rot_on.setChecked(on)
        self._rot_error = None
        speed, axis, unit, center = 0.0, (0.0, 0.0, 1.0), "rpm", (0.0, 0.0, 0.0)
        if on:
            unit = "omega" if "omega" in spec else "rpm"
            try:
                if unit == "rpm":
                    speed, axis = float(spec["rpm"]), tuple(float(c) for c in spec.get("axis", axis))
                elif isinstance(spec["omega"], (list, tuple)):
                    w = np.array([float(c) for c in spec["omega"]])
                    speed = float(np.linalg.norm(w))
                    axis = tuple(w / speed) if speed else axis
                else:
                    speed = float(spec["omega"])
                center = tuple(float(c) for c in spec.get("center", center))
                if len(axis) != 3 or len(center) not in (2, 3):
                    raise ValueError
            except (KeyError, TypeError, ValueError):      # valeur illisible : gardée, refusée au lancement
                self._rot_error = dict(spec)
                speed, axis, center = 0.0, (0.0, 0.0, 1.0), (0.0, 0.0, 0.0)
        set_combo(self.rot_unit, unit)
        self.rot_speed.set_value(speed)
        self.rot_axis.set_value(axis)
        self.rot_center.set_value(center)
        self._rot_loaded = self._rotation_values() if on else None
        self._rotation_state()
        if on and "gravity" not in (self.cfg.get("energy") or {}):
            self.gravity_edit.set_value((0.0, 0.0, 0.0))

    def _rotation_values(self):
        return (self.rot_speed.value(), self.rot_unit.currentData(), tuple(self.rot_axis.value()),
                tuple(self.rot_center.value()), self._dim())

    def _store_rotation(self):
        """Formulaire → [rotation] ; inchangé depuis la lecture : table du fichier gardée telle quelle."""
        if not self.rot_on.isChecked():
            self.cfg.pop("rotation", None)
            (self.cfg.get("energy") or {}).pop("cp", None)
            return
        val = self._rotation_values()
        if val == getattr(self, "_rot_loaded", None) and self.cfg.get("rotation"):
            return
        speed, unit, axis, center, dim = val
        speed = float(speed or 0.0)
        out = {"rpm": speed} if unit == "rpm" else {"omega": speed}
        if dim == 3:
            n = float(np.linalg.norm(axis))
            if unit == "rpm":
                out["axis"] = [float(c) for c in axis]
            else:
                out["omega"] = [speed * float(c) / n if n else 0.0 for c in axis]
        out["center"] = [float(c) for c in center[:dim]]
        self.cfg["rotation"], self._rot_loaded = out, val

    def _rotation_changed(self, *_):
        if not self._syncing:
            self._form_changed()

    def _rotation_unit_changed(self, *_):
        """tr/min ↔ rad/s : la valeur affichée est convertie, la rotation reste la même."""
        if self._syncing:
            return
        k = np.pi / 30.0 if self.rot_unit.currentData() == "omega" else 30.0 / np.pi
        self.rot_speed.set_value(float(f"{(self.rot_speed.value() or 0.0) * k:.10g}"))
        self._form_changed()

    def _rotation_toggled(self, on):
        self._rotation_state()
        self._energy_fields_state()
        if self._syncing:
            return
        g = tuple(self.gravity_edit.value())
        if on and g[:2] == (0.0, -9.81):             # pesanteur par défaut : 0 en repère tournant
            self.gravity_edit.set_value((0.0,) * len(g))
            self._rot_g0 = True
        elif not on and getattr(self, "_rot_g0", False) and not any(g):
            self.gravity_edit.set_value((0.0, -9.81, 0.0)[:len(g)])
            self._rot_g0 = False
        self._form_changed()
        self._bc_changed()                           # colonne « repère »
        self._style_bc_table()

    def _turb_model_changed(self, *_):
        """Laminaire : réglages de turbulence sans objet, grisés ; SA : turbulence amont fixe
        (ν̃ = 3ν), grisée ; k-ε bas-Reynolds et transition : lois de paroi impossibles (avant :
        refus au lancement seulement)."""
        model = self.model_combo.currentData() or "laminar"
        for w in self.turb_fields:
            w.setEnabled(model not in ("laminar", "sa"))
        self.wall_treat_combo.setEnabled(model != "laminar")
        item = self.wall_treat_combo.model().item(self.wall_treat_combo.findData("wall_function"))
        no_wf = model in ("ke", "sst_gamma")
        item.setEnabled(not no_wf)
        item.setToolTip("Impossible avec ce modèle : la couche limite doit être résolue "
                        "(y⁺ ≈ 1)." if no_wf else "")
        if not self._syncing:
            self._form_changed()

    def _visc_changed(self, *_):
        model = self.visc_combo.currentData() or "newtonian"
        used = set(VISCOSITY_PARAMS.get(model, ()))
        if model != "newtonian":
            used |= {"nu_max", "nu_min"}
        for key, wdg in self.visc_fields.items():
            wdg.setEnabled(key in used)
            self.visc_form.setRowVisible(wdg, key in used)
        self.visc_formula.setText(VISCOSITY_FORMULAS.get(model, ""))
        self.nu_edit.setPlaceholderText("obligatoire" if model == "newtonian"
                                        else "auto : ν de la loi à γ̇ = U/L")
        for w in (self.visc_formula, self.visc_help):
            self.visc_form.setRowVisible(w, model != "newtonian")
        if not self._syncing:
            self._form_changed()

    def _fill_scalar_table(self):
        self._scalar_sync = True
        sc = self.cfg.get("scalars", {}) or {}
        self.scalar_table.setRowCount(0)
        self.scalar_table.setRowCount(len(sc))
        for r, (name, sp) in enumerate(sc.items()):
            D = sp.get("diffusivity", "")
            if D == "" and "schmidt" in sp:
                D = f"Sc={sp['schmidt']}"
            for c, val in enumerate((name, D, sp.get("Sc_t", ""), sp.get("source", ""),
                                     sp.get("initial", ""))):
                self.scalar_table.setItem(r, c, QTableWidgetItem(str(val)))
        self._scalar_sync = False

    def _scalar_add(self):
        sc = self.cfg.setdefault("scalars", {})
        i = 1
        while f"c{i}" in sc:
            i += 1
        sc[f"c{i}"] = {"diffusivity": 1e-3}
        self._fill_scalar_table()
        self._toml_timer.start()

    def _scalar_remove(self):
        r = self.scalar_table.currentRow()
        sc = self.cfg.get("scalars", {})
        if r < 0 or not sc:
            return
        sc.pop(list(sc)[r], None)
        if not sc:
            self.cfg.pop("scalars", None)
            self._bc_changed()
        self._fill_scalar_table()
        self._toml_timer.start()

    def _scalars_changed(self):
        if getattr(self, "_scalar_sync", False):
            return
        old = self.cfg.get("scalars", {}) or {}
        new = {}

        def cell(r, c):
            it = self.scalar_table.item(r, c)
            txt = it.text().strip() if it else ""
            if not txt:
                return None
            try:
                return float(txt)
            except ValueError:
                return txt                          # expression en x, y
        for r, prev in enumerate(old.values()):
            name = cell(r, 0)
            if not isinstance(name, str):
                name = f"c{r + 1}"
            sp = {k: v for k, v in prev.items() if k in ("scheme",)}
            D = cell(r, 1)
            if isinstance(D, str) and D.lower().startswith("sc="):
                sp["schmidt"] = float(D[3:])
            elif D is not None:
                sp["diffusivity"] = D
            for key, c in (("Sc_t", 2), ("source", 3), ("initial", 4)):
                val = cell(r, c)
                if val is not None:
                    sp[key] = val
            new[name] = sp
        self.cfg["scalars"] = new
        # scalaire renommé : valeurs aux frontières renommées aussi (avant : gardées sous
        # l'ancien nom, donc ignorées, entrée à 0 sans message)
        ren = {o: n for o, n in zip(old, new) if o != n} if len(new) == len(old) else {}
        for spec in self.cfg.get("boundary", {}).values():
            for k in ("scalars", "scalar_flux"):
                if ren and isinstance(spec.get(k), dict):
                    spec[k] = {ren.get(n, n): v for n, v in spec[k].items()}
        if ren:
            self._fill_bc_table()
        self._toml_timer.start()

    @staticmethod
    def _zone_text(z):
        r = z.get("region", "rectangle")
        if r == "rectangle":
            return "rect " + " ".join(f"{z[k]:g}" for k in ("x0", "x1", "y0", "y1"))
        if r == "circle":
            return f"cercle {z['center'][0]:g} {z['center'][1]:g} {z['radius']:g}"
        return str(z.get("expression", ""))

    @staticmethod
    def _zone_parse(text):
        parts = text.replace(",", " ").split()
        if parts and parts[0].lower() in ("rect", "rectangle") and len(parts) == 5:
            return dict(zip(("region", "x0", "x1", "y0", "y1"),
                            ["rectangle"] + [float(v) for v in parts[1:]]))
        if parts and parts[0].lower() in ("cercle", "circle") and len(parts) == 4:
            return {"region": "circle", "center": [float(parts[1]), float(parts[2])],
                    "radius": float(parts[3])}
        return {"region": "expression", "expression": text.strip()}

    @staticmethod
    def _pair_text(v):
        return ", ".join(f"{c:g}" for c in v) if isinstance(v, (list, tuple)) else (
            "" if v is None else f"{v:g}")

    def _fill_porous_table(self):
        self._porous_sync = True
        zones = self.cfg.get("porous", []) or []
        self.porous_table.setRowCount(0)
        self.porous_table.setRowCount(len(zones))
        for r, z in enumerate(zones):
            d = z.get("darcy")
            if d is None and z.get("permeability") is not None:
                k = z["permeability"]
                d = [1 / v for v in k] if isinstance(k, (list, tuple)) else 1 / k
            vals = (z.get("name", f"poreux{r + 1}"), self._zone_text(z), self._pair_text(d),
                    self._pair_text(z.get("forchheimer", z.get("inertial"))),
                    self._pair_text(z.get("angle")))
            for c, val in enumerate(vals):
                self.porous_table.setItem(r, c, QTableWidgetItem(val))
        self._porous_sync = False

    def _porous_add(self):
        zones = self.cfg.setdefault("porous", [])
        zones.append({"name": f"poreux{len(zones) + 1}", "region": "rectangle", "x0": 0.0,
                      "x1": 1.0, "y0": 0.0, "y1": 1.0, "darcy": 100.0})
        self._fill_porous_table()
        self._toml_timer.start()

    def _porous_remove(self):
        r = self.porous_table.currentRow()
        zones = self.cfg.get("porous", [])
        if 0 <= r < len(zones):
            zones.pop(r)
            if not zones:
                self.cfg.pop("porous", None)
            self._fill_porous_table()
            self._toml_timer.start()

    def _porous_changed(self):
        if getattr(self, "_porous_sync", False):
            return

        def cell(r, c):
            it = self.porous_table.item(r, c)
            return it.text().strip() if it else ""

        def nums(txt):
            v = [float(t) for t in txt.replace(";", ",").split(",") if t.strip()]
            return None if not v else (v[0] if len(v) == 1 else v[:2])
        zones = []
        for r in range(self.porous_table.rowCount()):
            try:
                z = {"name": cell(r, 0) or f"poreux{r + 1}", **self._zone_parse(cell(r, 1))}
                for key, c in (("darcy", 2), ("forchheimer", 3), ("angle", 4)):
                    v = nums(cell(r, c))
                    if v is not None:
                        z[key] = v
            except ValueError:
                self.statusBar().showMessage(f"Zone poreuse ligne {r + 1} : nombre invalide",
                                             4000)
                return
            zones.append(z)
        if zones:
            self.cfg["porous"] = zones
        else:
            self.cfg.pop("porous", None)
        self._toml_timer.start()

    def _fill_disk_table(self):
        self._disk_sync = True
        disks = self.cfg.get("actuator_disk", []) or []
        self.disk_table.setRowCount(0)
        self.disk_table.setRowCount(len(disks))
        for r, d in enumerate(disks):
            if "thrust_coefficient" in d:
                t = f"CT={d['thrust_coefficient']:g}" + (
                    " helice" if d.get("mode") == "propeller" else "")
            else:
                t = self._pair_text(d.get("thrust"))
            vals = (d.get("name", f"disque{r + 1}"), self._pair_text(d.get("x0")),
                    self._pair_text(d.get("x1")), self._pair_text(d.get("radius")),
                    self._pair_text(d.get("hub_radius")), t, self._pair_text(d.get("torque")))
            for c, val in enumerate(vals):
                self.disk_table.setItem(r, c, QTableWidgetItem(val))
        self._disk_sync = False

    def _disk_add(self):
        disks = self.cfg.setdefault("actuator_disk", [])
        disks.append({"name": f"disque{len(disks) + 1}", "x0": -0.05, "x1": 0.05,
                      "radius": 1.0, "thrust_coefficient": 0.5, "mode": "turbine"})
        self._fill_disk_table()
        self._toml_timer.start()

    def _disk_remove(self):
        r = self.disk_table.currentRow()
        disks = self.cfg.get("actuator_disk", [])
        if 0 <= r < len(disks):
            disks.pop(r)
            if not disks:
                self.cfg.pop("actuator_disk", None)
            self._fill_disk_table()
            self._toml_timer.start()

    def _disk_changed(self):
        if getattr(self, "_disk_sync", False):
            return
        old = self.cfg.get("actuator_disk", []) or []

        def cell(r, c):
            it = self.disk_table.item(r, c)
            return it.text().strip() if it else ""
        disks = []
        try:
            for r in range(self.disk_table.rowCount()):
                d = {k: v for k, v in (old[r] if r < len(old) else {}).items()
                     if k in ("distribution", "center")}
                d["name"] = cell(r, 0) or f"disque{r + 1}"
                for key, c in (("x0", 1), ("x1", 2), ("radius", 3), ("hub_radius", 4),
                               ("torque", 6)):
                    if cell(r, c):
                        d[key] = float(cell(r, c))
                t = cell(r, 5)
                if t.upper().startswith("CT="):
                    parts = t[3:].split()
                    d["thrust_coefficient"] = float(parts[0])
                    d["mode"] = "propeller" if len(parts) > 1 and parts[1].lower().startswith(
                        ("hel", "hél", "prop")) else "turbine"
                elif t:
                    d["thrust"] = float(t)
                disks.append(d)
        except ValueError:
            self.statusBar().showMessage("Disque actuateur : nombre invalide", 4000)
            return
        if disks:
            self.cfg["actuator_disk"] = disks
        else:
            self.cfg.pop("actuator_disk", None)
        self._toml_timer.start()

    def _mode_changed(self):
        steady = self.mode_combo.currentData() == "steady"
        self.box_steady.setVisible(steady)
        self.box_transient.setVisible(not steady)
        self.box_steady.setEnabled(steady)
        self.box_transient.setEnabled(not steady)

    def _mesh_sig(self):
        """Réglages qui déterminent le maillage : [mesh], [domain], [[bodies]]."""
        return json.dumps({k: self.cfg.get(k) for k in ("mesh", "domain", "bodies")},
                          sort_keys=True, default=str)

    def _valid_mesh(self):
        """Maillage affiché s'il correspond encore aux réglages, sinon None : le calcul
        remaille. Avant, un calcul lancé après un changement des réglages du maillage
        (finesse, extrusion…) tournait sur l'ancien maillage sans le dire (U14)."""
        if self.mesh is not None and self._mesh_of != self._mesh_sig():
            self.log("Réglages du maillage modifiés depuis le dernier maillage : le calcul "
                     "remaille.")
            return None
        return self.mesh

    def _patch_names(self):
        if self.mesh is not None:
            return [n for n, t, _ in self.mesh.all_boundary_patches()
                    if n not in self._periodic_names()]
        return list(self.cfg.get("boundary", {}))

    def _periodic_names(self):
        if self.mesh is None:
            return set()
        return {p for pair in self.mesh.periodic_pairs for p in pair[:2]}

    def _guess_bc(self, name, ptype):
        n = name.lower()
        if self._compressible():
            if any(k in n for k in ("far", "inlet", "entree", "inflow", "outlet", "sortie",
                                    "outflow")):
                return {"type": "farfield"}
            if "sym" in n or ptype == "symmetry":
                return {"type": "symmetry"}
            return {"type": "wall"}
        if "farfield" in n or "far" in n:
            return {"type": "farfield", "U": [1.0, 0.0]}
        if self.cfg.get("mesh", {}).get("type") == "hole" and n in ("inlet", "outlet"):
            return {"type": "inlet", "U": [0.0, 0.0, 1.0]} if n == "inlet" else {"type": "outlet", "p_mean": 0.0}
        if "inlet" in n or "entree" in n or "inflow" in n:
            return {"type": "inlet", "U": [1.0, 0.0]}
        if "outlet" in n or "sortie" in n or "outflow" in n:
            return {"type": "outlet", "p": 0.0}
        if n in ("axis", "axe"):
            return {"type": "axis"}
        if "sym" in n or ptype == "symmetry":
            return {"type": "symmetry"}
        if n in ("top", "bottom"):
            return {"type": "symmetry"}
        return {"type": "wall"}

    def _sync_bc_with_mesh(self):
        bnd = self.cfg.setdefault("boundary", {})
        names = self._patch_names()
        types = {n: t for n, t, _ in self.mesh.all_boundary_patches()}
        for n in names:
            if n not in bnd:
                bnd[n] = self._guess_bc(n, types.get(n, "patch"))
                self.assistant.guessed.add(n)
                self.log(f"Condition par défaut pour '{n}' : {bnd[n]['type']} (à vérifier)")
        for n in list(bnd):
            if n not in names:
                bnd.pop(n)
        self._fill_bc_table()
        self._refresh_toml()

    def _fill_bc_table(self):
        self._bc_sync = True
        bnd = self.cfg.get("boundary", {})
        names = self._patch_names() or list(bnd)
        self.bc_table.setRowCount(0)             # supprime aussi les anciennes listes
        self.bc_table.setRowCount(len(names))
        for r, n in enumerate(names):
            spec = bnd.get(n, {"type": "wall"})
            it = QTableWidgetItem(n)
            it.setFlags(it.flags() & ~Qt.ItemIsEditable)
            self.bc_table.setItem(r, 0, it)
            if self._compressible():
                cb = combo([(t, COMP_BC_LABELS[t]) for t in COMP_BC_TYPES])
            else:
                cb = combo([(t, BC_LABELS[t]) for t in BC_TYPES])
            set_combo(cb, spec.get("type", "wall"))
            cb.currentIndexChanged.connect(lambda *_: self._bc_changed())
            self.bc_table.setCellWidget(r, 1, cb)
            U = list(spec.get("U", ["", ""])) + [""]
            self.bc_table.setItem(r, 2, QTableWidgetItem(str(U[0])))
            self.bc_table.setItem(r, 3, QTableWidgetItem(str(U[1])))
            self.bc_table.setItem(r, BC_UZ, QTableWidgetItem(str(U[2])))
            self.bc_table.setItem(r, 4, QTableWidgetItem(
                f"moyenne={spec['p_mean']}" if "p_mean" in spec else str(spec.get("p", spec.get("p0", "")))))
            self.bc_table.setItem(r, 5, QTableWidgetItem(str(spec.get("T", spec.get("T0",
                                                                                    "")))))
            self.bc_table.setItem(r, 6, QTableWidgetItem(str(spec.get("q", ""))))
            self.bc_table.setItem(r, 7, QTableWidgetItem(str(spec.get("flow_rate", ""))))
            self.bc_table.setItem(r, 8, QTableWidgetItem("; ".join(
                f"{k}={v}" for k, v in (spec.get("scalars") or {}).items())))
            rot = (f"Ω={spec['omega']}" if "omega" in spec
                   else str(spec.get("U_theta", "")))
            self.bc_table.setItem(r, 9, QTableWidgetItem(rot))
            frame = spec.get("frame", "")
            self.bc_table.setItem(r, BC_FRAME, QTableWidgetItem(
                {"absolute": "fixe", "relative": "tournant"}.get(frame, str(frame))))
        for r in range(self.bc_table.rowCount()):
            self.bc_table.cellWidget(r, 1).setMinimumContentsLength(4)
        self._bc_sync = False
        self._style_bc_table()

    def _bc_changed(self):
        if getattr(self, "_bc_sync", False):
            return
        bnd = {}

        def num(txt):
            txt = txt.strip()
            if not txt:
                return None
            if re.fullmatch(r"[+-]?\d+,\d+([eE][+-]?\d+)?", txt):
                txt = txt.replace(",", ".")         # 1,5 : virgule décimale
            try:
                return float(txt)
            except ValueError:
                return txt                          # expression en x, y
        old = self.cfg.get("boundary", {})
        if self._compressible():
            self._bc_changed_compressible(old, num)
            return
        # colonnes masquées (thermique, scalaires ou rotation propre désactivés) : texte gardé
        # dans le tableau, pas écrit dans le cas (il y serait signalé sans effet à chaque calcul)
        energy, scalars = self.cfg.get("energy") is not None, self.cfg.get("scalars")
        swirl, rotating = self.cfg.get("physics", {}).get("swirl"), bool(self.cfg.get("rotation"))
        for r in range(self.bc_table.rowCount()):
            name = self.bc_table.item(r, 0).text()
            t = self.bc_table.cellWidget(r, 1).currentData()
            # clés sans colonne (profil de débit, flux de scalaires, champ lointain) conservées
            spec = {k: v for k, v in old.get(name, {}).items()
                    if k in ("profile", "scalar_flux") or (k == "vortex" and t == "farfield")}
            spec["type"] = t
            it = self.bc_table.item(r, BC_FRAME)
            frame = it.text().strip().lower() if it else ""
            if rotating and frame and t in ("wall", "inlet"):
                spec["frame"] = {"fixe": "absolute", "tournant": "relative"}.get(frame, frame)
            ux = num(self.bc_table.item(r, 2).text() if self.bc_table.item(r, 2) else "")
            uy = num(self.bc_table.item(r, 3).text() if self.bc_table.item(r, 3) else "")
            uz = (num(self.bc_table.item(r, BC_UZ).text() if self.bc_table.item(r, BC_UZ)
                      else "") if self._dim() == 3 else None)
            Q = num(self.bc_table.item(r, 7).text() if self.bc_table.item(r, 7) else "")
            if t == "inlet" and Q is not None:
                spec["flow_rate"] = Q
            elif t in ("inlet", "farfield") or (t == "wall" and (ux or uy or uz)):
                spec["U"] = [ux if ux is not None else 0.0, uy if uy is not None else 0.0]
                if self._dim() == 3:
                    spec["U"].append(uz if uz is not None else 0.0)
            p = self.bc_table.item(r, 4).text() if self.bc_table.item(r, 4) else ""
            mean = re.match(r"\s*(?:moyenne|moy|p_mean)\s*=(.*)", p, re.IGNORECASE)
            p = num(mean[1] if mean else p)
            if t == "outlet" and mean and p is not None:
                spec["p_mean"] = p
            elif t in ("outlet", "farfield") and p is not None:
                spec["p"] = p
            elif t == "pressure_inlet":
                spec["p0"] = p if p is not None else 0.0
            T = num(self.bc_table.item(r, 5).text() if self.bc_table.item(r, 5) else "")
            q = num(self.bc_table.item(r, 6).text() if self.bc_table.item(r, 6) else "")
            if energy and T is not None and t in ("wall", "inlet", "farfield", "pressure_inlet"):
                spec["T"] = T
            elif energy and q is not None and t == "wall":
                spec["q"] = q
            sc = self.bc_table.item(r, 8).text() if self.bc_table.item(r, 8) else ""
            vals = {}
            for part in sc.replace(",", ";").split(";"):
                if "=" in part:
                    k, v = (x.strip() for x in part.split("=", 1))
                    vals[k] = num(v)
            if vals and scalars:
                spec["scalars"] = vals
            rot = self.bc_table.item(r, 9).text().strip() if self.bc_table.item(r, 9) else ""
            if not swirl:
                pass
            elif rot.lower().startswith(("ω=", "omega=", "Ω=".lower())) or rot.startswith("Ω="):
                spec["omega"] = num(rot.split("=", 1)[1])
            elif rot:
                spec["U_theta"] = num(rot)
            bnd[name] = spec
        self.cfg["boundary"] = bnd
        self._style_bc_table()
        self._toml_timer.start()

    def _style_bc_table(self):
        """Colonnes sans objet pour le cas masquées ; cellules sans effet pour le type de la
        ligne grisées et non modifiables (avant : valeurs ignorées en silence)."""
        comp = self._compressible()
        ph = self.cfg.get("physics", {})
        energy = self.cfg.get("energy") is not None
        types = {self.bc_table.cellWidget(r, 1).currentData()
                 for r in range(self.bc_table.rowCount()) if self.bc_table.cellWidget(r, 1)}
        hidden = ({6, 7, 8, 9, BC_UZ, BC_FRAME} if comp else
                  ({5, 6} - ({5, 6} if energy else set()))
                  | (set() if "inlet" in types else {7})
                  | (set() if self.cfg.get("scalars") else {8})
                  | (set() if ph.get("swirl") else {9})
                  | (set() if self.cfg.get("rotation") else {BC_FRAME})
                  | (set() if self._dim() == 3 else {BC_UZ}))
        for c in range(2, len(BC_COLUMNS)):
            self.bc_table.setColumnHidden(c, c in hidden)
        # colonne Type : largeur du plus long libellé affiché (pas de tous les choix)
        cbs = [self.bc_table.cellWidget(r, 1) for r in range(self.bc_table.rowCount())]
        fm = self.bc_table.fontMetrics()
        width = max((fm.horizontalAdvance(c.currentText()) for c in cbs if c), default=80)
        self.bc_table.horizontalHeader().resizeSection(1, width + 40)
        long = [self.bc_table.item(r, 4).text() for r in range(self.bc_table.rowCount()) if self.bc_table.item(r, 4)]
        self.bc_table.horizontalHeader().resizeSection(        # « moyenne=0 » : lisible en entier
            4, max([58] + [min(fm.horizontalAdvance(t), 120) + 12 for t in long]))
        used = COMP_BC_USED if comp else BC_USED
        self._bc_sync = True
        grey = QColor("#e9e8e4")
        for r in range(self.bc_table.rowCount()):
            cb = self.bc_table.cellWidget(r, 1)
            ok = used.get(cb.currentData() if cb else "", set())
            for c in range(2, len(BC_COLUMNS)):
                it = self.bc_table.item(r, c)
                if it is None:
                    it = QTableWidgetItem("")
                    self.bc_table.setItem(r, c, it)
                flags = it.flags() | Qt.ItemIsEditable
                if c in ok:
                    it.setFlags(flags)
                    it.setData(Qt.BackgroundRole, None)
                    it.setToolTip(it.text() if len(it.text()) > 8 else "")
                else:
                    it.setFlags(flags & ~Qt.ItemIsEditable)
                    it.setBackground(grey)
                    it.setToolTip("Sans effet pour ce type de condition.")
        self._bc_sync = False

    def _bc_changed_compressible(self, old, num):
        """Cas compressible : le tableau change le type et les valeurs usuelles (p de sortie,
        p0 / T0 d'entrée, T et vitesse de paroi) ; les autres clés sont conservées."""
        bnd = {}
        for r in range(self.bc_table.rowCount()):
            name = self.bc_table.item(r, 0).text()
            t = self.bc_table.cellWidget(r, 1).currentData()
            spec = dict(old.get(name, {}))
            spec["type"] = t

            def cell(c):
                it = self.bc_table.item(r, c)
                return num(it.text()) if it else None
            ux, uy, p, T = cell(2), cell(3), cell(4), cell(5)
            # champ lointain : p, T, U du fichier conservés (sans colonne, lus depuis C43)
            if t != old.get(name, {}).get("type") or t in COMP_BC_USED:
                for k in ("p", "p0", "T", "T0", "U"):
                    spec.pop(k, None)
            if t == "outlet" and p is not None:
                spec["p"] = p
            if t == "inlet":
                if p is not None:
                    spec["p0"] = p
                if T is not None:
                    spec["T0"] = T
            if t == "wall":
                if T is not None:
                    spec["T"] = T
                if ux or uy:
                    spec["U"] = [ux or 0.0, uy or 0.0]
            bnd[name] = spec
        self.cfg["boundary"] = bnd
        self._style_bc_table()
        self._toml_timer.start()

    # ================================================================== exécution
    def _start(self, job, on_done, message, on_progress=None, what="Le calcul"):
        if self.thread is not None:
            QMessageBox.information(self, "Occupé", "Un calcul est déjà en cours.")
            return
        self.thread = QThread(self)
        self.worker = Worker(job)
        self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.run)
        # méthodes liées (pas de lambda) : Qt les exécute dans le fil de l'interface
        self._on_done = on_done
        self._what = what                   # titre en cas d'échec
        self.worker.log.connect(self.log)
        if on_progress:
            self.worker.progress.connect(on_progress)
        self.worker.done.connect(self._finish)
        self.worker.failed.connect(self._failed)
        self.worker.stopped.connect(self._stopped)
        self.progress.setVisible(True)
        self.progress.setRange(0, 0)
        self.statusBar().showMessage(message)
        self.run_btn.setEnabled(False)
        self.continue_btn.setEnabled(False)
        self.stop_btn.setEnabled(True)
        self.thread.start()

    def _cleanup(self):
        if self.thread is not None:
            self.thread.quit()
            self.thread.wait()
        self.thread = self.worker = None
        self.progress.setVisible(False)
        self.run_btn.setEnabled(True)
        self.continue_btn.setEnabled(True)
        self.sweep_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)

    def _finish(self, res):
        on_done = self._on_done
        self._cleanup()
        self.statusBar().showMessage("Terminé", 5000)
        on_done(res)

    def _stopped(self, msg):
        """Arrêt demandé pendant le maillage (U20) : rien n'est remplacé."""
        self._cleanup()
        self.log(f"{msg} Maillage et résultats précédents conservés.")
        self.statusBar().showMessage("Arrêté", 5000)
        if self.mesh is None:
            self.canvas.message("Maillage arrêté à la demande.")

    def _failed(self, msg):
        self.errors.append(msg)
        self._cleanup()
        self.log(msg)
        self.assistant.run_failed(msg)
        self.statusBar().showMessage("Échec", 5000)
        if not self.quiet:
            QMessageBox.warning(self, f"{self._what} n'a pas pu aboutir", user_message(msg))

    def stop(self):
        if self.worker is not None:
            self.worker.stop_requested = True
            self.statusBar().showMessage("Arrêt demandé…")

    def run_sweep_gui(self):
        from ..fv2d.sweep import parse_values
        key = self.sweep_param.currentData()
        try:
            values = parse_values(self.sweep_values.text())
        except ValueError as exc:
            QMessageBox.warning(self, "Valeurs du balayage à corriger", str(exc))
            return
        if not values:
            return
        text = self.sweep_values.text().strip()
        sw = {"parameter": key, "continuation": self.sweep_cont.isChecked()}
        sw.update({"range": text} if ":" in text else {"values": values})
        if self.sweep_jobs.value() > 1:
            sw["jobs"] = self.sweep_jobs.value()
        self.cfg["sweep"] = sw                      # réglages gardés avec le cas
        self._store_forms()
        cfg = copy.deepcopy(self.cfg)
        cfg.setdefault("output", {})["directory"] = str(self.out_dir())
        if not self._case_ok(cfg):
            return
        if cfg.get("solver", {}).get("mode", "steady") != "steady":
            QMessageBox.information(self, "Balayage", "Le balayage fonctionne aussi en "
                                    "instationnaire, mais chaque point est alors long. "
                                    "Il est conseillé de passer en stationnaire.")
        mesh, base, cont = self._valid_mesh(), self.base_dir(), self.sweep_cont.isChecked()
        jobs = self.sweep_jobs.value()
        self.sweep_rows, self._sweep_key, self._sweep_n = [], key, len(values)
        self._sweep_order = {v: i for i, v in enumerate(values)}

        def job(worker):
            from ..fv2d.sweep import run_sweep
            rows = run_sweep(cfg, key, values, base_dir=base, out_dir=cfg["output"]["directory"],
                             continuation=cont, verbose=True, plot=True,
                             should_stop=lambda: worker.stop_requested, mesh=mesh,
                             on_point=lambda row: worker.report(row, force=True), jobs=jobs)
            return rows
        self.nav.setCurrentRow(6)
        self.tabs.setCurrentIndex(0)
        self.canvas.message(f"Balayage : {len(values)} calculs…")
        self.sweep_btn.setEnabled(False)
        self._start(job, self._sweep_done, "Balayage en cours…", self._sweep_progress,
                    what="Le balayage")

    def _sweep_progress(self, row):
        from ..fv2d.sweep import plot_sweep
        self.sweep_rows.append(row)
        # calcul en parallèle : les points arrivent dans le désordre
        self.sweep_rows.sort(key=lambda r: self._sweep_order.get(r[self._sweep_key], 0))
        n = len(self.sweep_rows)
        self.progress.setRange(0, self._sweep_n)
        self.progress.setValue(n)
        self.run_info.setText(f"Point {n}/{self._sweep_n} : {self._sweep_key} = "
                              f"{row[self._sweep_key]:g} "
                              f"({'convergé' if row['converged'] else 'NON convergé'})")
        self.canvas.fig.clear()
        plot_sweep(self.sweep_rows, self._sweep_key, None, fig=self.canvas.fig)
        self.canvas.draw()

    def _sweep_done(self, rows):
        from ..fv2d.sweep import plot_sweep
        self.sweep_btn.setEnabled(True)
        self.sweep_rows = list(rows)             # tableau complet (référence)
        if rows:
            self.canvas.fig.clear()
            plot_sweep(rows, self._sweep_key, None, fig=self.canvas.fig)
            self.canvas.draw()
        cols = [k for k in (rows[0] if rows else {}) if not k.startswith(("Cd_p", "Cd_v"))]
        lines = ["\t".join(cols)] + ["\t".join(f"{r.get(c, ''):.5g}" if isinstance(
            r.get(c), float) else str(r.get(c, "")) for c in cols) for r in rows]
        self.summary_view.setPlainText("\n".join(lines))
        self.run_info.setText(f"Balayage terminé : {len(rows)} points. Tableau : "
                              f"{self.out_dir() / 'balayage.csv'}")
        self.log(f"Balayage écrit dans {self.out_dir()}")

    def _browse_restart(self):
        path, _ = QFileDialog.getOpenFileName(self, "Fichier de reprise", str(self.out_dir()),
                                              "Reprise microrans (*.npz)")
        if path:
            self.restart_path.setText(path)
            self._store_forms()

    def continue_2d(self):
        ck = self.out_dir() / "checkpoint.npz"
        if not ck.is_file():
            QMessageBox.information(self, "Rien à continuer",
                                    f"Aucune sauvegarde dans {self.out_dir()} : lancez d'abord "
                                    "un calcul (ou choisissez un fichier dans Conditions "
                                    "initiales).")
            return
        self.run_2d(restart=ck)

    def _case_ok(self, cfg, mesh_only=False) -> bool:
        """Vérification du cas avant maillage ou calcul (validate.py) : structure impossible
        -> message ; clés inconnues ou sans effet -> confirmation. False : ne pas lancer."""
        from ..fv2d.validate import check_case
        if not mesh_only and self.mesh is None and not cfg.get("boundary"):
            msg = ("Pas encore de conditions aux limites : générer d'abord le maillage (page "
                   "« Maillage »), les frontières apparaissent alors dans la page « Conditions "
                   "aux limites ».")
            if getattr(self, "_mesh_only_file", False):
                msg += ("\n\nLe fichier ouvert ne décrit qu'un maillage (exemple mesh_*) : "
                        "pour un premier calcul, ouvrir plutôt un exemple de calcul (page "
                        "« Accueil »).")
            self.errors.append(msg)
            if not self.quiet:
                QMessageBox.warning(self, "Maillage à générer d'abord", msg)
            return False
        try:
            warn = check_case(cfg, mesh_only, base_dir=self.base_dir())
        except ValueError as exc:
            msg = str(exc)
            if not mesh_only and getattr(self, "_mesh_only_file", False):
                # avant U11, ν = 0.01 inventé par l'interface : calcul lancé sans physique
                msg += ("\n\nLe fichier ouvert ne décrivait qu'un maillage (exemple mesh_*) : "
                        "renseigner la physique (page « Physique » : ν ou Re) et les "
                        "conditions limites (page « 4 ») avant de lancer, ou ouvrir un "
                        "exemple de calcul (page « Accueil »).")
            self.errors.append(msg)
            if not self.quiet:
                QMessageBox.warning(self, "Réglages à corriger",
                                    f"{msg}\n\n(Noms des réglages tels qu'écrits dans l'onglet "
                                    "« Fichier de cas (TOML) ».)")
            return False
        if not warn or self.quiet:
            return True
        r = QMessageBox.question(
            self, "À vérifier avant de lancer",
            "• " + "\n• ".join(warn)
            + "\n\nCorriger : onglet « Fichier de cas (TOML) ». Lancer quand même ?",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No)
        return r == QMessageBox.StandardButton.Yes

    def run_2d(self, restart=None):
        self._store_forms()
        cfg = copy.deepcopy(self.cfg)
        cfg.setdefault("output", {})["directory"] = str(self.out_dir())
        if restart:
            cfg.setdefault("initial", {})["restart"] = str(restart)
        if not self._case_ok(cfg):
            return
        self.assistant.run_started(copy.deepcopy(self.cfg))
        self._it0 = None
        self._plot_t = self._plot_cost = 0.0
        mesh = self._valid_mesh()
        self._run_mesh_sig = self._mesh_sig()
        base = self.base_dir()
        self.history = []
        steady = cfg.get("solver", {}).get("mode", "steady") == "steady"
        self._run_meta = (steady, cfg.get("solver", {}).get("max_iter", 3000),
                          cfg.get("solver", {}).get("t_end", 1.0))

        def job(worker):
            from ..fv2d.case import run_case

            def cb(s, n):
                # enregistrement du pas courant (efforts en axes écoulement, calculés par
                # run_case)
                src = s.history if steady else s.series
                rec = {k: v for k, v in src[-1].items() if k.startswith(
                    ("iteration", "time", "dt", "Cd_", "Cl_")) or steady} if src else {}
                worker.report(rec)
                return worker.stop_requested
            return run_case(cfg, base_dir=base, out_dir=cfg["output"]["directory"], verbose=True,
                            plot=True, callback=cb, mesh=mesh, return_solver=True)
        self.nav.setCurrentRow(6)
        self.tabs.setCurrentIndex(0)
        self.canvas.message("Calcul en cours…")
        self._start(job, self._run_done, "Calcul en cours…", self._on_progress)

    def _on_progress(self, rec):
        if self.history and rec.get("iteration", 0) and \
                rec["iteration"] <= self.history[-1].get("iteration", 0):
            self.history.clear()              # repli du couplé sur SIMPLEC : calcul repris au début
        self.history.append(rec)
        steady, max_iter, t_end = self._run_meta
        self.progress.setRange(0, 1000)
        if steady and "iteration" in rec:
            if self._it0 is None:
                self._it0 = rec["iteration"] - 1          # suite d'un calcul repris
            self.progress.setValue(int(1000 * (rec["iteration"] - self._it0) / max(max_iter, 1)))
            self.run_info.setText(f"itération {rec['iteration']} — " + ", ".join(
                f"{k} {v:.1e}" for k, v in rec.items()
                if k != "iteration" and not is_probe_key(k)))      # L8 : sans les sondes
        elif "time" in rec:
            self.progress.setValue(int(1000 * rec["time"] / max(t_end, 1e-300)))
            self.run_info.setText(f"t = {rec['time']:.4g} (Δt = {rec['dt']:.3g})")
        # P2 : le tracé (matplotlib, fil de l'interface) garde le verrou de Python et bloque
        # le calcul pendant ce temps. Avant : un tracé complet tous les 0.25 s, cavité 5 à 6
        # fois plus lente (34 à 41 s au lieu de 6.6 s). Retracé quand le temps écoulé depuis
        # le dernier tracé atteint 10 fois son coût en temps processeur (≈ 10 %), et au plus
        # tard après 2 s (le 1er tracé, qui construit la figure, coûte 3 fois plus).
        t = time.perf_counter()
        if t - self._plot_t >= min(10.0 * self._plot_cost, 2.0):
            c = time.thread_time()
            self._plot_history(now=True)
            self._plot_t = time.perf_counter()
            self._plot_cost = time.thread_time() - c

    def _plot_history(self, final=False, now=False):
        hist = self.history
        if final and self.solver is not None and self.solver.history:
            hist = self.solver.history
        if not hist:
            return
        if len(hist) > 2000:                     # coût du tracé borné (au plus ≈ 2000 points)
            hist = hist[::-(-len(hist) // 2000)] + hist[-1:]
        steady = "iteration" in hist[-1]
        if steady:
            x = [h["iteration"] for h in hist]
            # L8 : résidus seuls (les sondes sont dans probes.png et history.csv)
            keys = [k for k in hist[-1] if k != "iteration" and not is_probe_key(k)]
            ys = [log_values([h.get(k, np.nan) for h in hist]) for k in keys]
        else:
            x = [h["time"] for h in hist]
            keys = [k for k in hist[-1] if k.startswith(("Cd_", "Cl_"))]
            ys = [[h.get(k, np.nan) for h in hist] for k in keys]
        live = getattr(self, "_live_plot", None)
        if (live is not None and live[0] == (steady, keys)
                and live[1] in self.canvas.fig.axes):
            # même figure qu'au tracé précédent : nouvelles données seulement (≈ 2 fois
            # moins cher que de reconstruire la figure)
            ax = live[1]
            for line, y in zip(ax.get_lines(), ys):
                line.set_data(x, y)
            ax.relim()
            ax.autoscale_view()
        else:
            ax = self.canvas.axes()
            colors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300",
                      "#4a3aa7"]
            plot = ax.semilogy if steady else ax.plot
            for i, (k, y) in enumerate(zip(keys, ys)):
                plot(x, y, color=colors[i % len(colors)], label=k)
            if steady:
                ax.set(xlabel="itération", ylabel="résidu normalisé", title="Convergence")
            else:
                ax.set(xlabel="t", ylabel="coefficient", title="Efforts")
            ax.grid(True)
            if len(keys) > 1:
                ax.legend(loc="best")
            self._live_plot = ((steady, keys), ax)
        self.canvas.draw(now)
        self.tabs.setCurrentIndex(0)

    def _run_done(self, res):
        summary, solver = res
        self.summary, self.solver = summary, solver
        self.anim_btn.setEnabled(bool(summary.get("animation")))
        self.mesh = solver.mesh
        self._default_profile_line(solver.mesh)          # maillage refait par le calcul
        self._mesh_of = getattr(self, "_run_mesh_sig", None)
        from ..fv2d.report import summary_text
        self.summary_view.setPlainText(summary_text(summary))   # avant : JSON brut
        fields = solver.fields()
        self.field_combo.clear()
        first = ["U_mag", "Ux", "Uy"] + (["Uz"] if solver.U.shape[1] == 3 else []) + [
            "p", "vorticity"]
        if summary.get("solver") == "compressible":
            first = ["Mach", "p", "rho", "T", "U_mag", "Ux", "Uy", "vorticity"]
        for k in first + [k for k in fields if k not in first and k != "U"]:
            self.field_combo.addItem(FIELD_LABELS.get(k, k), k)
        self.wall_combo.clear()
        for p in self.mesh.patches:
            if p.type == "wall":
                self.wall_combo.addItem(p.name, p.name)
        conv = summary.get("converged")
        self.run_info.setText(("Calcul terminé" if conv in (True, None) else "Arrêté / non convergé")
                              + f" en {summary.get('wall_time_s', 0):.1f} s"
                              + (" — ATTENTION, voir le résumé" if summary.get("warnings")
                                 else "") + f". Résultats : {self.out_dir()}")
        self.log(f"Résultats écrits dans {self.out_dir()}")
        self.nav.setCurrentRow(7)
        self.plot_field()
        self.assistant.run_done(summary, solver)

    def plot_field(self):
        from ..fv2d.post import _body_size
        from ..mesh2d.plot import plot_field, plot_mesh
        s = self.solver
        if s is None:
            self.canvas.message("Aucun résultat : lancez d'abord un calcul.")
            return
        key = self.field_combo.currentData() or "U_mag"
        f = s.fields()
        d3 = getattr(s.mesh, "dim", 2) == 3
        axis = (self.slice_axis.currentData() or "z") if d3 else "z"
        label = FIELD_LABELS.get(key, key)
        if key in ("Ux", "Uy", "Uz"):
            val = s.U[:, "xyz".index(key[1])]
        elif key == "vorticity":                     # composante normale au plan de la figure
            g = s.grad_U(s.U)
            i, j = {"x": (2, 1), "y": (0, 2), "z": (1, 0)}[axis]
            val = g[:, i, j] - g[:, j, i]
            label = f"vorticité ω_{axis}"
        else:
            val = f[key]
        val = np.asarray(val)
        zoom = self._zoom() if self.zoom_check.isChecked() and axis == "z" else None
        mesh, sel, plane, U, vref = s.mesh, slice(None), "", s.U, None
        if d3:                                       # 3D : plan x, y ou z = cte
            try:
                mesh = self._slice(s.mesh)
            except ValueError as exc:
                self.canvas.message(f"Coupe impossible : {exc}\nChamps complets : "
                                    "fields.vtk (ParaView).")
                return
            sel, plane = mesh.cells, f" — plan {mesh.axis} = {mesh.value:.4g}"
            uv = ["xyz".index(c) for c in mesh.labels]           # composantes dans le plan
            Ufull = np.asarray(s.U)[sel]
            val, U = val[sel], Ufull[:, uv]
            vref = float(np.linalg.norm(Ufull, axis=1).max()) if len(Ufull) else None
        vmin = vmax = None
        if key == "vorticity":
            _, L = _body_size(s)
            wd = np.asarray(s.mesh.wall_distance)[sel]
            far = wd > 0.2 * L if L else np.ones(len(val), dtype=bool)
            lim = float(np.percentile(np.abs(val[far] if np.any(far) else val), 99))
            vmin, vmax = -lim, lim
        ax = self.canvas.axes()
        cmap = self.cmap_combo.currentData()
        if key in ("vorticity", "p") and cmap == "viridis":
            cmap = "RdBu_r"
        mirror = None
        if s.axisymmetric:                           # image miroir par rapport à l'axe
            mirror = -1 if key in ("Uy", "vorticity") else 1
        plot_field(mesh, val, ax=ax, cmap=cmap, zoom=zoom, vmin=vmin, vmax=vmax,
                   title=label + plane,
                   vectors=U if self.vec_check.isChecked() else None, mirror=mirror,
                   vector_ref=vref)
        if self.mesh_check.isChecked():
            plot_mesh(mesh, ax=ax, zoom=zoom, linewidth=0.15, show_patches=False,
                      title=label + plane)
            ax.collections[-1].set_facecolor("none")
        if d3:
            ax.set(xlabel=mesh.labels[0], ylabel=mesh.labels[1])
        self.canvas.draw()
        self.tabs.setCurrentIndex(0)

    def open_animation(self):
        path = (self.summary or {}).get("animation")
        if not path or not Path(path).is_file():
            QMessageBox.information(self, "Animation", "Pas d'animation : choisir une grandeur "
                                    "dans Numérique → Sorties → Animation, puis lancer un calcul "
                                    "instationnaire.")
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))

    def plot_line(self):
        from ..fv2d.sampling import Sampler, line_points, profile_note
        s = self.solver
        if s is None:
            self.canvas.message("Aucun résultat : lancez d'abord un calcul.")
            return
        key = self.field_combo.currentData() or "U_mag"
        dist, pts = line_points(self.line_start.value(), self.line_end.value(), 300)
        if hasattr(s, "fs"):                        # solveur compressible
            from ..fv2d.compressible_case import CompressibleSampler
            smp = CompressibleSampler(s, pts)
        else:
            smp = Sampler(s, pts)
        vals = smp.sample([key]).get(key)
        if vals is None:                            # grandeur sans reconstruction : cellule
            f = s.fields()
            if key == "vorticity":
                g = s.grad_U(s.U)
                f[key] = g[:, 1, 0] - g[:, 0, 1]
            vals = smp.cells.values(f[key])
        # L9 : bruit d'arrondi tracé constant, petite grandeur signalée (comme line_*.png)
        f = s.fields()
        u_ref = float(np.max(f["U_mag"]))
        q_ref = float(np.max(0.5 * f["rho"] * f["U_mag"] ** 2)) if "rho" in f else 0.5 * u_ref ** 2
        vals, note = profile_note(key, vals, u_ref, q_ref)
        ax = self.canvas.axes()
        ax.plot(dist, vals, color="#2a78d6", lw=1.6)
        ax.set(xlabel="abscisse le long de la ligne", ylabel=FIELD_LABELS.get(key, key),
               title=f"Profil de {FIELD_LABELS.get(key, key)}" + (f" — {note}" if note else ""))
        ax.grid(True, alpha=0.3)
        if not smp.ok.all():
            ax.text(0.01, 0.01, "points hors du domaine non tracés", transform=ax.transAxes,
                    fontsize=8, color="#666666")
        self.canvas.draw()
        self.tabs.setCurrentIndex(0)

    def plot_wall(self):
        s = self.solver
        name = self.wall_combo.currentData()
        if s is None or not name:
            return
        xf, tau, yp = s.wall_shear(name)
        q = 0.5 * s.U_ref ** 2
        pb = s.static_p_b()[s.patch_slices[name]]
        what = self.wall_q.currentData()
        comp = hasattr(s, "fs")
        if comp:                    # compressible : coefficients rapportés à ½ρ∞U∞²
            q = 0.5 * s.fs.rho * max(s.fs.speed, 1e-300) ** 2
            pb = pb - s.fs.p
        if what in ("q", "Tw"):
            if s.energy is None and not (comp and s.gas.viscous):
                self.canvas.message("Pas de thermique dans ce calcul.")
                return
            Tw, qw = s.wall_heat_flux(name)
            y = qw if what == "q" else Tw
        else:
            y = {"Cp": pb / q, "Cf": tau / q, "yplus": yp}[what]
        o = np.argsort(xf[:, 0])
        ax = self.canvas.axes()
        ax.plot(xf[o, 0], y[o], "o", ms=3, color="#2a78d6")
        ax.set(xlabel="x", ylabel=what, title=f"{what} sur '{name}'")
        if what == "Cp":
            ax.invert_yaxis()
        ax.grid(True)
        self.canvas.draw()

    # ------------------------------------------------------------------ 1D
    def run_1d(self):
        models = [k for k, cb in self.c1d_models.items() if cb.isChecked()]
        if not models:
            QMessageBox.information(self, "Canal 1D", "Cochez au moins un modèle.")
            return
        mode = self.c1d_mode.currentData()
        out = results_root() / f"canal1d_{mode}"
        argv = [mode, "-m", *models, "--re-tau", str(self.c1d_retau.value() or 395),
                "--n-cells", str(int(self.c1d_n.value() or 192)),
                "--y1plus", str(self.c1d_y1.value() or 0.2), "-o", str(out)]
        if mode == "urans":
            argv += ["--omega-plus", str(self.c1d_omega.value() or 0.01),
                     "--amplitude", str(self.c1d_amp.value() or 10),
                     "--steps-per-period", str(int(self.c1d_steps.value() or 64)),
                     "--scheme", self.c1d_scheme.currentData()]

        def job(worker):
            from ..cli import main
            print("microrans " + " ".join(argv))
            code = main(argv)
            return out, models, mode, code
        self.c1d_status.setText("Calcul en cours…")
        self._start(job, self._run_1d_done, "Calcul 1D en cours…", what="Le calcul 1D")

    def _run_1d_done(self, res):
        out, models, mode, code = res
        self.c1d_status.setText(f"Terminé (code {code}). Résultats : {out}")
        imgs = sorted(out.glob("comparaison*.png")) or sorted(out.glob(f"{models[0]}/*.png"))
        if not imgs:
            self.canvas.message("Pas de figure produite (voir le journal).")
            return
        import matplotlib.image as mpimg
        ax = self.canvas.axes()
        ax.imshow(mpimg.imread(str(imgs[0])))
        ax.axis("off")
        self.canvas.draw()
        self.tabs.setCurrentIndex(0)


def about_text() -> str:
    """Texte de « À propos » (T1 : la 3D y manquait)."""
    return (f"<b>{APP_NAME} {VERSION}</b> — écoulements 2D et 3D en "
            "volumes finis, mailleur 2D intégré, et canal turbulent 1D.<br><br>"
            "<b>Incompressible</b> : laminaire ou turbulent (Spalart-Allmaras, k-ε, k-ω, k-ω "
            "SST, transition SST-γ), stationnaire (SIMPLE, SIMPLEC, couplé) ou instationnaire ; "
            "lois de paroi, thermique (Boussinesq), scalaires transportés, fluides non "
            "newtoniens, zones poreuses, disques actuateurs, axisymétrique avec rotation.<br>"
            "<b>Compressible</b> : Euler et Navier-Stokes laminaire (flux de Roe ou HLLC, "
            "ordre 2), réglé dans l'onglet « Fichier de cas ».<br>"
            "<b>3D</b> (périmètre réduit) : incompressible laminaire ou turbulent, pavé, "
            "extrusion selon z d'un maillage 2D ou fichier Gmsh (.msh), figures dans un plan "
            "x, y ou z = cte, champs complets dans fields.vtk (ParaView).<br><br>"
            "Code libre (licence MIT). Écarts mesurés aux références : voir le README.")


def QLineEdit_(text=""):
    from PySide6.QtWidgets import QLineEdit
    return QLineEdit(text)


# ============================================================================ lancement
def _selftest(win: MainWindow, app, shot: str | None) -> int:
    """Test de fumée (CI, exécutable) : cavité 16×16, quelques itérations, tracés ; puis
    rampe supersonique compressible (maillage réduit, 40 itérations implicites) ; puis
    conduite carrée 3D (128 cellules, 20 itérations, coupes)."""
    import time
    win.open_case(examples_dir() / "cavite_re100.toml")
    win.cfg["mesh"].update(nx=16, ny=16)
    win.cfg["solver"].update(max_iter=60)
    win.cfg["output"]["directory"] = str(results_root() / "selftest")
    win.load_cfg(win.cfg)
    win.quiet = True
    errors = win.errors
    its = []
    for action in (win.generate_mesh, win.run_2d, win.continue_2d):
        action()
        t0 = time.time()
        while win.thread is not None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.02)
        if errors:
            print("SELFTEST ÉCHEC :", errors[0])
            return 1
        if win.summary is not None:
            its.append(win.summary["iterations"])
    # « Continuer » : reprise exacte, 60 itérations de plus
    ok = (win.solver is not None and len(its) == 2 and its[0] > 10 and its[1] > its[0]
          and win.summary.get("restart", {}).get("mode") == "exact")
    # balayage (2 viscosités) : tableau et figure
    # (2 processus : vérifie aussi le lancement de processus depuis l'exécutable)
    set_combo(win.sweep_param, "physics.nu")
    win.sweep_values.setText("0.01, 0.02")
    win.sweep_jobs.setValue(2)
    win.run_sweep_gui()
    t0 = time.time()
    while win.thread is not None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.02)
    ok = ok and not errors and len(win.sweep_rows) == 2 and (
        win.out_dir() / "balayage.csv").is_file()
    if errors:
        print("SELFTEST ÉCHEC :", errors[0])
    for i in range(win.field_combo.count()):
        win.field_combo.setCurrentIndex(i)
        win.plot_field()
        win.line_start.set_value((0.5, 0.0))
        win.line_end.set_value((0.5, 1.0))
        win.plot_line()
    # cas compressible (rampe M = 2, maillage réduit) : ouverture de l'exemple, maillage,
    # calcul (le fichier de cas pilote tout), champs Mach / p, Cp pariétal
    win.open_case(examples_dir() / "compressible_rampe_mach2.toml")
    for b in win.cfg["mesh"]["blocks"]:
        b["cells"] = [max(c // 4, 4) for c in b["cells"]]
    win.cfg["solver"].update(max_iter=40, steady_scheme="implicit", cfl=5.0)
    win.cfg["output"]["directory"] = str(results_root() / "selftest_compressible")
    win.load_cfg(win.cfg)
    win.summary = None
    for action in (win.generate_mesh, win.run_2d):
        action()
        t0 = time.time()
        while win.thread is not None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.02)
    comp = (not errors and win.summary is not None
            and win.summary.get("solver") == "compressible"
            and win.cfg["flow"]["mach"] == 2.0
            and win.cfg["boundary"]["inlet"]["type"] == "supersonic_inlet"
            and "nu" not in win.cfg["physics"]
            and win.field_combo.currentData() == "Mach")
    if errors:
        print("SELFTEST ÉCHEC (compressible) :", errors[0])
    for key in ("Mach", "p", "rho"):
        set_combo(win.field_combo, key)
        win.plot_field()
    set_combo(win.wall_q, "Cp")
    win.plot_wall()
    win.line_start.set_value((0.0, 0.5))
    win.line_end.set_value((1.5, 0.5))
    win.plot_line()
    # cas 3D (conduite carrée réduite, 8 × 8 dans la section) : maillage, calcul, champs
    # dans un plan z, vue du maillage
    win.open_case(examples_dir() / "conduite_carree_3d.toml")
    win.cfg["mesh"].update(ny=8, nz=8)
    win.cfg["solver"].update(max_iter=20)
    win.cfg["output"]["directory"] = str(results_root() / "selftest_3d")
    win.load_cfg(win.cfg)
    win.summary = None
    for action in (win.generate_mesh, win.run_2d):
        action()
        t0 = time.time()
        while win.thread is not None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.02)
    keys = [win.field_combo.itemData(i) for i in range(win.field_combo.count())]
    d3 = (not errors and win.summary is not None and win.summary.get("dimension") == 3
          and win.mesh.n_cells == 128 and "Uz" in keys
          and (win.out_dir() / "fields.vtk").is_file())
    if errors:
        print("SELFTEST ÉCHEC (3D) :", errors[0])
    for i in range(len(keys)):
        win.field_combo.setCurrentIndex(i)
        win.plot_field()
    # coupe x = cte (section de la conduite, vue y, z), vecteurs dans le plan
    win.slice_axis.setCurrentIndex(win.slice_axis.findData("x"))
    win.vec_check.setChecked(True)
    win.field_combo.setCurrentIndex(win.field_combo.findData("Ux"))
    win.plot_field()
    ax = win.canvas.fig.axes[0]
    d3 = d3 and "plan x = 0.25" in ax.get_title() and ax.get_xlabel() == "y"
    win.draw_mesh()
    app.processEvents()
    ok = ok and comp and d3 and not errors
    if shot:
        win.grab().save(shot)
    print("SELFTEST", "OK" if ok else "ÉCHEC", its, len(win.sweep_rows),
          "compressible" if comp else "compressible ÉCHEC", "3D" if d3 else "3D ÉCHEC")
    return 0 if ok else 1


def run(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    app = QApplication.instance() or QApplication(sys.argv[:1])
    app.setApplicationName(APP_NAME)
    app.setStyle("Fusion")
    icon = Path(__file__).with_name("icon.png")
    if icon.exists():
        from PySide6.QtGui import QIcon
        app.setWindowIcon(QIcon(str(icon)))
    win = MainWindow()
    if "--selftest" in argv:
        shot = argv[argv.index("--selftest") + 1] if len(argv) > argv.index("--selftest") + 1 \
            else None
        return _selftest(win, app, shot)
    win.show()
    for a in argv:
        if a.endswith((".toml", ".json")) and Path(a).exists():
            win.open_case(Path(a))
    return app.exec()
