"""Vues de l'assistant : arbre du modèle, proposition de maillage, diagnostic.

Toutes les règles sont dans `microrans/assistant.py` (sans Qt). Ici : affichage, navigation
vers les pages existantes et application des valeurs au cas (`win.cfg`). Menu Affichage →
« Arbre du modèle » : revient à la liste d'étapes d'origine.
"""
from __future__ import annotations

import copy
import html
import re
import traceback

from PySide6.QtCore import QObject, QPointF, QRectF, QSize, Qt, QTimer
from PySide6.QtGui import (QAction, QColor, QIcon, QPainter, QPen,
                           QPixmap, QPolygonF)
from PySide6.QtWidgets import (QFrame, QGridLayout, QHBoxLayout, QHeaderView, QLabel,
                               QPushButton, QScrollArea, QSizePolicy, QTreeWidget,
                               QTreeWidgetItem, QVBoxLayout, QWidget)

from .. import assistant as A
from .widgets import SciEdit, combo, debounce, set_combo

COLORS = {A.OK: "#1b7f4b", A.TODO: "#1f5fa8", A.ERROR: "#b3261e", A.WARN: "#b26a00",
          A.STALE: "#6d5aa8", A.NONE: "#a3a29c"}
PAGE = {"accueil": 0, "canal1d": 1, "maillage": 2, "physique": 3, "conditions": 4,
        "numerique": 5, "calcul": 6, "resultats": 7, "proposition": 8, "diagnostic": 9}
_DOCS = "https://github.com/Kayoouu/Microrans/blob/HEAD/"
_KEY = Qt.UserRole
ACTION = "action"                                    # nœud qui ouvre un outil, sans état
EXTRA = {"accueil": ("Accueil", "exemples, nouveau cas"),
         "canal1d": ("Canal 1D", "module séparé")}


def state_icon(state: str, size: int = 16) -> QIcon:
    """Pastille d'état : forme ET couleur différentes (lisible sans distinguer les couleurs)."""
    k = 3                                            # dessin suréchantillonné
    pm = QPixmap(size * k, size * k)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing)
    p.scale(k * size / 16.0, k * size / 16.0)
    c = QColor(COLORS.get(state, "#1f5fa8"))
    white = QPen(QColor("white"), 1.9, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin)
    if state == ACTION:                              # flèche
        p.setPen(QPen(c, 1.8, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
        p.drawLine(QPointF(3, 8), QPointF(12.6, 8))
        p.drawPolyline(QPolygonF([QPointF(9, 4.4), QPointF(12.6, 8), QPointF(9, 11.6)]))
    elif state == A.WARN:                            # triangle, point d'exclamation
        p.setPen(QPen(c, 1.5, Qt.SolidLine, Qt.RoundCap, Qt.RoundJoin))
        p.setBrush(c)
        p.drawPolygon(QPolygonF([QPointF(8, 2), QPointF(14.6, 13.6), QPointF(1.4, 13.6)]))
        p.setPen(white)
        p.drawLine(QPointF(8, 6), QPointF(8, 9.3))
        p.drawPoint(QPointF(8, 11.8))
    elif state in (A.TODO, A.NONE):                  # cercle creux (points si à compléter)
        p.setPen(QPen(c, 1.7))
        p.setBrush(QColor("white") if state == A.TODO else Qt.NoBrush)
        p.drawEllipse(QRectF(2, 2, 12, 12))
        if state == A.TODO:
            p.setPen(QPen(c, 2.0, Qt.SolidLine, Qt.RoundCap))
            for x in (5.2, 8.0, 10.8):
                p.drawPoint(QPointF(x, 8))
    else:
        p.setPen(Qt.NoPen)
        p.setBrush(c)
        p.drawEllipse(QRectF(1.2, 1.2, 13.6, 13.6))
        p.setPen(white)
        p.setBrush(Qt.NoBrush)
        if state == A.OK:
            p.drawPolyline(QPolygonF([QPointF(4.7, 8.3), QPointF(7.1, 10.7),
                                      QPointF(11.4, 5.7)]))
        elif state == A.ERROR:
            p.drawLine(QPointF(5.4, 5.4), QPointF(10.6, 10.6))
            p.drawLine(QPointF(10.6, 5.4), QPointF(5.4, 10.6))
        else:                                        # périmé : aiguilles d'horloge
            p.drawLine(QPointF(8, 4.3), QPointF(8, 8.2))
            p.drawLine(QPointF(8, 8.2), QPointF(10.8, 9.8))
    p.end()
    pm.setDevicePixelRatio(k)
    ic = QIcon(pm)
    ic.addPixmap(pm, QIcon.Selected)                 # ligne choisie : couleur conservée
    return ic


def _label(text="", color=None, bold=False, wrap=True) -> QLabel:
    lab = QLabel(text)
    lab.setTextFormat(Qt.RichText)
    lab.setWordWrap(wrap)
    lab.setStyleSheet((f"color:{color};" if color else "") + ("font-weight:600;" if bold else ""))
    lab.setTextInteractionFlags(Qt.TextBrowserInteraction)
    lab.setOpenExternalLinks(True)                   # sources des règles : page GitHub
    return lab


def _esc(t) -> str:
    """Texte brut → HTML, avec les espaces insécables du français (« », : ; ? ! %)."""
    t = re.sub(r"« ", "«\u00a0", str(t))
    return html.escape(re.sub(r" (?=[»:;?!%])", "\u00a0", t))


def _source(text: str) -> str:
    """Source d'une règle ; lien vers la documentation si c'en est une."""
    first = text.split(" ")[0].rstrip(",;")
    url = {"README": "README.md"}.get(first, first if first.startswith("docs/") else "")
    body = _esc(text)
    if url:
        body = f'<a href="{_DOCS}{url}" style="color:#1f5fa8;">{body}</a>'
    return f'<span style="font-size:small; color:#6b6a65;">Source : {body}</span>'


def _clear(lay):
    while lay.count():
        it = lay.takeAt(0)
        wdg = it.widget()
        if wdg is not None:
            wdg.hide()                               # sinon visible jusqu'à sa suppression
            wdg.deleteLater()
        elif it.layout():
            _clear(it.layout())


class Card(QFrame):
    """Encadré : pastille d'état, titre, paragraphes, boutons."""

    def __init__(self, state, title, parent=None):
        super().__init__(parent)
        self.setObjectName("card")
        self.setStyleSheet("#card { background:#fbfbf9; border:1px solid #dddcd6; "
                           f"border-left:4px solid {COLORS[state]}; border-radius:4px; }}")
        self.grid = QGridLayout(self)
        self.grid.setContentsMargins(10, 8, 10, 8)
        self.grid.setHorizontalSpacing(8)
        self.grid.setVerticalSpacing(3)
        self.grid.setColumnStretch(1, 1)
        ic = QLabel()
        ic.setPixmap(state_icon(state, 18).pixmap(QSize(18, 18)))
        self.grid.addWidget(ic, 0, 0, Qt.AlignTop)
        self.grid.addWidget(_label(_esc(title), COLORS[state] if state != A.OK else None, True),
                            0, 1)
        self.row = 1

    def text(self, rich):
        self.grid.addWidget(_label(rich), self.row, 1)
        self.row += 1

    def button(self, text, fn, primary=False):
        b = QPushButton(text)
        b.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
        if primary:
            b.setStyleSheet("font-weight:600;")
        b.clicked.connect(lambda *_: fn())
        self.grid.addWidget(b, self.row, 1, Qt.AlignLeft)
        self.row += 1
        return b


# ============================================================================ arbre
class TreePanel(QWidget):
    def __init__(self, ctl):
        super().__init__()
        self.ctl = ctl
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(6)
        self.next_card = QFrame()
        self.next_card.setObjectName("next")
        self.next_card.setStyleSheet("#next { background:#eef3f9; border:1px solid #c9d6e6; "
                                     "border-radius:4px; }")
        nl = QVBoxLayout(self.next_card)
        nl.setContentsMargins(8, 6, 8, 6)
        nl.setSpacing(4)
        nl.addWidget(_label("Prochaine étape", "#1f5fa8", True))
        self.next_text = _label("")
        nl.addWidget(self.next_text)
        self.next_btn = QPushButton("Y aller")
        self.next_btn.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
        self.next_btn.clicked.connect(lambda: self.ctl.go(self._next))
        nl.addWidget(self.next_btn)
        nl.insertStretch(2, 1)
        self.next_card.setFixedHeight(136)           # l'arbre ne bouge pas sous la souris
        lay.addWidget(self.next_card)
        self.tree = QTreeWidget()
        self.tree.setColumnCount(2)
        self.tree.setHeaderLabels(["Modèle", "Réglage"])
        self.tree.setIndentation(14)
        self.tree.setIconSize(QSize(16, 16))
        self.tree.setUniformRowHeights(True)
        self.tree.setTextElideMode(Qt.ElideRight)
        self.tree.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        h = self.tree.header()
        h.setStretchLastSection(True)
        h.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.tree.itemClicked.connect(lambda it, _c: self.ctl.go(it.data(0, _KEY)))
        self.tree.currentItemChanged.connect(lambda *_: self._details())
        lay.addWidget(self.tree, 1)
        self.details = _label("")
        self.details.setAlignment(Qt.AlignTop)
        sc = QScrollArea()
        sc.setWidgetResizable(True)
        sc.setWidget(self.details)
        self.details.setContentsMargins(6, 4, 6, 4)
        sc.setFixedHeight(168)
        lay.addWidget(sc)
        leg = QGridLayout()
        leg.setSpacing(3)
        for i, s in enumerate((A.OK, A.TODO, A.ERROR, A.WARN, A.STALE, A.NONE)):
            ic = QLabel()
            ic.setPixmap(state_icon(s, 12).pixmap(QSize(12, 12)))
            leg.addWidget(ic, i // 3, 2 * (i % 3))
            t = _label(f'<span style="font-size:small;">'
                       f'{"vide" if s == A.NONE else A.STATE_LABELS[s]}</span>', "#52514e",
                       wrap=False)
            leg.addWidget(t, i // 3, 2 * (i % 3) + 1)
        leg.setColumnStretch(5, 1)
        lay.addLayout(leg)
        self.setMinimumWidth(280)
        self.root = None
        self._next = "geometrie"

    def show_tree(self, root):
        self.root = root
        cur = self.current()
        closed = set()
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            if it.childCount() and not it.isExpanded():
                closed.add(it.data(0, _KEY))
        self.tree.blockSignals(True)
        self.tree.clear()

        def add(parent, n):
            it = QTreeWidgetItem([n.label, n.value])
            it.setIcon(0, state_icon(ACTION if n.key == "maillage.proposition" else n.state))
            it.setData(0, _KEY, n.key)
            it.setForeground(1, QColor("#52514e"))
            tip = f"{n.label}{' — ' + n.value if n.value else ''} ({A.STATE_LABELS[n.state]})"
            tip = "<br>".join([_esc(tip)] + [f"• {_esc(t)}" for _, t in n.messages])
            it.setToolTip(0, tip)
            it.setToolTip(1, tip)
            (parent.addChild if parent else self.tree.addTopLevelItem)(it)
            for c in n.children:
                add(it, c)
            if n.children:
                it.setExpanded(n.key not in closed)
            if n.key == cur:
                self.tree.setCurrentItem(it)
        def other(key):
            it = QTreeWidgetItem(list(EXTRA[key]))
            it.setIcon(0, state_icon(ACTION))
            it.setData(0, _KEY, key)
            it.setForeground(1, QColor("#52514e"))
            self.tree.addTopLevelItem(it)
            if key == cur:
                self.tree.setCurrentItem(it)
        other("accueil")
        for n in root.children:
            add(None, n)
        other("canal1d")
        self.tree.blockSignals(False)
        n, why = A.next_step(root)
        self._next = n.key
        why = why if len(why) < 150 else why[:147].rsplit(" ", 1)[0] + " …"
        self.next_text.setText(f"<b>{_esc(self.path_of(n.key))}</b><br>{_esc(why)}")
        self._details()

    def path_of(self, key) -> str:
        for top in self.root.children:
            if top.key == key:
                return top.label
            if top.find(key):
                return f"{top.label} › {top.find(key).label}"
        return self.root.label

    def current(self):
        it = self.tree.currentItem()
        return it.data(0, _KEY) if it else None

    def select(self, key):
        def look(it):
            if it.data(0, _KEY) == key:
                return it
            return next((r for r in (look(it.child(i)) for i in range(it.childCount())) if r),
                        None)
        for i in range(self.tree.topLevelItemCount()):
            it = look(self.tree.topLevelItem(i))
            if it:
                self.tree.blockSignals(True)
                self.tree.setCurrentItem(it)
                self.tree.blockSignals(False)
                self._details()
                return

    def _details(self):
        if self.root is None:
            return
        extra = [f'<span style="color:{COLORS[s]};">{_esc(t)}</span>'
                 for s, t in self.root.messages]
        n = self.root.find(self.current()) if self.current() else None
        if n is None:
            self.details.setText("<br>".join(extra) or "Cliquer une ligne : la page s'ouvre au "
                                 "bon réglage, les messages s'affichent ici.")
            return
        head = f"<b>{_esc(self.path_of(n.key))}</b>"
        if n.key != "maillage.proposition":
            head += (f' — <span style="color:{COLORS[n.state]};">{A.STATE_LABELS[n.state]}'
                     "</span>")
        if n.value:
            head += f"<br>{_esc(n.value)}"
        out = list(n.messages)
        for c in n.children:                         # parent : ce que disent ses enfants
            out += [(s, f"{c.label} : {t}") for d in c.walk() for s, t in d.messages]
        body = [f'<span style="color:{COLORS[s]};">•</span> {_esc(t)}' for s, t in out]
        self.details.setText("<br>".join([head, *body, *extra]))


# ============================================================================ proposition
class MeshPage(QWidget):
    def __init__(self, ctl):
        super().__init__()
        self.ctl = ctl
        self.before = None                           # cas avant la dernière application
        self._kind = None                            # type de maillage du dernier affichage
        lay = QVBoxLayout(self)
        lay.addWidget(_label("Maillage réglé par la physique", None, True))
        lay.addWidget(_label(_esc("Valeurs calculées à partir de Re, de la longueur des corps "
                                  "et du modèle de turbulence. Rien n'est modifié avant "
                                  "« Appliquer »."), "#52514e"))
        row = QGridLayout()
        self.level = combo([("grossier", "Grossier (mise au point)"), ("normal", "Normal"),
                            ("fin", "Fin")])
        set_combo(self.level, "normal")
        self.domain = combo([("court", "Court"), ("recommandé", "Recommandé"),
                             ("long", "Long")])
        set_combo(self.domain, "recommandé")
        self.yplus = SciEdit(None, True, "auto")
        self.yplus.setToolTip("Parois résolues : y⁺ maximal au centre de la 1re maille, "
                              "niveau normal. Lois de paroi : y⁺ moyen.")
        for i, (t, w) in enumerate((("Finesse", self.level), ("Domaine", self.domain),
                                    ("y⁺ visé", self.yplus))):
            row.addWidget(QLabel(t), 0, i)
            row.addWidget(w, 1, i)
        lay.addLayout(row)
        self.level.currentIndexChanged.connect(lambda *_: self.refresh())
        self.domain.currentIndexChanged.connect(lambda *_: self.refresh())
        self.yplus.valueChanged.connect(self.refresh)
        self.head = _label("")
        self.head.setStyleSheet("background:#eef3f9; border:1px solid #c9d6e6; "
                                "border-radius:4px; padding:8px;")
        lay.addWidget(self.head)
        self.body = QVBoxLayout()
        self.body.setSpacing(6)
        lay.addLayout(self.body)
        row = QHBoxLayout()
        self.apply_btn = QPushButton("Appliquer au cas")
        self.apply_btn.setStyleSheet("font-weight:600;")
        self.apply_btn.clicked.connect(lambda: self.apply())
        self.mesh_btn = QPushButton("Appliquer et mailler")
        self.mesh_btn.clicked.connect(lambda: self.apply(mesh=True))
        self.undo_btn = QPushButton("Annuler l'application")
        self.undo_btn.clicked.connect(self.undo)
        for b in (self.apply_btn, self.mesh_btn, self.undo_btn):
            row.addWidget(b)
        lay.addLayout(row)
        self.study_btn = QPushButton("Étude de maillage : calculer les 3 finesses (GCI)")
        self.study_btn.setToolTip("Trois calculs complets, l'un après l'autre, même domaine ; "
                                  "l'incertitude de maillage apparaît dans le diagnostic.")
        self.study_btn.clicked.connect(lambda: self.ctl.start_study())
        lay.addWidget(self.study_btn)
        self.info = _label("", "#52514e")
        lay.addWidget(self.info)
        lay.addStretch(1)
        self.proposal = None

    def propose(self, level=None):
        w = self.ctl.win
        return A.propose_mesh(w.cfg, level or self.level.currentData(),
                              self.domain.currentData(), self.yplus.value() or None,
                              w.base_dir())

    def refresh(self):
        kind = str(self.ctl.win.cfg.get("mesh", {}).get("type"))
        if kind != self._kind:                       # trou 3D : 71 000 mailles au niveau normal, commencer plus grossier
            if "hole" in (kind, self._kind):
                self.level.blockSignals(True)
                set_combo(self.level, "grossier" if kind == "hole" else "normal")
                self.level.blockSignals(False)
            self.domain.setEnabled(kind != "hole")
            self._kind = kind
        p = self.proposal = self.propose()
        _clear(self.body)
        for b in (self.apply_btn, self.mesh_btn, self.study_btn):
            b.setEnabled(p.ok)
        self.undo_btn.setEnabled(self.before is not None)
        if not p.ok and not p.items:
            self.head.setText(f"<b>Pas de proposition pour ce cas.</b><br>{_esc(p.why_not)}")
            self.info.setText("")
            return
        ctx = " &nbsp;·&nbsp; ".join(f"{_esc(k)} : <b>{_esc(v)}</b>" for k, v in p.context)
        txt = f"Régime : <b>{_esc(p.regime)}</b> &nbsp;·&nbsp; {ctx}<br>"
        txt += f"Résultat attendu : ≈ <b>{A._g(p.cells)} cellules</b>"
        if p.yplus_mean is not None:
            txt += (f", y⁺ ≈ <b>{A.g2(p.yplus_mean)}</b> en moyenne et "
                    f"<b>{A.g2(p.yplus_max)}</b> au "
                    "maximum")
        self.head.setText(txt + ".")
        for i in p.items:
            same = i.before == i.value
            c = QFrame()
            c.setObjectName("it")
            c.setStyleSheet("#it { background:#fbfbf9; border:1px solid #dddcd6; "
                            "border-radius:4px; }")
            g = QGridLayout(c)
            g.setContentsMargins(10, 6, 10, 6)
            g.setVerticalSpacing(2)
            g.setColumnStretch(0, 1)
            g.addWidget(_label(_esc(i.label), None, True), 0, 0)

            def val(v):
                return "défaut" if v is None else A._g(v)
            v = (f"{_esc(val(i.value))} (inchangé)" if same else
                 f'<span style="color:#6b6a65;">{_esc(val(i.before))}</span> → '
                 f'<b>{_esc(val(i.value))}</b>')
            lab = _label(v, wrap=isinstance(i.value, list))
            lab.setAlignment(Qt.AlignRight | Qt.AlignTop)
            g.addWidget(lab, 0, 1)
            g.addWidget(_label(f'<span style="color:#3b3a37;">{_esc(i.why)}</span><br>'
                               + _source(i.source)), 1, 0, 1, 2)
            self.body.addWidget(c)
        for n in p.notes:
            c = Card(A.WARN if p.ok else A.ERROR, "Remarque")
            c.text(_esc(n))
            self.body.addWidget(c)
        cells = [self.propose(lv).cells for lv in A.LEVELS]
        self.info.setText("Étude de maillage : ≈ " + " / ".join(A._g(c) for c in cells if c) + " cellules"
                          + (", trois calculs, plusieurs heures en 3D." if kind == "hole" else "."))

    def apply(self, mesh=False):
        if self.proposal is None or not self.proposal.ok:
            return
        self.before = copy.deepcopy(self.ctl.win.cfg)
        self.ctl.set_cfg(A.apply_proposal(self.ctl.win.cfg, self.proposal),
                         "Maillage proposé appliqué au cas")
        if mesh:
            self.ctl.win.generate_mesh()

    def undo(self):
        if self.before is not None:
            cfg, self.before = self.before, None
            self.ctl.set_cfg(cfg, "Réglages précédents rétablis")


# ============================================================================ diagnostic
class DiagnosticPage(QWidget):
    def __init__(self, ctl):
        super().__init__()
        self.ctl = ctl
        lay = QVBoxLayout(self)
        lay.addWidget(_label("Diagnostic du calcul", None, True))
        lay.addWidget(_label(_esc("Règles fixes : chaque constat cite la valeur mesurée, "
                                  "l'action et sa source. Un calcul « convergé » peut être "
                                  "faux."), "#52514e"))
        self.banner = _label("")
        lay.addWidget(self.banner)
        self.body = QVBoxLayout()
        self.body.setSpacing(6)
        lay.addLayout(self.body)
        lay.addStretch(1)

    def refresh(self):
        c = self.ctl
        _clear(self.body)
        if c.summary is None:
            self.banner.setText("Aucun calcul terminé : le diagnostic apparaît à la fin du "
                                "calcul." + (f"<br><br><b>Dernier échec</b> : {_esc(c.failure)}"
                                             if c.failure else ""))
            self.banner.setStyleSheet("")
            return
        st, phrase = A.verdict(c.findings)
        stale = A.changed_keys(c.run_cfg, c.win.cfg)
        if stale:
            phrase = ("Ce diagnostic concerne le calcul précédent. Réglages modifiés depuis : "
                      + " ; ".join(stale[:4]) + (" …" if len(stale) > 4 else "") + ".")
            st = A.STALE
        self.banner.setText(f"<b>{_esc(phrase)}</b>")
        self.banner.setStyleSheet(f"background:#fbfbf9; border:2px solid {COLORS[st]}; "
                                  "border-radius:4px; padding:8px;")
        studied = A.propose_mesh(c.run_cfg, base_dir=c.win.base_dir()).ok
        for f in c.findings:
            card = Card(f.state, f.title)
            card.text(f"<b>Mesuré :</b> {_esc(f.measured)}.")
            if f.why:
                card.text(f'<span style="color:#3b3a37;">{_esc(f.why)}</span>')
            if f.action:
                card.text(f"<b>À faire :</b> {_esc(f.action)}.")
            if f.source:
                card.text(_source(f.source))
            if f.rule == "gci" and f.go:      # moins de 3 maillages
                if not studied:
                    card.text(_esc("Ce type de maillage n'est pas réglé par la proposition : "
                                   "raffiner à la main d'un facteur 2 et recalculer."))
                    self.body.addWidget(card)
                    continue
                card.button("Calculer les 3 finesses", c.start_study, True)
            elif f.fix and not stale:
                card.button(f.fix_label or "Appliquer", lambda f=f: c.apply_fix(f), True)
            elif f.go and f.state not in (A.OK, A.NONE):
                card.button("Ouvrir le réglage", lambda f=f: c.go(f.go))
            self.body.addWidget(card)


# ============================================================================ contrôleur
class Assistant(QObject):
    """Relie la fenêtre principale aux règles. La fenêtre appelle run_started, run_done,
    run_failed et reset ; tout le reste suit les changements du cas (texte TOML retracé à
    chaque modification)."""

    def __init__(self, win):
        super().__init__(win)
        self.win = win
        self.guessed = set()
        self.records, self._queue = [], []
        self.reset(keep_records=False)
        self.panel = TreePanel(self)
        self.mesh_page, self.diag_page = MeshPage(self), DiagnosticPage(self)
        for w in (self.mesh_page, self.diag_page):
            sc = QScrollArea()
            sc.setWidgetResizable(True)
            sc.setWidget(w)
            win.pages.addWidget(sc)
        split = win.centralWidget()
        split.insertWidget(0, self.panel)
        self._checks = (None, [])
        self._timer = debounce(self, 200, self.refresh)
        win.toml_edit.textChanged.connect(self._timer.start)
        win.stop_btn.clicked.connect(self._queue.clear)      # arrête aussi l'étude de maillage
        m = win.menuBar().addMenu("Affi&chage")
        self.toggle = QAction("Assistant (arbre du cas)", win, checkable=True, checked=True)
        self.toggle.toggled.connect(self.show_tree)
        m.addAction(self.toggle)
        self.show_tree(True)
        self.refresh()

    # ------------------------------------------------------------------ affichage
    def show_tree(self, on: bool):
        w = self.win
        self.panel.setVisible(on)
        w.nav.setVisible(not on)
        total = max(sum(w.centralWidget().sizes()), 1300)
        left = 300 if on else 150                    # tracé : même largeur dans les deux cas
        pages = 490 if on else int(0.47 * total)
        w.centralWidget().setSizes([left if on else 0, 0 if on else left, pages,
                                    total - left - pages])
        if not on and w.pages.currentIndex() >= PAGE["proposition"]:
            w.nav.setCurrentRow(PAGE["maillage"])

    def _mesh(self):
        """(maillage affiché, périmé ?)"""
        w = self.win
        return w.mesh, w.mesh is not None and w._mesh_of != w._mesh_sig()

    def _mesh_checks(self, mesh):
        if mesh is None:
            return []
        if self._checks[0] is not mesh:              # coûteux à 10⁶ cellules : une fois
            self._checks = (mesh, mesh.check())
        return self._checks[1]

    def refresh(self):
        w = self.win
        try:
            mesh, stale = self._mesh()
            self.panel.show_tree(A.case_tree(
                w.cfg, w.base_dir(), mesh, stale, self.guessed, self.run_cfg, self.summary,
                self.findings, self.failure, self._mesh_checks(mesh)))
            if w.pages.currentIndex() == PAGE["proposition"]:
                self.mesh_page.refresh()
            elif w.pages.currentIndex() == PAGE["diagnostic"]:
                self.diag_page.refresh()
        except Exception:                            # noqa: BLE001 — l'outil reste utilisable
            w.log("Assistant : erreur interne\n" + traceback.format_exc())

    # ------------------------------------------------------------------ navigation
    def go(self, key):
        """Ouvre la page du nœud au bon champ."""
        root, w = self.panel.root, self.win
        if key in EXTRA:
            self.panel.select(key)
            w.nav.setCurrentRow(PAGE[key])
            w.pages.setCurrentIndex(PAGE[key])
            return
        node = root.find(key) if root else None
        if node is None:
            return
        self.panel.select(key)
        page = node.page or "maillage"
        if page == "toml":
            w.tabs.setCurrentIndex(1)
            return
        i = PAGE[page]
        if i >= PAGE["proposition"]:
            w.nav.setCurrentRow(-1)                  # un clic ultérieur sur la liste agira
            w.pages.setCurrentIndex(i)
            (self.mesh_page if page == "proposition" else self.diag_page).refresh()
            w.pages.widget(i).verticalScrollBar().setValue(0)
            return
        w.nav.setCurrentRow(i)
        w.pages.setCurrentIndex(i)
        if key.startswith("cl.") and not isinstance(
                w.cfg.get("boundary", {}).get(key[3:]), dict):
            # frontière connue avant le maillage : ligne créée avec la condition supposée,
            # comme le fait la génération du maillage
            w.cfg.setdefault("boundary", {})[key[3:]] = w._guess_bc(key[3:], "patch")
            self.guessed.add(key[3:])
            w._fill_bc_table()
            w._refresh_toml()
            w.statusBar().showMessage(f"« {key[3:]} » : condition supposée d'après son nom, à "
                                      "vérifier", 8000)
            self._show_field(("boundary", key[3:], "type"))
            return
        if node.path:
            self._show_field(node.path)
        if key.startswith("cl.") and key[3:] in self.guessed:
            self.guessed.discard(key[3:])            # condition supposée : vue
            self._timer.start()

    def _show_field(self, path):
        w = self.win
        if path[0] == "boundary":
            name = path[1] if len(path) > 1 else None
            t = w.bc_table
            for r in range(t.rowCount()):
                if t.item(r, 0) and t.item(r, 0).text() == name:
                    col = {"U": 2, "velocity": 2, "p": 4, "p0": 4, "T": 5, "q": 6,
                           "flow_rate": 7, "scalars": 8, "type": 1}.get(path[-1], 0)
                    t.setFocus()
                    t.clearSelection()
                    for c in range(t.columnCount()):
                        if t.item(r, c):
                            t.item(r, c).setSelected(True)
                    t.setCurrentCell(r, col)
                    if col == 1 and t.cellWidget(r, 1):
                        self._flash(t.cellWidget(r, 1))
            return
        if path[0] == "bodies":
            return self._flash(w.body_list)
        if path == ("physics", "nu") and "reynolds" in w.cfg.get("physics", {}):
            path = ("physics", "reynolds")
        found = next((wd for p, wd, *_ in w.binder.items if p == tuple(path)), None)
        if found is not None:
            self._flash(found)

    def _flash(self, wdg):
        """Champ visible, actif, encadré 1.5 s."""
        area = self.win.pages.currentWidget()
        area.ensureWidgetVisible(wdg, 20, 80)
        wdg.setFocus()
        old = wdg.styleSheet()
        name = type(wdg).__name__
        base = {"SciEdit": "QLineEdit", "Vec2": "QLineEdit"}.get(name, name)
        wdg.setStyleSheet(f"{base} {{ border: 2px solid #eb6834; }}")
        QTimer.singleShot(1500, wdg, lambda: wdg.setStyleSheet(old))

    # ------------------------------------------------------------------ cas
    def set_cfg(self, cfg, message):
        """Remplace le cas (proposition, correction) comme « Appliquer le TOML »."""
        self.win.load_cfg(cfg)
        self.win.statusBar().showMessage(message, 6000)
        self.win.log(f"Assistant : {message}.")
        self.refresh()

    def apply_fix(self, f):
        self.mesh_page.before = copy.deepcopy(self.win.cfg)
        what = ", ".join(f"[{'.'.join(p[:-1])}] {p[-1]} = {A._g(v)}" for p, v in f.fix.items())
        self.set_cfg(A.apply_values(self.win.cfg, f.fix), f"« {f.title} » : {what}")
        if f.go:
            self.go(f.go)

    def reset(self, keep_records=True):
        """Autre cas ouvert : plus de résultat à diagnostiquer."""
        self.run_cfg = self._started = None
        self.summary, self.findings, self.failure = None, [], ""
        self.guessed.clear()
        self._queue.clear()
        if not keep_records:
            self.records.clear()

    # ------------------------------------------------------------------ calculs
    def run_started(self, cfg):
        self._started = cfg
        self.failure = ""

    def run_done(self, summary, solver):
        # résultat fourni sans « Lancer » (tests, scripts) : le cas affiché
        self.run_cfg = self._started or copy.deepcopy(self.win.cfg)
        self.summary, self.failure = summary, ""
        self._started = None                         # échec ultérieur (maillage…) : autre tâche
        hist = solver.history if summary.get("mode") == "steady" else None
        try:
            self.records.append(A.study_record(self.run_cfg, summary))
            self.findings = A.diagnose(self.run_cfg, summary, hist, self.win.base_dir(),
                                       self._mesh_checks(solver.mesh), self.records)
        except Exception:                            # noqa: BLE001 — le résultat du calcul reste affiché
            self.findings = []
            self.win.log("Assistant : erreur interne\n" + traceback.format_exc())
        self.refresh()
        if self._queue:                              # étude de maillage : niveau suivant
            QTimer.singleShot(0, self, self._next_level)
        elif self.toggle.isChecked():
            self.go("resultats.diagnostic")

    def run_failed(self, msg):
        self._queue.clear()
        if self._started is not None:
            self.failure = msg.split("\n\n")[0].strip()
            self._started = None
            self.refresh()

    def start_study(self):
        """Trois finesses à domaine égal, l'une après l'autre ; résultats dans des
        sous-dossiers maillage_<niveau>."""
        if self.win.thread is not None:
            return
        w = self.win
        base = copy.deepcopy(w.cfg)
        self.mesh_page.before = copy.deepcopy(base)
        p = A.propose_mesh(base, "normal", self.mesh_page.domain.currentData(),
                           self.mesh_page.yplus.value() or None, w.base_dir())
        if not p.ok:
            w.statusBar().showMessage(p.why_not, 8000)
            return
        out = str(base.get("output", {}).get("directory") or "results/cas")
        for lv in A.LEVELS:
            q = A.propose_mesh(base, lv, self.mesh_page.domain.currentData(),
                               self.mesh_page.yplus.value() or None, w.base_dir())
            c = A.apply_proposal(base, q)
            c.setdefault("output", {})["directory"] = f"{out}/maillage_{lv}"
            self._queue.append((lv, c))
        self._next_level()

    def _next_level(self):
        if not self._queue or self.win.thread is not None:
            return
        lv, c = self._queue.pop(0)
        self.set_cfg(c, f"Étude de maillage : niveau {lv}")
        self.win.run_2d()
