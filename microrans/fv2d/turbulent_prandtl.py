"""Prandtl (ou Schmidt) turbulent : α_t = ν_t / Pr_t, Pr_t donné par un nombre ou par une formule publiée du
nombre de Péclet turbulent Pe_t = ν_t/α, évaluée partout (mailles et faces).

"kays-crawford" : Kays et Crawford (1993), lue dans NASA 20160010069 (éq. 5) et arXiv 2203.07878 (éq. 5.9) :
    1/Pr_t = 1/(2P) + C Pe_t/√P − (C Pe_t)² [1 − exp(−1/(C Pe_t √P))],  C = 0.3, P = 0.85
    0.85 loin des parois (Pe_t grand), 1.7 contre la paroi.
"kays" : Kays (1994), lue dans arXiv 2607.22246 (éq. 24) : Pr_t = 0.85 + 0.7/Pe_t. Métaux liquides.

Près d'une paroi lisse, une DNS donne Pr_t de 1.2 (paroi) à 0.85 (y⁺ > 50) (arXiv 2611.14276, éq. 5.7). Avec 0.85
partout, le flux de chaleur est trop fort, même avec la viscosité turbulente exacte. Mesures : docs/chaleur_turbulente.md."""
from __future__ import annotations

FAR = 0.85                   # Pr_t loin des parois, commun aux deux formules
LAWS = {"kays-crawford": "Kays-Crawford (0.85 loin des parois, jusqu'à 1.7 contre elles)",
        "kays": "Kays 1994 (0.85 + 0.7 α/ν_t)"}
C_KC = 0.3


def default_pr_t(model: str):
    """Pr_t quand le cas n'en donne pas (modèle : nom canonique). k-ε Launder-Sharma : 0.85, car sa viscosité turbulente
    est trop faible près des parois et la formule y aggrave l'erreur."""
    return FAR if model in ("ke", "laminar") else "kays-crawford"


def parse(value, label: str):
    """Nombre > 0, ou nom de formule ; ValueError sinon."""
    if isinstance(value, str):
        name = value.strip().lower().replace("_", "-").replace(" ", "-")
        if name in LAWS:
            return name
        try:
            value = float(value)
        except ValueError:
            raise ValueError(f"{label} = {value!r} : nombre > 0, ou " + " ou ".join(f'"{k}"' for k in LAWS)
                             + " attendu.") from None
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not 0.0 < value < float("inf"):
        raise ValueError(f"{label} = {value!r} : nombre > 0, ou " + " ou ".join(f'"{k}"' for k in LAWS) + " attendu.")
    return float(value)


def eddy_diffusivity(nut, pr_t, alpha: float, xp):
    """α_t = ν_t / Pr_t ; pr_t : sortie de `parse`, alpha : diffusivité moléculaire (α ou D)."""
    if not isinstance(pr_t, str):
        return nut / pr_t
    if alpha <= 0.0:                                      # Pe_t infini
        return nut / FAR
    r = alpha / xp.maximum(nut, 1e-12 * alpha)            # 1/Pe_t
    if pr_t == "kays":
        return nut / (FAR + 0.7 * r)
    # 1/Pr_t = (1 + φ)/(2P), φ = 2(x − 1 + e⁻ˣ)/x², x = 1/(C Pe_t √P) : même formule, sans différence de grands nombres
    x = r / (C_KC * FAR ** 0.5)
    phi = xp.where(x > 0.01, 2.0 * (x + xp.expm1(-x)) / (x * x),
                   1.0 - x / 3.0 * (1.0 - x / 4.0 * (1.0 - x / 5.0 * (1.0 - x / 6.0))))
    return nut * (1.0 + phi) / (2.0 * FAR)


def describe(pr_t) -> str:
    return LAWS[pr_t] if isinstance(pr_t, str) else f"{pr_t:g} partout"


def notes(energy: dict, model: str) -> list[str]:
    """Limite mesurée du réglage par défaut (energy : section [energy] du cas)."""
    Pr = float(energy.get("Pr", 0.71))
    if model == "laminar" or energy.get("Pr_t") is not None or Pr >= 0.1:
        return []
    return [f"Pr = {Pr:g} (métal liquide) : avec le Prandtl turbulent par défaut, Nusselt trop fort, de 14 % en moyenne "
            "avec SA, k-ω et SST, 25 % avec k-ε (tuyau et canal, Pr ≤ 0.05). Choisir [energy] Pr_t = \"kays\" "
            "(5 % en moyenne, 2 % avec k-ε)."]
