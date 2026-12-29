"""k-ω SST de Menter, version 2003.

Réf. : Menter, Kuntz & Langtry, « Ten Years of Industrial Experience with the SST
       Turbulence Model », Turbulence, Heat and Mass Transfer 4 (2003) ;
       https://turbmodels.larc.nasa.gov/sst.html
ν_t = a1 k / max(a1 ω, S F2), limiteur de production 10 β* k ω, CD_kω borné à 1e-10.
Condition pariétale : 1/√ω = 0 (les solveurs résolvent g = 1/√ω) ; sorties : ω_w = 10 · 6ν / (β1 Δy₁²).
"""
from __future__ import annotations

from ._xp import anp

from .base import (TurbulenceModel, float_array, k_omega_freestream, k_omega_guess,
                   linearize_source)


class MenterSST(TurbulenceModel):
    name = "sst"
    label = "k-ω SST (Menter 2003)"
    variables = ("k", "omega")
    floors = {"k": 1e-14, "omega": 1e-10}

    a1, beta_star = 0.31, 0.09
    sigma_k1, sigma_w1, beta1, gamma1 = 0.85, 0.5, 0.075, 5.0 / 9.0
    sigma_k2, sigma_w2, beta2, gamma2 = 1.0, 0.856, 0.0828, 0.44
    cr2 = 2.0                                    # SST-RC (Smirnov et Menter, 2009) ; c_r1 = c_r3 = 1

    c_theta = 0.3                                # flux de chaleur au gradient généralisé, dans G_k seulement

    def __init__(self, grid, nu, rotation_correction: bool = False, buoyancy_production: bool = False):
        super().__init__(grid, nu)
        self.rotation_correction = bool(rotation_correction)
        self.buoyancy_production = bool(buoyancy_production)
        if self.rotation_correction:
            self.label = self.label + ", correction de rotation (RC)"

    def production_factor(self, flow, w):
        """f_r1 de SST-RC, borné à [0 ; 1.25] : multiplie P_k et P_ω (1 sans la correction).

        Publié : r̃ ∝ 1/W. Là où la vorticité absolue W s'annule (cœur d'un canal tournant, où le
        profil prend justement la pente 2Ω), f_r1 saute de 1.25 à 0 selon son signe et le calcul oscille
        sans converger. W est donc remplacé par √(W² + (0.1 S)²) : converge, frottement changé de 0.4 %
        au plus (canal, Re_b = 20 000, Ro = 0.45)."""
        if not self.rotation_correction:
            return 1.0
        f = flow.rotation_factor(lambda s2, w2: anp.sqrt(w2 + 0.01 * s2)
                                 * anp.maximum(s2, 0.09 * w ** 2) ** 1.5, self.cr2)
        self.f_rotation = anp.clip(f, 0.0, 1.25)
        return self.f_rotation

    def wall_value(self, name, d1):
        d1 = float_array(d1)
        if name == "omega":
            return 60.0 * self.nu / (self.beta1 * d1 ** 2)      # Menter ; sorties seulement (1/√ω = 0)
        return d1 * 0.0

    def initial_state(self, flow, nut0):
        k, omega = k_omega_guess(self, nut0, beta=self.beta1)
        if len(self.wall_nodes):
            omega[0], omega[-1] = self.wall_values("omega")
        return {"k": k, "omega": omega}

    def freestream_values(self, velocity, intensity=0.001, viscosity_ratio=0.1, length=1.0):
        k, omega = k_omega_freestream(self.nu, velocity, intensity, viscosity_ratio)
        return {"k": k, "omega": omega}

    def blending(self, k, w, cross):
        """Fonctions de raccordement F1 et F2 (cross = ∇k·∇ω)."""
        nu, d, bs = self.nu, self.d, self.beta_star
        sqk = anp.sqrt(anp.maximum(k, 0.0))
        cd_kw = anp.maximum(2.0 * self.sigma_w2 * cross / w, 1e-10)
        arg1 = anp.minimum(anp.maximum(sqk / (bs * w * d), 500.0 * nu / (d ** 2 * w)),
                          4.0 * self.sigma_w2 * k / (cd_kw * d ** 2))
        arg2 = anp.maximum(2.0 * sqk / (bs * w * d), 500.0 * nu / (d ** 2 * w))
        return anp.tanh(arg1 ** 4), anp.tanh(arg2 ** 2)

    def _nut(self, k, w, f2, flow):
        return self._zero_at_walls(self.a1 * k / anp.maximum(self.a1 * w, flow.strain * f2))

    def eddy_viscosity(self, state, flow):
        k, w = state["k"], state["omega"]
        _, f2 = self.blending(k, w, self.ops.grad_dot(k, w, "k", "omega"))
        return self._nut(k, w, f2, flow)

    def update(self, state, flow, step):
        nu, bs = self.nu, self.beta_star
        k, w = state["k"], state["omega"]
        f1, f2 = self.blending(k, w, self.ops.grad_dot(k, w, "k", "omega"))
        nut = self._nut(k, w, f2, flow)
        s2 = flow.strain ** 2
        fr = self.production_factor(flow, w)

        def blend(c1, c2):
            return f1 * c1 + (1.0 - f1) * c2

        sigma_k = blend(self.sigma_k1, self.sigma_k2)
        sigma_w = blend(self.sigma_w1, self.sigma_w2)
        beta = blend(self.beta1, self.beta2)
        gamma = blend(self.gamma1, self.gamma2)

        prod_k, sink_k, buoy_w = fr * anp.minimum(nut * s2, 10.0 * bs * k * w), bs * w, 0.0
        gk = flow.buoyancy_production(k, w, nut, bs, self.c_theta) if self.buoyancy_production else None
        if gk is not None:                       # G_k < 0 : puits implicite ; ω : γ ω/k G_k (C_εb = 1)
            prod_k = prod_k + anp.maximum(gk, 0.0)
            sink_k = sink_k + anp.maximum(-gk, 0.0) / k
            buoy_w = gamma * w / k * gk
        k_new = self._solve(step, "k", nu + sigma_k * nut, prod_k, sink_k)

        # Diffusion croisée (∝ 1/ω) et −βω² linéarisés par Newton.
        cd = 2.0 * (1.0 - f1) * self.sigma_w2 * self.ops.grad_dot(k_new, w, "k", "omega") / w
        q = gamma * fr * s2 + buoy_w + cd - beta * w ** 2
        dq = -2.0 * beta * w - cd / w
        source, sink = linearize_source(w, q, dq)
        w_new = self._solve(step, "omega", nu + sigma_w * nut, source, sink)
        return {"k": k_new, "omega": w_new}

    def extra_fields(self, state, flow):
        k, w = state["k"], state["omega"]
        f1, _ = self.blending(k, w, self.ops.grad_dot(k, w, "k", "omega"))
        return {"eps_total": self.beta_star * k * w, "F1": f1}
