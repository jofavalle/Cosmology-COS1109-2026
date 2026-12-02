#!/usr/bin/env python3
"""Comprueba con sympy las formas cerradas que deduce el informe del Parcial 3.

Cada control parte de las definiciones del enunciado (el potencial, las ecs. (2) y (3), la
ecuacion de Klein-Gordon y la de Friedmann) y llega al resultado por un camino distinto del
del informe: derivando, sustituyendo o desarrollando en serie, nunca copiando la formula
que se comprueba. Los dos controles negativos meten un error a proposito y tienen que
fallar; si pasaran, el control no estaria mirando nada.

Sale con 1 si un control falla o si un control negativo pasa.

Uso, desde la raiz del repositorio:
    .venv/bin/python parciales/parcial-3-inflacion-natural/comprobar_derivaciones.py
"""

from __future__ import annotations

import sympy as sp

phi, f, m, MP, N, w, Nrh = sp.symbols("phi f m M_P N w N_rh", positive=True)
x = phi / (2 * f)
V = m**4 * (1 + sp.cos(phi / f))
Vp, Vpp = sp.diff(V, phi), sp.diff(V, phi, 2)
eps = MP**2 / 2 * (Vp / V)**2
eta = MP**2 * Vpp / V
T = sp.tan(x)

RESULTADOS = []


def cero(expr, sustituciones=None) -> bool:
    """expr es identicamente cero: simplificacion y, por si acaso, 40 puntos al azar."""
    e = sp.simplify(sp.trigsimp(expr))
    if e == 0:
        return True
    libres = sorted(e.free_symbols, key=str)
    import random
    random.seed(7)
    for _ in range(40):
        valores = {s: sp.Rational(random.randint(11, 97), 13) for s in libres}
        if sustituciones:
            valores.update(sustituciones)
        if abs(complex(e.subs(valores).evalf(30))) > 1e-20:
            return False
    return True


def control(nombre: str, expr, negativo: bool = False) -> None:
    ok = cero(expr)
    bien = ok != negativo
    RESULTADOS.append(bien)
    if negativo:
        estado = "falla, como debe" if not ok else "PASA Y NO DEBERIA"
    else:
        estado = "correcto" if ok else "FALLA"
    print(f"  {'ok ' if bien else 'MAL'} {nombre}: {estado}")


print("Parte I")
control("V(phi + 2 pi f) = V(phi)", V.subs(phi, phi + 2 * sp.pi * f) - V)
control("V'(n pi f) = 0", Vp.subs(phi, 3 * sp.pi * f))
control("m_phi^2 = V''(pi f) = m^4 / f^2", Vpp.subs(phi, sp.pi * f) - m**4 / f**2)

print("Parte II")
eps_tan = MP**2 / (2 * f**2) * T**2
eta_tan = -MP**2 / (2 * f**2) * (1 - T**2)
control("eps = (M_P^2 / 2f^2) tan^2(phi/2f)", eps - eps_tan)
control("eta = -(M_P^2 / 2f^2) (1 - tan^2(phi/2f))", eta - eta_tan)
ns1 = -6 * eps + 2 * eta
control("n_s - 1 = -(M_P^2/f^2)(1 + 2 tan^2)", ns1 + MP**2 / f**2 * (1 + 2 * T**2))
control("r = 4 (1 - n_s - M_P^2/f^2)", 16 * eps - 4 * (-ns1 - MP**2 / f**2))
control("r = -8 n_t", 16 * eps + 8 * (-2 * eps))
control("CONTROL NEGATIVO: n_s - 1 con 1 - 2 tan^2",
        ns1 + MP**2 / f**2 * (1 - 2 * T**2), negativo=True)

print("Parte III")
phie = 2 * f * sp.atan(sp.sqrt(2) * f / MP)
control("eps(phi_e) = 1 con tan(phi_e/2f) = sqrt(2) f/M_P", eps.subs(phi, phie) - 1)
control("eta(phi_e) = 1 - M_P^2/(2 f^2)", eta.subs(phi, phie) - (1 - MP**2 / (2 * f**2)))
s = sp.symbols("s", positive=True)                     # s = f/M_P
lim_pequeno = sp.series(2 * sp.atan(sp.sqrt(2) * s), s, 0, 2).removeO()
control("phi_e/f -> 2 sqrt(2) f/M_P para f << M_P", lim_pequeno - 2 * sp.sqrt(2) * s)
u = sp.symbols("u", positive=True)                     # u = M_P/f
lim_grande = sp.series(2 * sp.atan(sp.sqrt(2) / u), u, 0, 2).removeO()
control("phi_e/f -> pi - sqrt(2) M_P/f para f >> M_P", lim_grande - (sp.pi - sp.sqrt(2) * u))

print("Parte IV")
Nphi = 2 * f**2 / MP**2 * sp.log(sp.sin(phie / (2 * f)) / sp.sin(x))
# 0 < phi < pi f: V' < 0, asi que |V'| = -V'.
control("dN/dphi_* = -V/(M_P^2 |V'|)", sp.diff(Nphi, phi) - V / (MP**2 * Vp))
control("N(phi_e) = 0", Nphi.subs(phi, phie))
sin2 = 2 * f**2 / (MP**2 + 2 * f**2) * sp.exp(-MP**2 * N / f**2)
control("sin^2(phie/2f) = 2f^2/(M_P^2 + 2f^2)",
        sp.sin(phie / (2 * f))**2 - 2 * f**2 / (MP**2 + 2 * f**2))
phis = 2 * f * sp.asin(sp.sqrt(sin2))
control("N(phi_*(N)) = N", Nphi.subs(phi, phis) - N)

# IV.3: k = a_e H_e e^-N con a H ~ 1/a en radiacion.
a0, ae, H0, He, kp, T0, Te = sp.symbols("a_0 a_e H_0 H_e k_p T_0 T_e", positive=True)
N_iv3 = sp.log(ae * He / kp)
N_iv3 = N_iv3.subs(He, H0 * (a0 / ae)**2)               # H ~ a^-2 desde a_e hasta hoy
N_iv3 = N_iv3.subs(ae, a0 * T0 / Te)                    # a_e/a_0 = T_0/T_e
control("N = ln(a_0 H_0/k_p) + ln(T_e/T_0)",
        sp.expand_log(N_iv3 - (sp.log(a0 * H0 / kp) + sp.log(Te / T0)), force=True))

# IV.5 y VI.3: limite f >> M_P de n_s y r a N fijo, desarrollando en u = M_P/f.
t2 = sin2 / (1 - sin2)
ns_N = 1 - MP**2 / f**2 * (1 + 2 * t2)
r_N = 8 * MP**2 / f**2 * t2
ns_inf = sp.limit(ns_N.subs(f, MP / u), u, 0)
r_inf = sp.limit(r_N.subs(f, MP / u), u, 0)
control("n_s -> 1 - 2/(N + 1/2) para f -> inf", ns_inf - (1 - 2 / (N + sp.Rational(1, 2))))
control("r -> 8/(N + 1/2) para f -> inf", r_inf - 8 / (N + sp.Rational(1, 2)))
# El potencial cerca del minimo es el de la inflacion caotica, 1/2 m_phi^2 psi^2.
psi = sp.symbols("psi")
cerca = sp.series(V.subs(phi, sp.pi * f + psi), psi, 0, 3).removeO()
control("V(pi f + psi) = (m^4/2f^2) psi^2 + O(psi^4)", cerca - m**4 / (2 * f**2) * psi**2)

print("Parte V")
As_3 = V / (24 * sp.pi**2 * MP**4 * eps)
As_v1 = m**4 * f**2 * sp.cos(x)**4 / (6 * sp.pi**2 * MP**6 * sp.sin(x)**2)
control("A_s = m^4 f^2 cos^4 / (6 pi^2 M_P^6 sin^2)", As_3 - As_v1)
H2 = V / (3 * MP**2)
control("r A_s = 2 H_*^2 / (pi^2 M_P^2)", 16 * eps * As_3 - 2 * H2 / (sp.pi**2 * MP**2))

print("Parte VI")
# VI.2: Klein-Gordon y Friedmann reescritos con N = ln a y pi = dphi/dN (M_P = 1).
p, dp, Vs, Vps = sp.symbols("pi dpi V Vp")
H2e = Vs / (3 - p**2 / 2)
# phidot = H pi; phiddot = H (dH/dN pi + H dpi/dN) = H^2 (dpi/dN - eps_H pi), eps_H = pi^2/2
kg = H2e * (dp - p**3 / 2) + 3 * H2e * p + Vps
dp_sol = sp.solve(sp.Eq(kg, 0), dp)[0]
control("dpi/dN = -(3 - pi^2/2)(pi + V'/V)", dp_sol + (3 - p**2 / 2) * (p + Vps / Vs))
control("H^2 (3 - pi^2/2) = V reproduce Friedmann",
        H2e - (H2e * p**2 / 2 + Vs) / 3)

# VI.4: N_rh e-folds con w constante entre a_e y el inicio de la radiacion.
rho_e, T_rh = sp.symbols("rho_e T_rh", positive=True)
# Instantaneo: a_e/a_0 = T_0/T_e con T_e ~ rho_e^(1/4). Con la fase: a_e = a_rh e^-N_rh,
# a_rh/a_0 = T_0/T_rh y T_rh = T_e (rho_rh/rho_e)^(1/4) = T_e e^(-3(1+w) N_rh/4).
ln_ae_inst = sp.log(T0 / Te)
ln_ae_rh = -Nrh + sp.log(T0 / (Te * sp.exp(-3 * (1 + w) * Nrh / 4)))
dN = sp.expand_log(ln_ae_rh - ln_ae_inst, force=True)
control("Delta N = -(1 - 3w) N_rh / 4", sp.simplify(dN + (1 - 3 * w) * Nrh / 4))
control("CONTROL NEGATIVO: Delta N con +(1 - 3w)",
        sp.simplify(dN - (1 - 3 * w) * Nrh / 4), negativo=True)

# VI.5: la integral de Lyth con el r del propio modelo es la excursion exacta.
Ns = sp.symbols("N_s", positive=True)
phiN = phis.subs(N, Ns)
dphidN = sp.diff(phiN, Ns)
control("|dphi/dN| = M_P sqrt(r/8) = M_P sqrt(2 eps)",
        sp.simplify(dphidN**2 - MP**2 * 2 * eps.subs(phi, phiN)))

# VI.6: alpha_s = -dn_s/dN.
alpha = -sp.diff(ns_N, N)
alpha_t = -2 * MP**4 / f**4 * t2 * (1 + t2)
control("alpha_s = -2 (M_P/f)^4 tan^2 (1 + tan^2)", alpha - alpha_t)

malos = RESULTADOS.count(False)
print()
if malos:
    print(f"{malos} de {len(RESULTADOS)} controles NO dan lo esperado")
    raise SystemExit(1)
print(f"TODO CORRECTO: {len(RESULTADOS)} controles, dos de ellos negativos que fallan como deben")
