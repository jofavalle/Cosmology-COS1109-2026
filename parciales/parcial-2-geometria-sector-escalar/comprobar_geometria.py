"""Comprobacion simbolica del desarrollo del Parcial 2: geometria del sector escalar.

Metrica ds^2 = -(1 + 2 eps Psi) dt^2 + a^2 (1 + 2 eps Phi) delta_ij dx^i dx^j, donde eps
solo marca el orden de cada termino. Todo se calcula EXACTO a partir de la metrica, sin
aproximar nada, y despues se trunca a primer orden en eps; cada resultado intermedio que
escribe el desarrollo se compara con eso.

1. Las derivadas de la metrica (seccion 1 del desarrollo).
2. Problema 1 (a): g^00, g^0i y g^ij a primer orden, y g^{mu alpha} g_{alpha nu}.
3. Problema 1 (b): Gamma^i_00, Gamma^i_0j y Gamma^i_jk, las 30 componentes una a una,
   y las dos trazas que usa R_ij.
4. Problema 2 (a): Gamma^0_00, Gamma^0_0i y Gamma^0_ij.
5. Problema 2 (b): los cuatro terminos de R_ij por separado, su suma, el orden cero,
   de Sitter y el campo debil de Schwarzschild en coordenadas isotropas. Controles que deben fallar: el orden cero con 2 a a'' + a'^2 en lugar de
   a a'' + 2 a'^2, y el termino de d_i d_j (Phi + Psi) con el signo cambiado.

Uso, desde la raiz del repositorio:
    .venv/bin/python parciales/parcial-2-geometria-sector-escalar/comprobar_geometria.py
"""
import itertools

import sympy as sp

fallos = []


def comprobar(nombre, ok, detalle):
    print(f"[{'OK' if ok else 'FALLO'}] {nombre}: {detalle}")
    if not ok:
        fallos.append(nombre)


def es_cero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def primer_orden(expr):
    """Taylor en eps hasta el termino lineal: f(0) + eps f'(0)."""
    return sp.expand(expr.subs(eps, 0) + eps * sp.diff(expr, eps).subs(eps, 0))


t, x, y, z, eps = sp.symbols("t x y z epsilon")
X = (t, x, y, z)
a = sp.Function("a")(t)
Psi = sp.Function("Psi")(t, x, y, z)
Phi = sp.Function("Phi")(t, x, y, z)
ad, add = sp.diff(a, t), sp.diff(a, t, 2)
H = ad / a
psi, phi = eps * Psi, eps * Phi          # las perturbaciones, marcadas
d = lambda f, k: sp.diff(f, X[k])        # k = 0 es t; k = 1, 2, 3 son x, y, z
delta = lambda i, j: 1 if i == j else 0
ESP = (1, 2, 3)

g = sp.diag(-(1 + 2 * psi), a**2 * (1 + 2 * phi), a**2 * (1 + 2 * phi), a**2 * (1 + 2 * phi))
ginv = g.inv()

# Christoffel exactos, con la formula del enunciado.
Gam = [[[sp.simplify(sum(ginv[m, n] / 2 * (d(g[al, n], be) + d(g[be, n], al) - d(g[al, be], n))
                         for n in range(4)))
         for be in range(4)] for al in range(4)] for m in range(4)]
G1 = [[[primer_orden(Gam[m][al][be]) for be in range(4)] for al in range(4)] for m in range(4)]

print("--- 1. Derivadas de la metrica")
comprobar("d_0 g_00", es_cero(d(g[0, 0], 0) - (-2 * d(psi, 0))), "-2 Psi'")
comprobar("d_k g_00", all(es_cero(d(g[0, 0], k) - (-2 * d(psi, k))) for k in ESP), "-2 d_k Psi")
comprobar("d_0 g_ij", all(es_cero(d(g[i, j], 0) - 2 * a**2 * (H * (1 + 2 * phi) + d(phi, 0)) * delta(i, j))
                          for i in ESP for j in ESP), "2 a^2 [H (1 + 2 Phi) + Phi'] delta_ij, exacta")
comprobar("d_k g_ij", all(es_cero(d(g[i, j], k) - 2 * a**2 * d(phi, k) * delta(i, j))
                          for i in ESP for j in ESP for k in ESP), "2 a^2 d_k Phi delta_ij, exacta")

print("--- 2. Problema 1 (a): la inversa")
g00 = -(1 - 2 * psi)
gij = (1 - 2 * phi) / a**2
comprobar("g^00", es_cero(primer_orden(ginv[0, 0]) - g00), "-(1 - 2 Psi)")
comprobar("g^0i", all(ginv[0, k] == 0 and ginv[k, 0] == 0 for k in ESP), "0, exacta")
comprobar("g^ij", all(es_cero(primer_orden(ginv[i, j]) - gij * delta(i, j)) for i in ESP for j in ESP),
          "delta^ij (1 - 2 Phi) / a^2")
g1inv = sp.diag(g00, gij, gij, gij)
producto = (g1inv * g).applyfunc(primer_orden)
comprobar("g^{mu alpha} g_{alpha nu}", producto == sp.eye(4),
          "con la inversa a primer orden da delta^mu_nu; el resto es (1 - 4 Phi^2) - 1 = O(eps^2)")

print("--- 3. Problema 1 (b): Gamma^i_mu nu")
comprobar("Gamma^i_00", all(es_cero(G1[i][0][0] - d(psi, i) / a**2) for i in ESP), "d_i Psi / a^2")
comprobar("Gamma^i_0j = Gamma^i_j0",
          all(es_cero(G1[i][0][j] - (H + d(phi, 0)) * delta(i, j)) and es_cero(G1[i][j][0] - G1[i][0][j])
              for i in ESP for j in ESP), "delta_ij (H + Phi')")
jk = {(i, j, k): delta(i, j) * d(phi, k) + delta(i, k) * d(phi, j) - delta(j, k) * d(phi, i)
      for i in ESP for j in ESP for k in ESP}
comprobar("Gamma^i_jk", all(es_cero(G1[i][j][k] - jk[i, j, k]) for (i, j, k) in jk),
          "delta_ij d_k Phi + delta_ik d_j Phi - delta_jk d_i Phi, las 27")
# La tabla del desarrollo, componente a componente: el patron de los cuatro casos.
tabla = all(es_cero(G1[i][j][k] - (d(phi, i) if i == j == k else
                                   d(phi, k) if i == j else
                                   d(phi, j) if i == k else
                                   -d(phi, i) if j == k else 0))
            for i in ESP for j in ESP for k in ESP)
comprobar("tabla de Gamma^i_jk", tabla, "ii: d_i Phi, ij: d_j Phi, jj: -d_i Phi, todos distintos: 0")
comprobar("traza Gamma^k_0k", es_cero(sum(G1[k][0][k] for k in ESP) - 3 * (H + d(phi, 0))), "3 (H + Phi')")
comprobar("traza Gamma^k_ik", all(es_cero(sum(G1[k][i][k] for k in ESP) - 3 * d(phi, i)) for i in ESP),
          "3 d_i Phi")

print("--- 4. Problema 2 (a): Gamma^0_mu nu")
G0ij = a**2 * (H * (1 + 2 * phi - 2 * psi) + d(phi, 0))
comprobar("Gamma^0_00", es_cero(G1[0][0][0] - d(psi, 0)), "Psi'")
comprobar("Gamma^0_0i = Gamma^0_i0", all(es_cero(G1[0][0][i] - d(psi, i)) and es_cero(G1[0][i][0] - d(psi, i))
                                         for i in ESP), "d_i Psi")
comprobar("Gamma^0_ij", all(es_cero(G1[0][i][j] - G0ij * delta(i, j)) for i in ESP for j in ESP),
          "delta_ij a^2 [H (1 + 2 Phi - 2 Psi) + Phi']")

print("--- 5. Problema 2 (b): R_ij")
lap = sum(d(d(phi, k), k) for k in ESP)
# Los cuatro terminos tal como los escribe el desarrollo, con H, a y a''.
T1 = lambda i, j: delta(i, j) * ((ad**2 + a * add) * (1 + 2 * phi - 2 * psi) + a * ad * (4 * d(phi, 0) - 2 * d(psi, 0))
                                 + a**2 * d(d(phi, 0), 0) - lap) + 2 * d(d(phi, i), j)
T2 = lambda i, j: -d(d(psi, i), j) - 3 * d(d(phi, i), j)
T3 = lambda i, j: delta(i, j) * a**2 * (3 * H**2 * (1 + 2 * phi - 2 * psi) + 6 * H * d(phi, 0) + H * d(psi, 0))
T4 = lambda i, j: -delta(i, j) * a**2 * (2 * H**2 * (1 + 2 * phi - 2 * psi) + 4 * H * d(phi, 0))
Rij = lambda i, j, c0=(2 * ad**2 + a * add), s=1: (
    delta(i, j) * (c0 * (1 + 2 * phi - 2 * psi) + a**2 * H * (6 * d(phi, 0) - d(psi, 0))
                   + a**2 * d(d(phi, 0), 0) - lap) - s * d(d(phi + psi, i), j))

pares = [(i, j) for i, j in itertools.combinations_with_replacement(ESP, 2)]
# Los controles que deben fallar basta con que fallen en algun par: con i != j el
# orden cero lleva delta_ij = 0 y un error en el no puede verse.
ok = {n: True for n in ("T1", "T2", "T3", "T4", "R")} | {"c0": False, "s": False}
for i, j in pares:
    t1 = sum(d(Gam[al][i][j], al) for al in range(4))
    t2 = -sum(d(Gam[al][i][al], j) for al in range(4))
    t3 = sum(Gam[al][be][al] * Gam[be][i][j] for al in range(4) for be in range(4))
    t4 = -sum(Gam[al][be][j] * Gam[be][i][al] for al in range(4) for be in range(4))
    for nombre, exacto, escrito in (("T1", t1, T1), ("T2", t2, T2), ("T3", t3, T3), ("T4", t4, T4)):
        ok[nombre] &= es_cero(primer_orden(exacto) - escrito(i, j))
    R = primer_orden(t1 + t2 + t3 + t4)
    ok["R"] &= es_cero(R - Rij(i, j))
    ok["c0"] |= not es_cero(R - Rij(i, j, c0=2 * a * add + ad**2))
    ok["s"] |= not es_cero(R - Rij(i, j, s=-1))
comprobar("T1 = d_alpha Gamma^alpha_ij", ok["T1"], "en los 6 pares (i, j)")
comprobar("T2 = -d_j Gamma^alpha_i alpha", ok["T2"], "-d_i d_j Psi - 3 d_i d_j Phi")
comprobar("T3 = Gamma^alpha_beta alpha Gamma^beta_ij", ok["T3"], "solo sobrevive beta = 0")
comprobar("T4 = -Gamma^alpha_beta j Gamma^beta_i alpha", ok["T4"], "solo sobreviven los dos bloques mixtos")
comprobar("R_ij", ok["R"], "delta_ij [(2 a^2 H^2 + a a'')(1 + 2 Phi - 2 Psi) + a^2 H (6 Phi' - Psi') "
                            "+ a^2 Phi'' - lap Phi] - d_i d_j (Phi + Psi)")
comprobar("control: 2 a a'' + a'^2", ok["c0"], "el orden cero mal escrito se detecta")
comprobar("control: signo de d_i d_j", ok["s"], "el signo cambiado se detecta")

orden0 = Rij(1, 1).subs(eps, 0)
comprobar("orden cero", es_cero(orden0 - (2 * ad**2 + a * add)), "delta_ij (2 a'^2 + a a'')")
h0 = sp.symbols("H_0", positive=True)
de_sitter = sp.simplify(orden0.subs(a, sp.exp(h0 * t)).doit() / sp.exp(2 * h0 * t))
comprobar("de Sitter", es_cero(de_sitter - 3 * h0**2), "R_ij = 3 H0^2 a^2 delta_ij = Lambda g_ij")

r = sp.sqrt(x**2 + y**2 + z**2)
GM = sp.symbols("GM", positive=True)
vacio = {Phi: GM / r, Psi: -GM / r, a: 1}
comprobar("Schwarzschild debil", all(es_cero(Rij(i, j).subs(vacio).doit()) for i, j in pares),
          "Phi = GM/r, Psi = -GM/r, a = 1: R_ij = 0 fuera de la masa")

print("\nTODO CORRECTO" if not fallos else f"\nFALLAN: {fallos}")
raise SystemExit(1 if fallos else 0)
