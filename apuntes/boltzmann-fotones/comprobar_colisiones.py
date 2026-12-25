"""Comprobacion numerica del desarrollo con colisiones de Compton, pasos 11 a 28.

A. (28) contra un calculo independiente: C[f] exacto por transformacion de Lorentz al
   reposo de los electrones, donde la dispersion de Thomson isotropa es elastica.
B. Paso 19: la integracion por partes con una delta gaussiana de anchura w -> 0.
C. Aritmetica de los prefactores (pasos 14 y 17).
D. Momentos (21) de la Maxwell-Boltzmann con velocidad global.
E. Paso 15: la diferencia de energias.
F. (35)-(36) contra la integracion numerica de la EDO (32).
G. Identidad de Rayleigh del paso 27.
H. Normalizacion (34) de la funcion de visibilidad.
I. Paso 28: el termino Doppler con una visibilidad gaussiana estrecha.

Uso, desde la raiz del repositorio:
    .venv/bin/python apuntes/boltzmann-fotones/comprobar_colisiones.py
"""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import eval_legendre, spherical_jn


fallos = []


def comprobar(nombre, ok, detalle=""):
    print(f"[{'OK' if ok else 'FALLA'}] {nombre}" + (f": {detalle}" if detalle else ""))
    if not ok:
        fallos.append(nombre)


def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


# Cuadratura en la esfera: Gauss-Legendre en cos(theta) y uniforme en phi
xg, wg = np.polynomial.legendre.leggauss(48)
phis = np.linspace(0, 2 * np.pi, 96, endpoint=False)
MU, PHI = np.meshgrid(xg, phis, indexing="ij")
S = np.sqrt(1 - MU**2)
DIRS = np.stack([S * np.cos(PHI), S * np.sin(PHI), MU], axis=-1).reshape(-1, 3)
W = (wg[:, None] * np.full_like(PHI, 2 * np.pi / 96)).reshape(-1)   # suma 4 pi

n1, n2 = unit([1, 2, 0.5]), unit([-0.3, 0.4, 1])
Theta = lambda ph: 0.3 + 0.8 * (ph @ n1) + 0.5 * (ph @ n2) ** 2
Theta0 = 0.3 + 0.5 / 3                     # <n.p> = 0 y <(n.p)^2> = 1/3
f0p = lambda p: -np.exp(p) / np.expm1(p) ** 2  # df0/dp con T = 1


def f_lab(E, dirs, eps):
    return 1 / np.expm1(E / (1 + eps * Theta(dirs)))


def C_exacta(p, ph, v, eps):
    """n_e sigma_T = 1. Reposo del electron: dispersion elastica e isotropa."""
    vm = np.linalg.norm(v)
    vh, g = v / vm, 1 / np.sqrt(1 - vm**2)
    pr = g * p * (1 - ph @ v)                       # energia del foton en el reposo
    E = g * pr * (1 + DIRS @ v)                      # fotones del reposo, vistos en el lab
    P = pr * (DIRS + (g - 1) * (DIRS @ vh)[:, None] * vh + g * v)
    media = (W * f_lab(E, P / E[:, None], eps)).sum() / (4 * np.pi)
    aqui = f_lab(p, ph[None, :], eps)[0]
    Cr = (1 / g) * (media - aqui)                    # n_reposo = n_e / gamma
    return (pr / p) * Cr                             # p * C es invariante


p, ph, vh = 1.7, unit([0.2, -0.5, 0.8]), unit([0.6, 0.3, -0.4])
print("A) (28) contra C[f] exacto por Lorentz, con Theta y v_b de orden lam")
print(f"{'lam':>8} {'(28): R/lam^2':>16} {'Doppler con signo cambiado: R/lam':>36}")
filas = []
for lam in (1e-2, 1e-3, 1e-4):
    v, eps = lam * vh, lam
    exacta = C_exacta(p, ph, v, eps)
    buena = -p * f0p(p) * (eps * (Theta0 - Theta(ph)) + ph @ v)
    mala = -p * f0p(p) * (eps * (Theta0 - Theta(ph)) - ph @ v)
    filas.append(((exacta - buena) / lam**2, (exacta - mala) / lam))
    print(f"{lam:8.0e} {filas[-1][0]:16.6f} {filas[-1][1]:36.6f}")
bien, mal = (np.array(c) for c in zip(*filas))
comprobar("la diferencia con (28) es de orden lam^2", np.ptp(bien) < 0.1 * abs(bien[-1]),
          f"R/lam^2 varia un {np.ptp(bien) / abs(bien[-1]):.1%} en dos decadas de lam")
comprobar("control que debe fallar: con el signo cambiado es de orden lam",
          np.min(np.abs(mal)) > 0.1, f"|R|/lam >= {np.min(np.abs(mal)):.2f}")

print("\nB) Paso 19: termino Doppler con delta gaussiana de anchura w")
v = 0.01 * vh
esperado = -p * f0p(p) * (ph @ v)
f0 = lambda x: 1 / np.expm1(x)
difs = []
for w in (0.05, 0.02, 0.005):
    pp = np.linspace(p - 12 * w, p + 12 * w, 4001)
    ddelta = -(pp - p) / w**2 * np.exp(-(pp - p) ** 2 / (2 * w**2)) / (np.sqrt(2 * np.pi) * w)
    # (1/4pi p) int dOmega' int dp' p' (p ph - p' ph').v ddelta [f0(p') - f0(p)]
    angular = 4 * np.pi * p * (ph @ v) - pp * ((W[:, None] * DIRS).sum(0) @ v)
    integrando = pp * angular * ddelta * (f0(pp) - f0(p))
    C1 = np.trapezoid(integrando, pp) / (4 * np.pi * p)
    difs.append(abs(C1 / esperado - 1))
    print(f"w={w:5.3f}: C1 = {C1:.8f}   esperado = {esperado:.8f}   dif. rel. {difs[-1]:.1e}")
comprobar("converge al reducir w", difs[0] > difs[1] > difs[2] and difs[2] < 1e-5,
          f"dif. rel. {difs[-1]:.1e} con w = 0.005")

print("\nC) Prefactores")
for nombre, x, y in (
        ("(1/2)*2pi*(1/4)*(1/2) = pi/8", 0.5 * 2 * np.pi * 0.25 * 0.5, np.pi / 8),
        ("(pi/8)*16pi/(2pi)^3 = 1/(4pi)", np.pi / 8 * 16 * np.pi / (2 * np.pi) ** 3,
         1 / (4 * np.pi)),
        ("|M|^2/(64 pi^2) = 1/(4pi), con |M|^2 = 16 pi", 16 * np.pi / (64 * np.pi**2),
         1 / (4 * np.pi))):
    comprobar(nombre, abs(x - y) < 1e-14, f"{x:.10f}")

print("\nD) Momentos (21) de f_e, por Gauss-Hermite en 3D")
m, Te, ne, vb = 1.0, 0.3, 1.0, np.array([0.1, -0.2, 0.05])
xh, wh = np.polynomial.hermite.hermgauss(20)
X = np.stack(np.meshgrid(xh, xh, xh, indexing="ij"), -1).reshape(-1, 3)
WH = np.prod(np.stack(np.meshgrid(wh, wh, wh, indexing="ij"), -1).reshape(-1, 3), axis=1)
q = m * vb + np.sqrt(2 * m * Te) * X        # e^{-(q - m v)^2/(2 m T)} = e^{-x^2}
jac = (2 * m * Te) ** 1.5
pref = ne * (2 * np.pi / (m * Te)) ** 1.5 / (2 * np.pi) ** 3
m0, m1 = pref * jac * WH.sum(), pref * jac * (WH[:, None] * q).sum(0)
comprobar("int f_e = n_e", abs(m0 - ne) < 1e-10, f"{m0:.12f}")
comprobar("int q f_e = n_e m_e v_b", np.max(np.abs(m1 - ne * m * vb)) < 1e-10, f"{m1}")

print("\nE) Paso 15: E(|q + d|) - E(q) = d.q/m + d^2/(2m)")
rng = np.random.default_rng(3)
qv, dv = rng.normal(size=3), rng.normal(size=3)
Ee = lambda k: m + k @ k / (2 * m)
dif = abs(Ee(qv + dv) - Ee(qv) - (dv @ qv / m + dv @ dv / (2 * m)))
comprobar("diferencia de energias", dif < 1e-12, f"{dif:.1e}")

print("\nF) (35)-(36) contra la EDO (32), con tau(eta0) = tau'(eta0) = 0 para que el borde se anule")
k, mu, eta0, A = 3.0, 0.4, 10.0, 50.0
tau = lambda e: A * (1 - e / eta0) ** 3
dtau = lambda e: -3 * A * (1 - e / eta0) ** 2 / eta0
ddtau = lambda e: 6 * A * (1 - e / eta0) / eta0**2
gv = lambda e: -dtau(e) * np.exp(-tau(e))
dgv = lambda e: (-ddtau(e) + dtau(e) ** 2) * np.exp(-tau(e))
psi = lambda e: 0.3 * np.cos(e) + 0.1
dpsi = lambda e: -0.3 * np.sin(e)
dphi = lambda e: -0.1 * np.cos(0.5 * e)
vbt = lambda e: 0.4 * np.sin(e)
dvbt = lambda e: 0.4 * np.cos(e)
Th0 = lambda e: 0.25 * np.exp(-e / 5)


def rhs(e, y):
    Q = -dphi(e) - 1j * k * mu * psi(e) - dtau(e) * (Th0(e) + mu * vbt(e))
    return -(1j * k * mu - dtau(e)) * y + Q


sol = solve_ivp(rhs, (0, eta0), [1.0 + 0j], method="DOP853", rtol=1e-12, atol=1e-14)
edo = sol.y[0, -1]


def linea_de_vision(signo_v=1):
    S = lambda e: (gv(e) * (Th0(e) + psi(e))
                   + signo_v * (1j / k) * (dgv(e) * vbt(e) + gv(e) * dvbt(e))
                   + np.exp(-tau(e)) * (dpsi(e) - dphi(e)))
    fz = lambda e: S(e) * np.exp(1j * k * mu * (e - eta0))
    re = quad(lambda e: fz(e).real, 0, eta0, limit=400, epsabs=1e-13)[0]
    im = quad(lambda e: fz(e).imag, 0, eta0, limit=400, epsabs=1e-13)[0]
    return re + 1j * im - psi(eta0)


print(f"EDO: {edo:.10f}")
lv, ctrl = linea_de_vision(), abs(edo - linea_de_vision(-1))
print(f"(35): {lv:.10f}")
comprobar("(35)-(36) reproduce la EDO", abs(edo - lv) < 1e-10, f"|dif| = {abs(edo - lv):.1e}")
comprobar("control que debe fallar: signo del termino de v_b cambiado", ctrl > 1e-2,
          f"|dif| = {ctrl:.1e}")

print("\nG) Rayleigh: int dmu/2 P_l(mu) e^{-i x mu} = (-i)^l j_l(x)")
peor = 0.0
for ell in range(7):
    for x in (0.5, 3.7, 12.0):
        re = quad(lambda u: 0.5 * eval_legendre(ell, u) * np.cos(x * u), -1, 1, epsabs=1e-14)[0]
        im = quad(lambda u: -0.5 * eval_legendre(ell, u) * np.sin(x * u), -1, 1, epsabs=1e-14)[0]
        peor = max(peor, abs(re + 1j * im - (-1j) ** ell * spherical_jn(ell, x)))
comprobar("l = 0 a 6 y tres valores de x", peor < 1e-12, f"maxima diferencia {peor:.1e}")

print("\nH) (34): int g deta = 1 - e^{-tau(eta_ini)}")
ig = quad(gv, 0, eta0, epsabs=1e-14)[0]
comprobar("int g = 1 - e^-A", abs(ig - (1 - np.exp(-A))) < 1e-10, f"{ig:.15f}")

print("\nI) Paso 28: (i/k) int e^{ikmu(eta-eta0)} d(g v_b)/deta con g gaussiana estrecha en eta*")
est = 6.0
difs = []
objetivo = mu * vbt(est) * np.exp(1j * k * mu * (est - eta0))
for w in (0.1, 0.03, 0.01):
    gn = lambda e: np.exp(-(e - est) ** 2 / (2 * w**2)) / (np.sqrt(2 * np.pi) * w)
    dgn = lambda e: -(e - est) / w**2 * gn(e)
    fz = lambda e: (1j / k) * np.exp(1j * k * mu * (e - eta0)) * (dgn(e) * vbt(e) + gn(e) * dvbt(e))
    lim = (est - 12 * w, est + 12 * w)
    val = quad(lambda e: fz(e).real, *lim, epsabs=1e-13)[0] + 1j * quad(lambda e: fz(e).imag, *lim, epsabs=1e-13)[0]
    difs.append(abs(val - objetivo))
    print(f"w={w:4.2f}: |dif| con mu v_b(eta*) e^(...) = {difs[-1]:.1e}")
comprobar("tiende a mu v_b(eta*) e^(...) al reducir w",
          difs[0] > difs[1] > difs[2] and difs[2] < 1e-4, f"{difs[-1]:.1e} con w = 0.01")

print("\nTODO CORRECTO" if not fallos else f"\nFALLAN: {fallos}")
raise SystemExit(1 if fallos else 0)
