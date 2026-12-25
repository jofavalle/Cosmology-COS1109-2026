"""Comprobacion numerica del desarrollo a primer orden de la ecuacion de Boltzmann.

1. Se aplica el operador completo (sin linealizar) a f = 1/(exp[p/(T(1+eps Theta))] - 1)
   con derivadas por diferencias centradas, imponiendo que Theta cumpla la ecuacion
   derivada. Si la derivacion es correcta, el residuo es O(eps^2): residuo/eps^2 constante.
   Controles que deben fallar: la forma sin corregir, p(1+Theta)/T, y T no proporcional a 1/a.
2. Se comprueba que la solucion con factor integrante cumple la EDO en Fourier.

Uso, desde la raiz del repositorio:
    .venv/bin/python apuntes/boltzmann-fotones/comprobar_solucion.py
"""
import numpy as np
from scipy.integrate import quad

fallos = []


def comprobar(nombre, ok, detalle=""):
    print(f"[{'OK' if ok else 'FALLA'}] {nombre}" + (f": {detalle}" if detalle else ""))
    if not ok:
        fallos.append(nombre)


h = 1e-5
mu, p, t0, x0 = 0.6, 1.3, 1.7, 0.4


def d(fun, i, *args):
    """Derivada centrada respecto del argumento i."""
    a1, a2 = list(args), list(args)
    a1[i] += h
    a2[i] -= h
    return (fun(*a1) - fun(*a2)) / (2 * h)


def a(t):
    return t ** (2 / 3)


def H(t):
    return d(lambda s: np.log(a(s)), 0, t)


def Theta(t, x):
    return np.sin(2 * x + t) + 0.5 * np.cos(x) * t


def psi(t, x):
    return 0.7 * np.cos(3 * x) / t


def phidot(t, x):
    # La ecuacion derivada, despejada: define la phi' compatible con Theta y psi
    return -d(Theta, 0, t, x) - mu / a(t) * (d(Theta, 1, t, x) + d(psi, 1, t, x))


def residuo(eps, forma="corregida", exp_T=-1.0):
    T = lambda t: a(t) ** exp_T
    if forma == "corregida":
        f = lambda t, x, q: 1 / np.expm1(q / (T(t) * (1 + eps * Theta(t, x))))
    else:
        f = lambda t, x, q: 1 / np.expm1(q * (1 + eps * Theta(t, x)) / T(t))
    return (d(f, 0, t0, x0, p) + mu / a(t0) * d(f, 1, t0, x0, p)
            - p * (H(t0) + eps * phidot(t0, x0) + mu / a(t0) * eps * d(psi, 1, t0, x0))
            * d(f, 2, t0, x0, p))


print("1) Operador de Boltzmann completo aplicado a la f perturbada")
print(f"{'eps':>8} {'corregida: R/eps^2':>20} {'sin corregir: R/eps':>20} {'T~a^-0.9: R':>14}")
filas = []
for eps in (1e-1, 1e-2, 1e-3):
    filas.append((residuo(eps) / eps**2, residuo(eps, "sin corregir") / eps,
                  residuo(eps, exp_T=-0.9)))
    print(f"{eps:8.0e} {filas[-1][0]:20.6f} {filas[-1][1]:20.6f} {filas[-1][2]:14.6f}")
bien, mal, frio = (np.array(c) for c in zip(*filas))
comprobar("el residuo de la f corregida es de orden eps^2", np.ptp(bien) < 0.1 * abs(bien[-1]),
          f"R/eps^2 varia un {np.ptp(bien) / abs(bien[-1]):.1%} en dos decadas de eps")
comprobar("control que debe fallar: sin corregir, el residuo es de orden eps",
          np.min(np.abs(mal)) > 0.1, f"R/eps >= {np.min(np.abs(mal)):.2f}")
comprobar("control que debe fallar: con T ~ a^-0.9 el residuo no se anula",
          abs(frio[-1]) > 100 * abs(residuo(1e-3)), f"R = {frio[-1]:.3f} con eps = 1e-3")

print("\n2) Solucion con factor integrante: S' + i k mu S - G = 0")
kmu, eta_i, S0 = 2.3, 0.5, 0.4
G = lambda e: np.cos(e) + e**2          # hace de psi' - phi'


def S(eta, signo=-1):
    integrando = lambda e: G(e) * np.exp(signo * 1j * kmu * (eta - e))
    re = quad(lambda e: integrando(e).real, eta_i, eta, epsabs=1e-13)[0]
    im = quad(lambda e: integrando(e).imag, eta_i, eta, epsabs=1e-13)[0]
    return S0 * np.exp(signo * 1j * kmu * (eta - eta_i)) + re + 1j * im


for eta in (0.9, 2.0, 3.5):
    ok = (S(eta + h) - S(eta - h)) / (2 * h) + 1j * kmu * S(eta) - G(eta)
    mal = (S(eta + h, +1) - S(eta - h, +1)) / (2 * h) + 1j * kmu * S(eta, +1) - G(eta)
    comprobar(f"eta = {eta}", abs(ok) < 1e-6 and abs(mal) > 1,
              f"|residuo| = {abs(ok):.1e}; control, signo cambiado: {abs(mal):.1e}")

print("\n3) Identidades intermedias (diferencia relativa; debe ser ~0)")
T0 = lambda t: 1 / a(t)
f0 = lambda t, q: 1 / np.expm1(q / T0(t))
f0p = lambda t, q: d(f0, 1, t, q)


def rel(x, y):
    return abs(x - y) / max(abs(x), abs(y))


y_ = p / T0(t0)
dif = rel(f0p(t0, p), -np.exp(y_) / np.expm1(y_)**2 / T0(t0))
comprobar("(3) df0/dp explicita", dif < 1e-8, f"{dif:.1e}")
lhs = d(f0p, 0, t0, p)
rhs = H(t0) * d(lambda t, q: q * f0p(t, q), 1, t0, p)
comprobar("(9) d/dt(df0/dp) = H d/dp(p df0/dp)", rel(lhs, rhs) < 1e-5, f"{rel(lhs, rhs):.1e}")

error = []
for th in (1e-1, 1e-2, 1e-3):
    exacta = 1 / np.expm1(p / (T0(t0) * (1 + th)))
    lineal = f0(t0, p) - p * th * f0p(t0, p)
    error.append(abs(exacta - lineal) / th**2)
comprobar("(4) el error del desarrollo es de orden Theta^2", np.ptp(error) < 0.1 * error[-1],
          "error/Theta^2 = " + ", ".join(f"{e:.4f}" for e in error))

rng = np.random.default_rng(1)
kv, xv = rng.normal(size=3), rng.normal(size=3)
ph = rng.normal(size=3)
ph /= np.linalg.norm(ph)
kmod = np.linalg.norm(kv)
mu3 = kv @ ph / kmod
onda = lambda s: np.exp(1j * kv @ (xv + s * ph))      # e^{ik.x} a lo largo de p^
direccional = (onda(h) - onda(-h)) / (2 * h)
dif = abs(direccional - 1j * kmod * mu3 * onda(0))
comprobar("paso 8: p^i d_i e^(ik.x) = ik mu e^(ik.x)", dif < 1e-8, f"{dif:.1e}")

# (18) con funciones cualesquiera: d(Theta+psi)/deta - (psi'-phi') a lo largo de x = x0 + mu*eta
# debe coincidir con el lado izquierdo de (14) evaluado en el camino
Th = lambda e, x: np.sin(1.3 * x - e) * e
Ps = lambda e, x: np.cos(0.7 * x) * e**2
Ph = lambda e, x: np.sin(x) / (1 + e)
camino = lambda e: 0.3 + mu * e
e0 = 1.1
suma = lambda e: Th(e, camino(e)) + Ps(e, camino(e))
izq18 = d(suma, 0, e0) - (d(Ps, 0, e0, camino(e0)) - d(Ph, 0, e0, camino(e0)))
lado14 = (d(Th, 0, e0, camino(e0)) + mu * d(Th, 1, e0, camino(e0))
          + d(Ph, 0, e0, camino(e0)) + mu * d(Ps, 1, e0, camino(e0)))
comprobar("(18) equivale a (14) en el camino", rel(izq18, lado14) < 1e-8,
          f"{rel(izq18, lado14):.1e}")

print("\nTODO CORRECTO" if not fallos else f"\nFALLAN: {fallos}")
raise SystemExit(1 if fallos else 0)
