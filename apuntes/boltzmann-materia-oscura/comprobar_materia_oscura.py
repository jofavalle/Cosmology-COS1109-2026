"""Comprobacion numerica de la materia oscura fria: pasos 44 a 52, ecuaciones (56) a (67).

1. Integral por partes (59): int d3p p df/dp = -3 n, para una distribucion de
   Maxwell-Boltzmann.
2. El cuarto termino del momento cero (paso 45, iv) es cero para una f isotropa, y deja
   de serlo, a primer orden en la deriva, para una f con deriva: por eso solo se anula a
   primer orden.
3. Los terminos del primer momento (paso 48): el de la expansion da 4 n v^j para una f con
   deriva pequena, y el del potencial da -n delta^ij (63).
4. Orden cero (61): rho_cdm a^3 es constante en el fondo de CLASS.
5. El sistema (66)-(67), con la velocidad real V = i v del ejercicio 2 de la practica 1,
   integrado con los potenciales de CLASS frente a su delta_cdm, en toda la evolucion y no
   solo hoy: el termino de phi' solo suma a delta un desplazamiento de orden 1, invisible
   frente a un delta_c de 10^4 al final. Controles que deben fallar: el signo de 3 phi'
   cambiado y el sistema sin la friccion de Hubble.

Unidades de la parte 1 a la 3: m = 1 y temperatura T = 1e-4, una materia oscura fria.

Uso, desde la raiz del repositorio:
    .venv/bin/python apuntes/boltzmann-materia-oscura/comprobar_materia_oscura.py
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator

fallos = []


def comprobar(nombre, ok, detalle):
    print(f"[{'OK' if ok else 'FALLO'}] {nombre}: {detalle}")
    if not ok:
        fallos.append(nombre)


# Malla en p (trapecios finos) y en mu = cos(theta) (Gauss-Legendre); la deriva va en z,
# asi que el azimut se integra a mano: un factor 2 pi, o pi para (p^x)^2.
M_, T_ = 1.0, 1e-4
P = np.linspace(0.0, 12 * np.sqrt(M_ * T_), 6001)
MU, PESOS_MU = np.polynomial.legendre.leggauss(96)
p, mu = np.meshgrid(P, MU, indexing="ij")
E = np.sqrt(p**2 + M_**2)


def integral(g):
    """int d3p g(p, mu), sin el (2 pi)^-3, que se cancela en todos los cocientes."""
    return 2 * np.pi * np.trapezoid(P**2 * (g @ PESOS_MU), P)


def distribucion(u):
    """Maxwell-Boltzmann con deriva u en z, y su derivada en p a direccion fija."""
    f = np.exp(-(p**2 - 2 * M_ * u * p * mu + (M_ * u)**2) / (2 * M_ * T_))
    return f, -(p - M_ * u * mu) / (M_ * T_) * f


print("--- 1. Integral por partes (59)")
f0, df0 = distribucion(0.0)
n0 = integral(f0)
r = integral(p * df0) / n0
comprobar("int d3p p df/dp = -3 n", abs(r + 3) < 1e-8, f"{r:.10f} n")

print("--- 2. El cuarto termino del momento cero")
cuarto0 = integral(E * mu * df0) / integral(E * np.abs(df0))
comprobar("con f isotropa, int d3p E p^z df/dp = 0", abs(cuarto0) < 1e-12, f"{cuarto0:.1e}")
cocientes = []
for u in (1e-4, 2e-4):
    f, df = distribucion(u)
    cocientes.append(integral(E * mu * df) / integral(E * np.abs(df)))
comprobar("con deriva u ya no es cero, y es de primer orden en u",
          abs(cocientes[1] / cocientes[0] - 2) < 1e-3,
          f"{cocientes[0]:.2e} con u = 1e-4, {cocientes[1]:.2e} con 2e-4: cociente "
          f"{cocientes[1] / cocientes[0]:.4f}")

print("--- 3. Primer momento (paso 48)")
u = 1e-3
f, df = distribucion(u)
nv = integral(p * mu / E * f)
termino_H = -integral(p * mu / E * p * df)
r = termino_H / nv
comprobar("termino de la expansion = 4 n v^j", abs(r - 4) < 1e-3,
          f"{r:.6f} n v^j; la diferencia con 4 es O(T/m) = {T_ / M_:.0e}")
zz = integral(mu**2 * p * df0) / n0
xx = 0.5 * integral((1 - mu**2) * p * df0) / n0          # promedio de cos^2 en el azimut
comprobar("(63), componente zz: int d3p p^z p^z p df/dp = -n", abs(zz + 1) < 1e-8, f"{zz:.10f} n")
comprobar("(63), componente xx", abs(xx + 1) < 1e-8, f"{xx:.10f} n")

print("--- 4 y 5. Con CLASS")
from classy import Class  # noqa: E402

M = Class()
M.set({'h': 0.6736, 'omega_b': 0.02237, 'omega_cdm': 0.1200,
       'A_s': 2.1e-9, 'n_s': 0.9649, 'tau_reio': 0.0544})
M.set({'output': 'mPk', 'P_k_max_1/Mpc': 1.0, 'gauge': 'newtonian',
       'k_output_values': '0.001, 0.05, 0.2',
       'radiation_streaming_approximation': 3, 'ur_fluid_approximation': 3})
M.compute()
bg = M.get_background()
z = np.asarray(bg['z'], float)
a_bg = 1 / (1 + z)
ra3 = np.asarray(bg['(.)rho_cdm'], float) * a_bg**3
variacion = np.max(np.abs(ra3 / ra3[-1] - 1))
comprobar("(61): rho_cdm a^3 constante en todo el fondo", variacion < 1e-8,
          f"variacion maxima {variacion:.1e} entre z = {z.max():.0e} y 0")

orden = np.argsort(np.asarray(bg['conf. time [Mpc]'], float))
ln_eta = np.log(np.asarray(bg['conf. time [Mpc]'], float)[orden])
ln_aH = np.log((a_bg * np.asarray(bg['H [1/Mpc]'], float))[orden])
calH = lambda eta: np.exp(np.interp(np.log(eta), ln_eta, ln_aH))      # a'/a = a H


def integrar(k, eta, Phi, Psi, y0, signo=1, friccion=1):
    """(66)-(67) con V = i v real: delta' = -k V - 3 phi', V' = -(a'/a) V + k psi."""
    dPhi = Phi.derivative()
    rhs = lambda e, y: [-k * y[1] - signo * 3 * dPhi(e), -friccion * calH(e) * y[1] + k * Psi(e)]
    return solve_ivp(rhs, (eta[0], eta[-1]), y0, t_eval=eta, method='LSODA',
                     rtol=1e-8, atol=1e-12).y[0]


for k, pt in zip((0.001, 0.05, 0.2), M.get_perturbations()['scalar']):
    eta, i = np.unique(np.asarray(pt['tau [Mpc]'], float), return_index=True)
    # Traduccion de CLASS (Ma y Bertschinger) a la serie: phi = -phi_CLASS, psi = psi_CLASS
    phi, psi = -np.asarray(pt['phi'], float)[i], np.asarray(pt['psi'], float)[i]
    delta = np.asarray(pt['delta_cdm'], float)[i]
    y0 = [delta[0], np.asarray(pt['theta_cdm'], float)[i][0] / k]
    # Interpolacion LOCAL. Donde CLASS cambia de aproximacion reinicia la integracion y deja
    # racimos de puntos a millonesimas de Mpc, con saltos minimos entre ellos; un spline
    # cubico, que es global, los convierte en una oscilacion que se propaga a los intervalos
    # vecinos con un factor 2 + sqrt(3) por intervalo. PCHIP no oscila.
    error = lambda d: np.max(np.abs(d / delta - 1))
    bueno = error(integrar(k, eta, PchipInterpolator(eta, phi), PchipInterpolator(eta, psi), y0))
    comprobar(f"(66)-(67) frente a CLASS, k = {k}", bueno < 1e-5,
              f"error relativo maximo en toda la evolucion {bueno:.1e}")
    for nombre, kw in (("signo de 3 phi' cambiado", {"signo": -1}),
                       ("sin la friccion de Hubble", {"friccion": 0})):
        malo = error(integrar(k, eta, PchipInterpolator(eta, phi), PchipInterpolator(eta, psi),
                              y0, **kw))
        comprobar(f"control que debe fallar, {nombre}, k = {k}", malo > 1e3 * bueno,
                  f"error maximo {malo:.1e}, {malo / bueno:.0e} veces el del sistema bueno")
    racimos = np.unique(np.round(eta[:-1][np.diff(eta) < 1e-3], 1))
    cubico = error(integrar(k, eta, CubicSpline(eta, phi), CubicSpline(eta, psi), y0))
    print(f"     (con el spline cubico de la practica 1 el error maximo es {cubico:.1e}, por los"
          f" racimos de puntos en eta = {racimos} Mpc)")

print("\nTODO CORRECTO" if not fallos else f"\nFALLAN: {fallos}")
raise SystemExit(1 if fallos else 0)
