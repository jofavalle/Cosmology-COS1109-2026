"""Comprobacion numerica del oscilador acustico: pasos 29 a 43, ecuaciones (39) a (55).

1. Momentos de Legendre: las integrales en mu de los pasos 30 y 32 (monopolo, dipolo y el
   momento del termino de colisiones).
2. Integral radial del paso 31: la densidad de momento de los fotones es 4 rho_gamma por el
   promedio angular de p-gorro Theta.
3. Oscilador frente al sistema completo: se integran el monopolo (39), el dipolo (40) sin
   Theta_2 y la ecuacion de Euler (44) con |tau'| grande, y se compara Theta_0 con la
   solucion de (48). La diferencia debe ser O(k/|tau'|): al doblar |tau'| se divide por dos.
   Controles que deben fallar: el oscilador sin bariones en c_s y sin el amortiguamiento.
4. Envolvente WKB (51): la amplitud va como (1 + R)^(-1/4) cuando k c_s >> a'/a.
5. Cifras del paso 42 con los parametros de Planck 2018: R en la recombinacion, horizonte
   de sonido, distancia comovil y escala acustica.

Uso, desde la raiz del repositorio:
    .venv/bin/python apuntes/boltzmann-fotones/comprobar_oscilador.py
"""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import eval_legendre

fallos = []


def comprobar(nombre, ok, detalle):
    print(f"[{'OK' if ok else 'FALLO'}] {nombre}: {detalle}")
    if not ok:
        fallos.append(nombre)


# 1. Momentos. Theta(mu) = sum_l (-i)^l (2l+1) Theta_l P_l(mu) con Theta_l de prueba
TL = [0.8 - 0.1j, 0.3 + 0.5j, -0.2 + 0.4j, 0.15 - 0.05j]


def theta_mu(mu):
    return sum((-1j) ** l * (2 * l + 1) * t * eval_legendre(l, mu) for l, t in enumerate(TL))


def prom(fun):
    """Integral de -1 a 1 de fun(mu) dmu / 2, compleja."""
    re = quad(lambda m: np.real(fun(m)), -1, 1)[0]
    im = quad(lambda m: np.imag(fun(m)), -1, 1)[0]
    return (re + 1j * im) / 2


for l, t in enumerate(TL):
    comprobar(f"Theta_{l} recuperado", abs(prom(lambda m: eval_legendre(l, m) * theta_mu(m))
                                           / (-1j) ** l - t) < 1e-12, "definicion del paso 27")
m1 = prom(lambda m: m * theta_mu(m))
comprobar("<mu Theta> = -i Theta_1", abs(m1 - (-1j) * TL[1]) < 1e-12, f"{m1:.6f}")
m2 = prom(lambda m: m ** 2 * theta_mu(m))
comprobar("<mu^2 Theta> = Theta_0/3 - 2 Theta_2/3",
          abs(m2 - (TL[0] / 3 - 2 * TL[2] / 3)) < 1e-12, f"{m2:.6f}")
vb = 0.37 - 0.21j
col = prom(lambda m: m * (TL[0] - theta_mu(m) + m * vb))
comprobar("<mu [Theta_0 - Theta + mu v_b]> = i Theta_1 + v_b/3",
          abs(col - (1j * TL[1] + vb / 3)) < 1e-12, f"{col:.6f}")

# 2. Integral radial: int p^4 df0/dp dp = -4 int p^3 f0 dp (en unidades de T)
# escrito con exp(-y) para no desbordar; mas alla de y = 100 el integrando es < 1e-35
f0 = lambda y: np.exp(-y) / -np.expm1(-y)
df0 = lambda y: -np.exp(-y) / np.expm1(-y) ** 2
i4 = quad(lambda y: y ** 4 * df0(y), 0, 100)[0]
i3 = quad(lambda y: y ** 3 * f0(y), 0, 100)[0]
comprobar("int p^4 df0/dp = -4 int p^3 f0", abs(i4 / i3 + 4) < 1e-10, f"cociente {i4 / i3:.10f}")

# 3. Sistema completo frente al oscilador
k = 30.0
a = lambda e: e + 0.4 * e ** 2                 # cualquier a(eta) creciente sirve
da = lambda e: 1 + 0.8 * e
R0 = 0.8
R = lambda e: R0 * a(e)                        # R proporcional a a
dR = lambda e: R0 * da(e)
psi = lambda e: -0.5 * (1 + 0.3 * np.sin(2 * e))
dphi = lambda e: -0.15 * 2 * np.cos(2 * e)     # phi = -psi
ddphi = lambda e: 0.15 * 4 * np.sin(2 * e)
E0, E1 = 0.5, 2.0
th0_ini = -psi(E0) / 2


def completo(e, y, T):
    th0, th1, v = y
    dtau = -T
    d0 = -k * th1 - dphi(e)
    d1 = k * th0 / 3 + k * psi(e) / 3 + dtau * (th1 - 1j * v / 3)
    dv = -da(e) / a(e) * v - 1j * k * psi(e) + dtau / R(e) * (v + 3j * th1)
    return [d0, d1, dv]


def oscilador(e, y, cs2=None, amort=True):
    th0, dth0 = y
    c2 = 1 / (3 * (1 + R(e))) if cs2 is None else cs2
    g = dR(e) / (1 + R(e)) if amort else 0.0
    F = -k ** 2 * psi(e) / 3 - g * dphi(e) - ddphi(e)
    return [dth0, F - g * dth0 - k ** 2 * c2 * th0]


malla = np.linspace(E0, E1, 400)
th1_ini = 0.0j
y_osc = solve_ivp(oscilador, (E0, E1), [th0_ini + 0j, -dphi(E0) - k * th1_ini + 0j],
                  t_eval=malla, rtol=1e-10, atol=1e-12).y[0]
errores = {}
for T in (4e3, 8e3):
    s = solve_ivp(completo, (E0, E1), [th0_ini + 0j, th1_ini, -3j * th1_ini], args=(T,),
                  t_eval=malla, method="BDF", rtol=1e-10, atol=1e-12)
    errores[T] = np.max(np.abs(s.y[0] - y_osc))
amp = np.max(np.abs(y_osc))
comprobar("oscilador (48) frente al sistema completo", errores[8e3] < 0.01 * amp,
          f"error maximo {errores[8e3]:.2e} con amplitud {amp:.2f}")
comprobar("el error es O(1/|tau'|)", 1.6 < errores[4e3] / errores[8e3] < 2.4,
          f"al doblar |tau'| el error se divide por {errores[4e3] / errores[8e3]:.2f}")
for nombre, kw in (("c_s^2 = 1/3, sin bariones", {"cs2": 1 / 3}),
                   ("sin el amortiguamiento R'/(1+R)", {"amort": False})):
    y_mal = solve_ivp(lambda e, y: oscilador(e, y, **kw), (E0, E1),
                      [th0_ini + 0j, -dphi(E0) + 0j],
                      t_eval=malla, rtol=1e-10, atol=1e-12).y[0]
    err = np.max(np.abs(y_mal - y_osc))
    comprobar(f"control que debe fallar: {nombre}", err > 20 * errores[8e3],
              f"error {err:.2e}, {err / errores[8e3]:.0f} veces el del oscilador correcto")

# 4. Envolvente WKB, sin potenciales y con R que crece un factor 60
kw = 400.0
Rw = lambda e: 0.05 * e ** 2
dRw = lambda e: 0.1 * e


def libre(e, y):
    return [y[1], -dRw(e) / (1 + Rw(e)) * y[1] - kw ** 2 / (3 * (1 + Rw(e))) * y[0]]


ew = np.linspace(1, 8, 4000)
sw = solve_ivp(libre, (1, 8), [1.0, 0.0], t_eval=ew, rtol=1e-11, atol=1e-13)
omega = kw / np.sqrt(3 * (1 + Rw(ew)))
env = np.sqrt(sw.y[0] ** 2 + (sw.y[1] / omega) ** 2)
pred = (1 + Rw(ew)) ** -0.25 / (1 + Rw(1)) ** -0.25
comprobar("envolvente WKB (1 + R)^(-1/4)", np.max(np.abs(env / pred - 1)) < 5e-3,
          f"desviacion maxima {np.max(np.abs(env / pred - 1)):.1e}; la envolvente cae a "
          f"{env[-1]:.3f}, (1+R)^(-1/4) predice {pred[-1]:.3f}")
dev_cte = np.max(np.abs(env - 1))
comprobar("control que debe fallar: amplitud constante",
          dev_cte > 50 * np.max(np.abs(env / pred - 1)), f"desviacion maxima {dev_cte:.2f}")

# 5. Cifras con Planck 2018 (TT,TE,EE+lowE+lensing)
c = 299792.458                                  # km/s
h, obh2, och2 = 0.6736, 0.02237, 0.1200
T0 = 2.7255
ogh2 = 2.4728e-5 * (T0 / 2.7255) ** 4           # fotones
orh2 = ogh2 * (1 + 3.046 * 7 / 8 * (4 / 11) ** (4 / 3))
om, orad = (obh2 + och2) / h ** 2, orh2 / h ** 2
ol = 1 - om - orad
zs = 1089.92
H = lambda a_: 100 * h * np.sqrt(orad / a_ ** 4 + om / a_ ** 3 + ol)
Rz = lambda a_: 3 * obh2 / (4 * ogh2) * a_
Rs = Rz(1 / (1 + zs))
rs = quad(lambda a_: c / np.sqrt(3 * (1 + Rz(a_))) / (a_ ** 2 * H(a_)), 1e-12,
          1 / (1 + zs), limit=200)[0]
DM = quad(lambda z: c / H(1 / (1 + z)), 0, zs, limit=200)[0]
lA = np.pi * DM / rs
print(f"     R(z*) = {Rs:.3f}; r_s(z*) = {rs:.1f} Mpc; D_M(z*) = {DM / 1000:.2f} Gpc; "
      f"100 theta* = {100 * rs / DM:.4f}; l_A = pi D_M / r_s = {lA:.1f}")
comprobar("horizonte de sonido frente a Planck (144.43 Mpc)", abs(rs / 144.43 - 1) < 0.01,
          f"{rs:.2f} Mpc")
comprobar("100 theta* frente a Planck (1.04109)", abs(100 * rs / DM / 1.04109 - 1) < 0.01,
          f"{100 * rs / DM:.5f}")
print(f"     picos impar/par con Theta_0(0) = -psi/2: |1/2 + 2R| / |1/2| = {(0.5 + 2 * Rs) / 0.5:.2f}")

print("\nTODO CORRECTO" if not fallos else f"\nFALLAN: {fallos}")
raise SystemExit(1 if fallos else 0)
