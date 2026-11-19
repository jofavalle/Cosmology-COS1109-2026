#!/usr/bin/env python3
"""Analisis de la campana de muones de la Tarea 3: Tacachico frente a Santa Tecla.

Lee los dos archivos crudos del detector MuNRa (el mismo aparato y el mismo montaje en los
dos sitios), los valida, calcula las tasas, el cociente entre sitios, la diferencia de
altitud a partir de la presion que mide el propio detector y la cota gamma_min, y escribe
las cifras y las figuras de la parte de resultados de la presentacion.

Criterios, todos declarados en la presentacion:
  - Tacachico: solo la ventana de referencia del informe del detector, horas 26 a 40 de la
    primera adquisicion, [93 600, 144 000) s. El resto del archivo tiene episodios de tasa
    anomala (informe del grupo sobre el fallo del detector).
  - Santa Tecla: el archivo entero, del primer al ultimo evento, [t_primero, t_ultimo).
  - Tasa viva: N / (T - suma de DeadTime), con sigma = sqrt(N) / T_vivo. DeadTime es el
    tiempo muerto acumulado desde el evento anterior (guia de uso de MuNRa).
  - Las filas traen la presion antes que la temperatura, al reves de lo que dice la
    cabecera; el orden se decide por el rango fisico de cada columna.
  - La marca Coincident no se usa: con un solo detector no certifica nada (informe, 7.1).
  - Altitud: el detector no la mide. La diferencia sale de la ecuacion hipsometrica con la
    presion media de cada sitio y una columna de aire de 25 +- 5 C (la temperatura de la
    columna 7 es la de dentro de la caja, no la del aire). La altitud absoluta sale de la
    misma ecuacion desde el nivel del mar (1013.25 hPa) y se coteja con la publicada de cada
    cabecera municipal; la atmosfera estandar (U.S. Standard Atmosphere 1976) queda como
    comprobacion. El sensor es el mismo en los dos sitios: su error absoluto (tipico +-1 hPa)
    se cancela en la diferencia, y el relativo (+-0.12 hPa) equivale a +-1 m (Bosch,
    BST-BMP280-DS001-26).

Escribe, con rutas relativas a este archivo:
  ../presentacion/cifras_datos.tex   una macro por cifra; ninguna se teclea en las laminas
  ../presentacion/figures/*.pdf      seis figuras de resultados
No hay nada estocastico: dos ejecuciones dan los mismos bytes.

Uso, desde la raiz del repositorio, con el entorno de la asignatura:
    .venv/bin/python tareas/tarea-3-muones-atmosfericos-icd-2026/analisis/analisis.py
Sale con 1 si alguna comprobacion falla o si un archivo de datos no es el original.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# Constantes, estilo y funciones del modelo: las mismas que la parte teorica.
from figuras_teoria import (  # noqa: E402  (figuras_teoria fija el backend Agg)
    ACCENT, AREA_CM2, C_LIGHT, CLASICO, DECK, E_MEAN, FIGSIZE, FIGURES, M_MU, PURPLE,
    RELATIVISTA, TAU_MU,
    _save, _style, _thousands, gamma_min, survival,
)
import matplotlib.pyplot as plt  # noqa: E402

HERE = Path(__file__).resolve().parent

ARCHIVOS = {
    "tacachico": ("tacachico",
                  "0e6d19ef771f526ea3496246dad9a70a8a8e8f7bafb217a77c8e89dfe9a67d3e"),
    "santatecla": ("santa-tecla.txt",
                   "f255bfeb496e12f30fb2f2cc7b93cb78909ec5e07dfa91c1eac7fc413e35019c"),
}
VENTANA_TAC = (93_600.0, 144_000.0)   # s, horas 26 a 40 de la adquisicion 1 (informe, 6.1)

G = 9.80665                 # m/s2, gravedad estandar
R_AIRE = 287.05             # J/(kg K), constante del aire seco
T_COLUMNA = 298.15          # K, 25 C: aire entre 300 y 900 m en El Salvador (supuesto)
T_COLUMNA_INC = 5.0         # K, intervalo declarado para ese supuesto
DP_TIEMPO = 200.0           # Pa, variacion sinoptica supuesta entre los dias de cada toma
P_ABS_INC = 100.0           # Pa, exactitud absoluta tipica del BMP280: no se cancela en la
                            # presion de un sitio ni en su altitud desde el nivel del mar
P_ESTANDAR = 101_325.0      # Pa, presion al nivel del mar de la atmosfera estandar
# Altitud publicada de cada cabecera municipal (Wikipedia en espanol, consultada el
# 2026-11-18): Santa Tecla 920 m; San Pablo Tacachico 306 m en la ficha y 305 m en el texto.
ALT_PUBLICADA = {"Tacachico": (305.0, 306.0), "Santa Tecla": (920.0, 920.0)}
FLUJO_PDG = 1.0             # muones por cm2 y minuto, detector horizontal (PDG 2020)
FLUJO_AXANI = 0.756         # cm-2 min-1, coincidencias medidas por Axani et al. (2025)
UMBRALES_ADC2 = (1000, 2000)  # cuentas: cortes de software que se citan en las laminas
PULSO_PEQUENO = 600.0       # cuentas de ADC2: por debajo, sobre todo ruido del SiPM



# ----------------------------------------------------------------------------------------
# Lectura y validacion
# ----------------------------------------------------------------------------------------

@dataclass
class Adquisicion:
    evento: np.ndarray
    t: np.ndarray            # s desde el cero del detector
    adc1: np.ndarray
    adc2: np.ndarray
    sipm: np.ndarray
    presion: np.ndarray      # Pa
    temp: np.ndarray         # C, dentro de la caja
    muerto: np.ndarray       # s, desde el evento anterior
    coinc: np.ndarray
    lineas: np.ndarray       # numero de linea en el archivo, desde 1

    def saltos(self) -> list[tuple[int, int]]:
        d = np.diff(self.evento)
        return [(int(self.evento[i]), int(self.evento[i + 1])) for i in np.where(d != 1)[0]]

    def seleccion(self, mascara: np.ndarray) -> "Adquisicion":
        return Adquisicion(*(getattr(self, k)[mascara] for k in self.__dataclass_fields__))


@dataclass
class Archivo:
    nombre: str
    sha256: str
    lineas: int
    comentarios: int
    rechazadas: list[tuple[int, str]] = field(default_factory=list)
    intercambiadas: bool = False
    adquisiciones: list[Adquisicion] = field(default_factory=list)
    crudas: dict[int, str] = field(default_factory=dict)


def _sha256(ruta: Path) -> str:
    h = hashlib.sha256()
    with ruta.open("rb") as f:
        for bloque in iter(lambda: f.read(1 << 20), b""):
            h.update(bloque)
    return h.hexdigest()


def leer(ruta: Path) -> Archivo:
    """Lee un archivo de MuNRa sin suponer que este entero.

    Acepta una fila si, quitando un comentario pegado al final ("COSMIC# Temperature..."),
    tiene 10 campos, los 9 primeros numericos y el ultimo empieza por COSMIC. Todo lo demas
    se rechaza y se cuenta: cabeceras truncadas, dos eventos fundidos en una linea, filas
    incompletas. Ningun campo se inventa.
    """
    filas, numeros, crudas, rechazadas, comentarios, total = [], [], {}, [], 0, 0
    with ruta.open(encoding="ascii", errors="replace") as f:
        for i, linea in enumerate(f, 1):
            total = i
            limpia = linea.strip()
            if not limpia:
                continue
            if limpia.startswith("#"):
                comentarios += 1
                continue
            if "#" in limpia:
                limpia = limpia[: limpia.index("#")]
            c = limpia.split()
            if len(c) == 10 and c[9].startswith("COSMIC"):
                try:
                    filas.append([float(x) for x in c[:9]])
                    numeros.append(i)
                    crudas[i] = linea.rstrip("\n")
                    continue
                except ValueError:
                    pass
            rechazadas.append((i, linea.strip()[:70]))
    a = np.array(filas, dtype=np.float64)
    lin = np.array(numeros, dtype=np.int64)
    # Orden de presion y temperatura por rango fisico de las medianas.
    m6, m7 = np.median(a[:, 5]), np.median(a[:, 6])
    intercambiadas = 50_000 < m6 < 110_000 and -20 < m7 < 60
    if not intercambiadas and not (-20 < m6 < 60 and 50_000 < m7 < 110_000):
        raise ValueError(f"{ruta.name}: no se reconoce presion ni temperatura")
    ip, it = (5, 6) if intercambiadas else (6, 5)
    # Una adquisicion nueva empieza cuando el contador de eventos vuelve atras.
    cortes = np.where(np.diff(a[:, 0]) < 0)[0] + 1
    adqs = []
    for idx in np.split(np.arange(len(a)), cortes):
        b = a[idx]
        adqs.append(Adquisicion(b[:, 0], b[:, 1] / 1e3, b[:, 2], b[:, 3], b[:, 4], b[:, ip],
                                b[:, it], b[:, 7] / 1e6, b[:, 8], lin[idx]))
    return Archivo(ruta.name, _sha256(ruta), total, comentarios, rechazadas, intercambiadas,
                   adqs, crudas)


# ----------------------------------------------------------------------------------------
# Magnitudes
# ----------------------------------------------------------------------------------------

@dataclass
class Sitio:
    nombre: str
    datos: Adquisicion
    t0: float
    t1: float

    @property
    def n(self) -> int:
        return len(self.datos.t)

    @property
    def duracion(self) -> float:
        return self.t1 - self.t0

    @property
    def muerto(self) -> float:
        return float(self.datos.muerto.sum())

    @property
    def vivo(self) -> float:
        return self.duracion - self.muerto

    @property
    def tasa_bruta(self) -> float:
        return self.n / self.duracion

    @property
    def tasa(self) -> float:
        return self.n / self.vivo

    @property
    def sigma(self) -> float:
        return np.sqrt(self.n) / self.vivo

    def por_minuto(self) -> np.ndarray:
        """Cuentas en minutos completos contados desde el inicio de la ventana."""
        k = np.floor((self.datos.t - self.t0) / 60.0).astype(np.int64)
        completos = int(np.floor(self.duracion / 60.0))
        return np.bincount(k[k < completos], minlength=completos)

    def tasa_umbral(self, umbral: float) -> tuple[float, float]:
        n = int((self.datos.adc2 >= umbral).sum())
        return n / self.vivo, np.sqrt(n) / self.vivo


def ventana(adq: Adquisicion, t0: float, t1: float) -> Adquisicion:
    return adq.seleccion((adq.t >= t0) & (adq.t < t1))


def dispersion(cuentas: np.ndarray) -> tuple[float, float]:
    """Indice de dispersion var/media y su desviacion en sigmas respecto de Poisson."""
    d = cuentas.var(ddof=1) / cuentas.mean()
    return float(d), float((d - 1.0) / np.sqrt(2.0 / (len(cuentas) - 1)))


def chi2_poisson(cuentas: np.ndarray) -> tuple[float, int, float, int]:
    """Bondad de ajuste del histograma de cuentas por minuto a una Poisson con su media.

    Agrupa los valores de k desde abajo hasta esperar al menos 5 minutos por grupo, y la cola
    alta en el ultimo. Grados de libertad: grupos menos 2 (la normalizacion y la media, que
    sale de los datos). Devuelve chi2, grados de libertad, valor p y numero de grupos. Un p
    alto no demuestra que sea Poisson: solo que esta prueba no encuentra desacuerdo.
    """
    from scipy import stats
    n, media = len(cuentas), float(cuentas.mean())
    k = np.arange(0, int(cuentas.max()) + 60)
    esperado = n * stats.poisson.pmf(k, media)
    observado = np.bincount(cuentas, minlength=len(k))[:len(k)]
    grupos, o_acum, e_acum = [], 0, 0.0
    for o, e in zip(observado, esperado):
        o_acum, e_acum = o_acum + int(o), e_acum + float(e)
        if e_acum >= 5.0:
            grupos.append([o_acum, e_acum])
            o_acum, e_acum = 0, 0.0
    grupos[-1][0] += o_acum
    grupos[-1][1] += e_acum
    o_g = np.array([g[0] for g in grupos], dtype=float)
    e_g = np.array([g[1] for g in grupos])
    e_g *= n / e_g.sum()
    chi2 = float(((o_g - e_g) ** 2 / e_g).sum())
    gl = len(grupos) - 2
    return chi2, gl, float(stats.chi2.sf(chi2, gl)), len(grupos)


def hipsometrica(p_bajo: float, p_alto: float, t_k: float) -> float:
    return R_AIRE * t_k / G * np.log(p_bajo / p_alto)


def altitud_estandar(p: float) -> float:
    """Atmosfera estandar (troposfera): h = T0/L (1 - (P/P0)^(R L / g M))."""
    return 44_330.8 * (1.0 - (p / P_ESTANDAR) ** 0.190263)


def horas(adq: Adquisicion, h0: int | None = None, h1: int | None = None,
          umbral: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Tasa viva, su error de Poisson y la temperatura media de cada hora completa.

    Solo cuenta las horas que los datos cubren enteras: una hora a la que le falta el
    principio daria una tasa baja que no es del detector sino de la cuenta. Con `umbral`
    cuenta solo los eventos con ADC2 por encima, sobre el tiempo vivo de todos: el tiempo
    muerto lo ponen todos los disparos, pasen o no el corte.
    """
    primera = int(np.ceil(adq.t[0] / 3600.0)) if h0 is None else h0
    ultima = int(adq.t[-1] // 3600) if h1 is None else h1
    tasas, errores, temps = [], [], []
    for h in range(primera, ultima):
        s = (adq.t >= 3600 * h) & (adq.t < 3600 * (h + 1))
        vivo = 3600.0 - float(adq.muerto[s].sum())
        n = int(s.sum()) if umbral is None else int((s & (adq.adc2 >= umbral)).sum())
        tasas.append(n / vivo)
        errores.append(np.sqrt(n) / vivo)
        temps.append(float(adq.temp[s].mean()))
    return np.array(tasas), np.array(errores), np.array(temps)


def exceso(tasas: np.ndarray, errores: np.ndarray) -> float:
    """Dispersion entre horas que no explica Poisson: sqrt(var - <sigma^2>), o 0."""
    return float(np.sqrt(max(0.0, tasas.var(ddof=1) - np.mean(errores**2))))


# ----------------------------------------------------------------------------------------
# Figuras
# ----------------------------------------------------------------------------------------

def fig_tasa_tacachico(adq: Adquisicion) -> Path:
    k = np.floor(adq.t / 60.0).astype(np.int64)
    cuentas = np.bincount(k)[:-1] / 60.0
    horas = (np.arange(len(cuentas)) + 0.5) / 60.0
    med = np.median(cuentas)
    fig, ax = plt.subplots(figsize=(7.4, 2.6))
    ax.axvspan(VENTANA_TAC[0] / 3600, VENTANA_TAC[1] / 3600, color=PURPLE, alpha=0.12, lw=0,
               label="ventana usada, horas 26 a 40")
    ax.semilogy(horas, cuentas, color="#6B6B6B", lw=0.6)
    alto = cuentas > 5 * med
    ax.semilogy(horas[alto], cuentas[alto], "o", ms=2.2, color=ACCENT,
                label="minutos con más de 5 veces la mediana")
    ax.set_xlabel("Tiempo desde el encendido [h]")
    ax.set_ylabel("Cuentas por segundo\n(promedio de cada minuto)")
    ax.set_xlim(0, horas[-1])
    ax.legend(loc="upper right", fontsize=8)
    return _save(fig, "tasa_tacachico.pdf")


def fig_separaciones(adq: Adquisicion, limpio: Adquisicion) -> Path:
    rafaga = ventana(adq, 4200.0, 4380.0)
    bins = np.logspace(np.log10(2e-3), np.log10(20.0), 60)
    fig, ax = plt.subplots(figsize=FIGSIZE)
    for d, color, etiqueta in ((np.diff(limpio.t), PURPLE, "horas 26 a 40"),
                               (np.diff(rafaga.t), ACCENT, "minutos 70 a 73")):
        ax.hist(d, bins=bins, weights=np.full(len(d), 1.0 / len(d)), histtype="step",
                lw=1.8, color=color, label=etiqueta)
    ax.set_xscale("log")
    # Escala logaritmica: la rafaga concentra dos tercios de sus intervalos en un solo bin
    # y, en lineal, aplasta la distribucion normal hasta hacerla invisible.
    ax.set_yscale("log")
    ax.set_ylim(1e-4, 1.0)
    ax.set_xlabel("Separación entre eventos consecutivos [s]")
    ax.set_ylabel("Fracción de intervalos")
    ax.legend(loc="upper right", fontsize=8)
    return _save(fig, "separaciones.pdf")


def fig_presion_temperatura(tac_adq: Adquisicion, st: Sitio) -> Path:
    fig, ejes = plt.subplots(2, 2, figsize=(7.4, 3.6), sharex="col")
    for col, (adq, titulo, sombra) in enumerate(
            ((tac_adq, "Tacachico", VENTANA_TAC), (st.datos, "Santa Tecla", None))):
        h = adq.t / 3600.0
        paso = max(1, len(h) // 4000)
        ejes[0, col].plot(h[::paso], adq.presion[::paso] / 100.0, color=PURPLE, lw=1)
        ejes[1, col].plot(h[::paso], adq.temp[::paso], color=ACCENT, lw=1)
        ejes[0, col].set_title(titulo, fontsize=10)
        ejes[1, col].set_xlabel("Tiempo desde el encendido [h]")
        if sombra:
            for fila in (0, 1):
                ejes[fila, col].axvspan(sombra[0] / 3600, sombra[1] / 3600, color=PURPLE,
                                        alpha=0.12, lw=0)
    ejes[0, 0].set_ylabel("Presión [hPa]")
    ejes[1, 0].set_ylabel("Temperatura\ndentro de la caja [°C]")
    fig.tight_layout()
    return _save(fig, "presion_temperatura.pdf")


def fig_poisson(sitios: list[Sitio]) -> Path:
    from math import lgamma
    fig, ejes = plt.subplots(1, 2, figsize=(7.4, 2.6))
    for ax, s in zip(ejes, sitios):
        c = s.por_minuto()
        k = np.arange(c.min(), c.max() + 1)
        ax.hist(c, bins=np.arange(c.min() - 0.5, c.max() + 1.5), color=PURPLE, alpha=0.35,
                label="minutos medidos")
        mu = c.mean()
        pmf = np.exp(k * np.log(mu) - mu - np.array([lgamma(x + 1.0) for x in k]))
        ax.plot(k, pmf * len(c), color=ACCENT, lw=1.8, label="Poisson, misma media")
        d, _ = dispersion(c)
        ax.set_title(f"{s.nombre}: {len(c)} min, var/media = {d:.2f} ± "
                     f"{np.sqrt(2.0 / (len(c) - 1)):.2f}", fontsize=9.5)
        ax.set_xlabel("Cuentas en un minuto")
    ejes[0].set_ylabel("Número de minutos")
    ejes[0].legend(loc="upper right", fontsize=7.5)
    fig.tight_layout()
    return _save(fig, "poisson.pdf")


def _histograma_amplitudes(ax, tac: Sitio, st: Sitio) -> None:
    """Espectro de ADC2 de los dos sitios, en tasa por intervalo (tiempo vivo)."""
    bins = np.arange(0.0, 4200.0, 100.0)
    for s, color in ((tac, ACCENT), (st, PURPLE)):
        h, _ = np.histogram(s.datos.adc2, bins=bins)
        ax.step(bins[:-1], h / s.vivo, where="post", color=color, lw=1.5, label=s.nombre)
    ax.set_yscale("log")
    ax.set_xlabel("Amplitud ADC2 [cuentas de 12 bits]")
    ax.set_ylabel("Tasa por intervalo\nde 100 cuentas [1/s]")
    ax.legend(loc="upper right", fontsize=8)


def fig_histograma_amplitudes(tac: Sitio, st: Sitio) -> Path:
    """Solo el espectro, del tamano de media lamina: va junto al cociente."""
    fig, ax = plt.subplots(figsize=FIGSIZE)
    _histograma_amplitudes(ax, tac, st)
    return _save(fig, "amplitudes_histograma.pdf")


def fig_amplitudes(tac: Sitio, st: Sitio) -> Path:
    fig, ejes = plt.subplots(1, 2, figsize=(7.4, 2.6))
    _histograma_amplitudes(ejes[0], tac, st)
    u = np.arange(0.0, 4001.0, 100.0)
    r, e = cociente_umbral(tac, st, u)
    ejes[1].fill_between(u, r - e, r + e, color=PURPLE, alpha=0.25, lw=0)
    ejes[1].plot(u, r, color=PURPLE, lw=1.8)
    ejes[1].set_xlabel("Umbral en ADC2 [cuentas]")
    ejes[1].set_ylabel("Cociente de tasas\npor encima del umbral")
    ejes[1].set_ylim(0.3, 1.0)
    fig.tight_layout()
    return _save(fig, "amplitudes.pdf")


def fig_cociente(c: "Cifras") -> Path:
    dh = np.linspace(0.0, 800.0, 401)
    gamma = E_MEAN / M_MU
    fig, ax = plt.subplots(figsize=FIGSIZE)
    ax.plot(dh, survival(dh, 1.0), color=CLASICO, lw=2, label="clásica, sin dilatación")
    ax.plot(dh, survival(dh, gamma), color=RELATIVISTA, lw=2.5,
            label=rf"relativista, $\gamma \approx {gamma:.0f}$ (solo decaimiento)")
    ax.errorbar([c.dh], [c.r], xerr=[c.dh_inc], yerr=[c.extra["r_tot"]], fmt="o", color=ACCENT,
                ms=5, capsize=2, label="medido: todos los disparos")
    # Punto hueco: el mismo error que el lleno, estadistico y de las horas de Tacachico,
    # pero con las cuentas por encima del corte.
    ax.errorbar([c.dh], [c.r_umbral[1]], xerr=[c.dh_inc], yerr=[c.extra["r_umbral_tot"][1]],
                fmt="o", mfc="white", color=ACCENT,
                ms=5, capsize=2, label=f"solo pulsos con ADC2 ≥ {UMBRALES_ADC2[1]}")
    ax.set_xlabel(r"Diferencia de altitud $\Delta h$ [m]")
    ax.set_ylabel("Cociente de tasas,\nTacachico / Santa Tecla")
    ax.set_xlim(0.0, 800.0)
    ax.set_ylim(0.0, 1.05)
    ax.legend(loc="lower left", fontsize=7)
    return _save(fig, "cociente.pdf")


def cociente_umbral(tac: Sitio, st: Sitio, umbrales) -> tuple[np.ndarray, np.ndarray]:
    r, e = [], []
    for u in np.atleast_1d(umbrales):
        a, sa = tac.tasa_umbral(u)
        b, sb = st.tasa_umbral(u)
        r.append(a / b)
        e.append(a / b * np.hypot(sa / a, sb / b))
    return np.array(r), np.array(e)


# ----------------------------------------------------------------------------------------
# Cifras
# ----------------------------------------------------------------------------------------

@dataclass
class Cifras:
    r: float
    r_sigma: float
    dh: float
    dh_inc: float
    r_umbral: tuple
    extra: dict


def calcular(tac_arch: Archivo, st_arch: Archivo) -> tuple[Sitio, Sitio, Cifras]:
    adq1 = tac_arch.adquisiciones[0]
    tac = Sitio("Tacachico", ventana(adq1, *VENTANA_TAC), *VENTANA_TAC)
    st_adq = st_arch.adquisiciones[0]
    st = Sitio("Santa Tecla", ventana(st_adq, st_adq.t[0], st_adq.t[-1]),
               float(st_adq.t[0]), float(st_adq.t[-1]))

    r = tac.tasa / st.tasa
    r_sigma = r * np.hypot(tac.sigma / tac.tasa, st.sigma / st.tasa)
    p_tac, p_st = float(tac.datos.presion.mean()), float(st.datos.presion.mean())
    dh = hipsometrica(p_tac, p_st, T_COLUMNA)
    dh_t = abs(hipsometrica(p_tac, p_st, T_COLUMNA + T_COLUMNA_INC) - dh)
    # Tiempo atmosferico: cada toma fue otro dia; la presion de un mismo punto pudo diferir.
    dh_p = R_AIRE * T_COLUMNA / G * DP_TIEMPO * np.sqrt(2.0) / np.sqrt(p_tac * p_st)
    dh_inc = float(np.hypot(dh_t, dh_p))
    ctau = C_LIGHT * TAU_MU
    gamma = E_MEAN / M_MU
    r_clas = float(survival(dh, 1.0))
    r_rel = float(survival(dh, gamma))
    # Sistematico de la ventana: dentro de las horas 26 a 40 la tasa de Tacachico cambia de
    # hora en hora mas de lo que da Poisson, y sigue a la temperatura de la caja. Que tasa
    # es "la" de Tacachico depende de que horas se tomen: esa dispersion entra en el error
    # del cociente.
    h0, h1 = int(VENTANA_TAC[0] // 3600), int(VENTANA_TAC[1] // 3600)
    th, te, tt = horas(adq1, h0, h1)
    exceso_tac = exceso(th, te)
    r_sis = r * exceso_tac / tac.tasa
    r_tot = float(np.hypot(r_sigma, r_sis))
    corr_t = float(np.corrcoef(th, tt)[0, 1])
    sh, se, _ = horas(st_adq)
    exceso_st = exceso(sh, se)
    mitades = []
    for a, b in ((h0, 36), (36, h1)):
        m = Sitio("", ventana(adq1, 3600.0 * a, 3600.0 * b), 3600.0 * a, 3600.0 * b)
        mitades.append((m.tasa / st.tasa, float(m.datos.temp.mean())))

    gmin = gamma_min(dh, r)
    gmin_inc = gmin * np.hypot(dh_inc / dh, r_tot / (r * np.log(1.0 / r)))
    # Cota al 95 % de una cola. gamma_min crece muy deprisa cuando R se acerca a 1, asi que
    # su error no es simetrico: la cota se toma en escala logaritmica.
    gmin95 = gmin * np.exp(-1.645 * gmin_inc / gmin)
    # Distancia a la prediccion clasica con todo el error: el de R (estadistico y de la
    # ventana) y el de la propia prediccion, que arrastra el de Delta h.
    nsig_clas = (r - r_clas) / np.hypot(r_tot, r_clas * dh_inc / ctau)

    d_tac, z_tac = dispersion(tac.por_minuto())
    d_st, z_st = dispersion(st.por_minuto())

    # Episodios de la adquisicion 1 de Tacachico: minutos de mas de 5 veces la mediana.
    k = np.floor(adq1.t / 60.0).astype(np.int64)
    por_min = np.bincount(k)
    alto = por_min > 5 * np.median(por_min)
    grupos = np.split(np.where(alto)[0], np.where(np.diff(np.where(alto)[0]) > 1)[0] + 1)
    frac_episodios = por_min[alto].sum() / len(adq1.t)
    rafaga = ventana(adq1, 4200.0, 4380.0)
    # En milisegundos enteros, como los registra el detector: en segundos de coma flotante,
    # 6 ms puede quedar en 0.0059999 y salirse de la comparacion.
    sep_rafaga = np.rint(np.diff(rafaga.t) * 1e3)

    # Composicion: cuantos de los disparos pueden ser muones.
    mu_pdg = FLUJO_PDG * AREA_CM2 / 60.0
    mu_axani = FLUJO_AXANI * AREA_CM2 / 60.0
    fmu_max_clasica = (1.0 - r) / (1.0 - r_clas)
    ru, ru_err = cociente_umbral(tac, st, UMBRALES_ADC2)
    # El cociente con corte lleva el mismo sistematico de las horas que el de todos los
    # disparos, medido igual pero con las cuentas que pasan el corte. Con umbral 0 tiene que
    # reproducir r_sis (comprobaciones).
    def sis_horas(umbral: float, cociente: float) -> float:
        hu, eu, _ = horas(adq1, h0, h1, umbral=umbral)
        return cociente * exceso(hu, eu) / tac.tasa_umbral(umbral)[0]

    ru_sis = [sis_horas(u, q) for u, q in zip(UMBRALES_ADC2, ru)]
    r_sis_umbral0 = sis_horas(0.0, r)
    ru_tot = tuple(float(v) for v in np.hypot(ru_err, ru_sis))
    peq = PULSO_PEQUENO
    tasa_peq = [float((s.datos.adc2 < peq).sum() / s.vivo) for s in (tac, st)]
    sigma_peq = [float(np.sqrt((s.datos.adc2 < peq).sum()) / s.vivo) for s in (tac, st)]

    # Error del exceso entre horas: el de la varianza muestral, var * sqrt(2 / (n - 1)),
    # llevado a su raiz.
    def exceso_inc(tasas: np.ndarray, ex: float) -> float:
        return float(tasas.var(ddof=1) * np.sqrt(2.0 / (len(tasas) - 1)) / (2.0 * ex))

    # Correlacion de 14 horas: intervalo al 95 % con la transformada de Fisher.
    zc, nc = np.arctanh(corr_t), len(th)
    corr_ic = (float(np.tanh(zc - 1.96 / np.sqrt(nc - 3))),
               float(np.tanh(zc + 1.96 / np.sqrt(nc - 3))))
    mitades_sigma = []
    for a, b in ((h0, 36), (36, h1)):
        m = Sitio("", ventana(adq1, 3600.0 * a, 3600.0 * b), 3600.0 * a, 3600.0 * b)
        q = m.tasa / st.tasa
        mitades_sigma.append(float(q * np.hypot(m.sigma / m.tasa, st.sigma / st.tasa)))

    # Altitud de cada sitio desde el nivel del mar. A diferencia de Delta h, aqui no se
    # cancela nada: la temperatura de la columna, el tiempo atmosferico (la presion real al
    # nivel del mar no es la estandar) y la exactitud absoluta del sensor.
    def alt_inc(p: float, h: float) -> float:
        k = R_AIRE * T_COLUMNA / G
        return float(np.sqrt((h * T_COLUMNA_INC / T_COLUMNA) ** 2 + (k * DP_TIEMPO / p) ** 2
                             + (k * P_ABS_INC / p) ** 2))

    dX = (p_tac - p_st) / G / 10.0  # g/cm2
    extra = dict(
        p_tac=p_tac, p_st=p_st, dh_t=dh_t, dh_p=dh_p, dX=dX,
        h_tac=altitud_estandar(p_tac), h_st=altitud_estandar(p_st),
        hh_tac=hipsometrica(P_ESTANDAR, p_tac, T_COLUMNA),
        hh_st=hipsometrica(P_ESTANDAR, p_st, T_COLUMNA),
        hh_tac_inc=alt_inc(p_tac, hipsometrica(P_ESTANDAR, p_tac, T_COLUMNA)),
        hh_st_inc=alt_inc(p_st, hipsometrica(P_ESTANDAR, p_st, T_COLUMNA)),
        r_clas=r_clas, r_rel=r_rel, gamma=gamma, ctau=ctau, r_umbral_err=tuple(ru_err),
        r_umbral_sis=tuple(ru_sis), r_umbral_tot=ru_tot, r_sis_umbral0=r_sis_umbral0,
        # Las dos predicciones arrastran el error de Delta h (gamma = 38 es tipico, sin error)
        r_clas_inc=r_clas * dh_inc / ctau, r_rel_inc=r_rel * dh_inc / (gamma * ctau),
        bruta_sigma=(float(np.sqrt(tac.n) / tac.duracion), float(np.sqrt(st.n) / st.duracion)),
        sigma_peq=tuple(sigma_peq), corr_ic=corr_ic, mitades_sigma=mitades_sigma,
        exceso_tac_inc=exceso_inc(th, exceso_tac), exceso_st_inc=exceso_inc(sh, exceso_st),
        dp_inc=DP_TIEMPO * np.sqrt(2.0),
        disp_inc=tuple(float(np.sqrt(2.0 / (len(s.por_minuto()) - 1))) for s in (tac, st)),
        # Respaldo de la lamina de Poisson: minutos, media, varianza y chi2 de cada sitio
        por_minuto=tuple((len(s.por_minuto()), float(s.por_minuto().mean()),
                          float(s.por_minuto().var(ddof=1)), chi2_poisson(s.por_minuto()))
                         for s in (tac, st)),
        t_sd=(float(tac.datos.temp.std()), float(st.datos.temp.std())),
        gmin=gmin, gmin_inc=gmin_inc, gmin95=gmin95, lam=dX / np.log(1.0 / r),
        d_tac=d_tac, z_tac=z_tac, d_st=d_st, z_st=z_st,
        n_episodios=len(grupos), frac_episodios=frac_episodios,
        tasa_rafaga=len(rafaga.t) / 180.0, sep_rafaga_med=float(np.median(sep_rafaga)),
        frac_sep_6_10=float(((sep_rafaga >= 6) & (sep_rafaga <= 10)).mean()),
        coinc_adq1=float(adq1.coinc.mean()), coinc_st=float(st.datos.coinc.mean()),
        coinc_tac=float(tac.datos.coinc.mean()),
        exceso_tac=exceso_tac, exceso_st=exceso_st, r_sis=r_sis, r_tot=r_tot, corr_t=corr_t,
        mitades=mitades, nsig_clas=nsig_clas,
        mu_pdg=mu_pdg, mu_axani=mu_axani, fmu_max=fmu_max_clasica,
        tasa_peq_tac=tasa_peq[0], tasa_peq_st=tasa_peq[1],
        t_tac=(float(tac.datos.temp.min()), float(tac.datos.temp.max()),
               float(tac.datos.temp.mean())),
        t_st=(float(st.datos.temp.min()), float(st.datos.temp.max()),
              float(st.datos.temp.mean())),
        p_rango=(float(tac.datos.presion.min()), float(tac.datos.presion.max()),
                 float(st.datos.presion.min()), float(st.datos.presion.max())),
        n_1pct=2.0 / 0.01**2,
    )
    return tac, st, Cifras(r, r_sigma, dh, dh_inc, tuple(ru), extra)


def comprobaciones(tac_arch: Archivo, st_arch: Archivo, tac: Sitio, st: Sitio,
                   c: Cifras) -> list[tuple[str, bool]]:
    a1 = tac_arch.adquisiciones[0]
    x = c.extra
    ok = []
    ok.append(("datos originales (SHA-256)", all(
        arch.sha256 == ARCHIVOS[k][1] for k, arch in (("tacachico", tac_arch),
                                                      ("santatecla", st_arch)))))
    ok.append(("Tacachico: 3 adquisiciones de 382 709, 4 330 y 2 491 filas",
               [len(a.t) for a in tac_arch.adquisiciones] == [382_709, 4_330, 2_491]))
    ok.append(("informe 6.1: 4 761 eventos en la primera hora",
               int(((a1.t >= 0) & (a1.t < 3600)).sum()) == 4_761))
    ok.append(("informe 6.1: 24 027 eventos en los minutos 70 a 73",
               int(((a1.t >= 4200) & (a1.t < 4380)).sum()) == 24_027))
    ok.append(("informe 6.1: 72 755 eventos en las horas 26 a 40", tac.n == 72_755))
    ok.append(("informe 6.3: 97.69 % de separaciones de 6 a 10 ms en la rafaga",
               abs(100 * x["frac_sep_6_10"] - 97.69) < 0.005))
    ok.append(("presion y temperatura intercambiadas en los dos archivos",
               tac_arch.intercambiadas and st_arch.intercambiadas))
    ok.append(("Santa Tecla: una sola adquisicion", len(st_arch.adquisiciones) == 1))
    ok.append(("Santa Tecla: cuentas por minuto compatibles con Poisson (|z| < 3)",
               abs(x["z_st"]) < 3.0))
    ok.append(("sistematico de las horas con umbral 0 = el de todos los disparos",
               abs(x["r_sis_umbral0"] - x["r_sis"]) < 1e-12))
    back = float(survival(c.dh, x["gmin"]))
    ok.append(("gamma_min invertido reproduce el cociente", abs(back - c.r) < 1e-12))
    ok.append(("cociente clasico = exp(-dh / c tau)",
               abs(np.log(x["r_clas"]) + c.dh / x["ctau"]) < 1e-12))
    # Con la temperatura media de la atmosfera estandar en esa capa, las dos formulas deben
    # dar el mismo desnivel.
    t_capa = 288.15 - 0.0065 * 0.5 * (x["h_tac"] + x["h_st"])
    ok.append(("dh hipsometrica coincide con la atmosfera estandar a 1 m",
               abs(hipsometrica(x["p_tac"], x["p_st"], t_capa) - (x["h_st"] - x["h_tac"])) < 1.0))
    return ok


def _f(x: float, d: int) -> str:
    return f"{x:.{d}f}"


def escribir_cifras(tac_arch: Archivo, st_arch: Archivo, tac: Sitio, st: Sitio,
                    c: Cifras, ruta: Path) -> None:
    x = c.extra
    a1 = tac_arch.adquisiciones[0]
    # Tres lineas reales de Tacachico, las primeras de la ventana, con tabuladores a espacios.
    idx = tac.datos.lineas[:3]
    lineas = [" ".join(tac_arch.crudas[int(i)].split()) for i in idx]
    m = {
        # Archivos
        "datTacHoras": _f(a1.t[-1] / 3600.0, 1),
        "datTacFilas": _thousands(sum(len(a.t) for a in tac_arch.adquisiciones)),
        "datTacAdq": f"{len(tac_arch.adquisiciones)}",
        "datTacRechazadas": f"{len(tac_arch.rechazadas)}",
        "datStHoras": _f(st.duracion / 3600.0, 1),
        "datStFilas": _thousands(sum(len(a.t) for a in st_arch.adquisiciones)),
        "datStRechazadas": f"{len(st_arch.rechazadas)}",
        # Santa Tecla empieza a mitad de una fila: su primer numero de evento llega truncado
        # ("84" por 484), asi que de su inicio solo se publica el tiempo, que si es fiable.
        "datStInicioMin": _f(st.t0 / 60.0, 0),
        # Ventanas, conteos y tasas
        "datTacN": _thousands(tac.n), "datStN": _thousands(st.n),
        "datTacT": _thousands(tac.duracion), "datStT": _thousands(st.duracion),
        "datTacTh": _f(tac.duracion / 3600, 1), "datStTh": _f(st.duracion / 3600, 1),
        "datTacMuertoPct": _f(100 * tac.muerto / tac.duracion, 1),
        "datStMuertoPct": _f(100 * st.muerto / st.duracion, 1),
        "datTacBruta": _f(tac.tasa_bruta, 3), "datStBruta": _f(st.tasa_bruta, 3),
        "datTacTasa": _f(tac.tasa, 3), "datStTasa": _f(st.tasa, 3),
        "datTacSigma": _f(tac.sigma, 3), "datStSigma": _f(st.sigma, 3),
        "datTacPorMin": _f(60 * tac.tasa, 0), "datStPorMin": _f(60 * st.tasa, 0),
        "datVecesMuones": _f(30 * (tac.tasa + st.tasa) / (FLUJO_PDG * AREA_CM2), 0),
        "datTacDisp": _f(x["d_tac"], 2), "datStDisp": _f(x["d_st"], 2),
        "datTacDispZ": _f(x["z_tac"], 1), "datStDispZ": _f(x["z_st"], 1),
        # Cociente y gamma
        "datR": _f(c.r, 3), "datRSigma": _f(c.r_sigma, 3),
        "datRSigmaPct": _f(100 * c.r_sigma / c.r, 2),
        "datRClas": _f(x["r_clas"], 2), "datRRel": _f(x["r_rel"], 3),
        # Distancia a la prediccion clasica en unidades del error estadistico, a la decena.
        "datNsigmaClas": _f(np.floor(x["nsig_clas"]), 0),
        "datRSis": _f(x["r_sis"], 3), "datRSigmaTot": _f(x["r_tot"], 3),
        "datPerdidaClasPct": _f(100 * (1 - x["r_clas"]), 0),
        "datPerdidaMedPct": _f(100 * (1 - c.r), 0),
        "datPerdidaRelPct": _f(100 * (1 - x["r_rel"]), 1),
        "datSubidaPct": _f(100 * (1 / c.r - 1), 0),
        "datGammaMin": _f(x["gmin"], 1), "datGammaMinInc": _f(x["gmin_inc"], 1),
        "datGammaMinNoventaycinco": _f(x["gmin95"], 1),
        "datLambda": _f(x["lam"], 0),
        # Presion, altura y temperatura
        "datPTac": _f(x["p_tac"] / 100, 1), "datPSt": _f(x["p_st"] / 100, 1),
        "datDP": _f((x["p_tac"] - x["p_st"]) / 100, 1),
        "datDX": _f(x["dX"], 1),
        "datXTac": _f(x["p_tac"] / G / 10, 0), "datXSt": _f(x["p_st"] / G / 10, 0),
        "datDh": _f(c.dh, 0), "datDhInc": _f(c.dh_inc, 0),
        "datDhT": _f(x["dh_t"], 0), "datDhP": _f(x["dh_p"], 0),
        "datTColumna": _f(T_COLUMNA - 273.15, 0), "datTColumnaInc": _f(T_COLUMNA_INC, 0),
        "datDPTiempo": _f(DP_TIEMPO / 100, 0),
        "datHTac": _f(round(x["h_tac"], -1), 0), "datHSt": _f(round(x["h_st"], -1), 0),
        "datHHTac": _f(x["hh_tac"], 0), "datHHSt": _f(x["hh_st"], 0),
        "datHPubTac": "305 a 306", "datHPubSt": _f(ALT_PUBLICADA["Santa Tecla"][0], 0),
        "datDhPub": _f(ALT_PUBLICADA["Santa Tecla"][0] - ALT_PUBLICADA["Tacachico"][1], 0),
        # Mayor distancia entre la altitud por presion y la publicada (el extremo mas
        # cercano del intervalo publicado), redondeada hacia arriba.
        "datHDifMax": f"{np.ceil(max(min(abs(x['hh_tac'] - v) for v in ALT_PUBLICADA['Tacachico']), min(abs(x['hh_st'] - v) for v in ALT_PUBLICADA['Santa Tecla']))):.0f}",
        "datPTacMin": _f(x["p_rango"][0] / 100, 1), "datPTacMax": _f(x["p_rango"][1] / 100, 1),
        "datPStMin": _f(x["p_rango"][2] / 100, 1), "datPStMax": _f(x["p_rango"][3] / 100, 1),
        "datTempTacMin": _f(x["t_tac"][0], 1), "datTempTacMax": _f(x["t_tac"][1], 1),
        "datTempStMin": _f(x["t_st"][0], 1), "datTempStMax": _f(x["t_st"][1], 1),
        "datTempDif": _f(x["t_tac"][2] - x["t_st"][2], 0),
        # El problema del detector
        "datEpisodios": f"{x['n_episodios']}",
        "datEpisodiosPct": _f(100 * x["frac_episodios"], 0),
        "datRafagaTasa": _f(x["tasa_rafaga"], 0),
        "datRafagaVeces": _f(x["tasa_rafaga"] / tac.tasa_bruta, 0),
        "datRafagaSep": _f(x["sep_rafaga_med"], 0),
        "datRafagaSepPct": _f(100 * x["frac_sep_6_10"], 0),
        "datCoincAdqPct": _f(100 * x["coinc_adq1"], 0),
        "datCoincStPct": _f(100 * x["coinc_st"], 2),
        "datCoincTacPct": _f(100 * x["coinc_tac"], 2),
        # Sistematicos
        "datExcesoPct": _f(100 * x["exceso_tac"] / tac.tasa, 1),
        "datExcesoStPct": _f(100 * x["exceso_st"] / st.tasa, 1),
        "datCorrTemp": _f(x["corr_t"], 2),
        "datRPrimeras": _f(x["mitades"][0][0], 3), "datRUltimas": _f(x["mitades"][1][0], 3),
        "datTempPrimeras": _f(x["mitades"][0][1], 1), "datTempUltimas": _f(x["mitades"][1][1], 1),
        "datMuPdg": _f(x["mu_pdg"], 2), "datMuAxani": _f(x["mu_axani"], 2),
        "datFmuMin": _f(100 * x["mu_axani"] / st.tasa, 0),
        "datFmuMax": _f(100 * x["mu_pdg"] / tac.tasa, 0),
        # Clasica con un fondo igual en los dos sitios: R = 1 - (1 - R_clas) f, con f la
        # fraccion de muones entre los disparos de Santa Tecla (de Axani al PDG).
        "datFmuStMin": _f(100 * x["mu_axani"] / st.tasa, 0),
        "datFmuStMax": _f(100 * x["mu_pdg"] / st.tasa, 0),
        "datRClasFondoMin": _f(1 - (1 - x["r_clas"]) * x["mu_pdg"] / st.tasa, 2),
        "datRClasFondoMax": _f(1 - (1 - x["r_clas"]) * x["mu_axani"] / st.tasa, 2),
        "datNsigmaClasFondo": _f((1 - (1 - x["r_clas"]) * x["mu_axani"] / st.tasa - c.r)
                                  / x["r_tot"], 1),
        "datFmuClasica": _f(100 * x["fmu_max"], 0),
        "datUmbralA": f"{UMBRALES_ADC2[0]}", "datUmbralB": f"{UMBRALES_ADC2[1]}",
        "datRUmbralA": _f(c.r_umbral[0], 2), "datRUmbralB": _f(c.r_umbral[1], 2),
        "datPeqTac": _f(x["tasa_peq_tac"], 2), "datPeqSt": _f(x["tasa_peq_st"], 2),
        "datPeqUmbral": _f(PULSO_PEQUENO, 0),
        # Errores de las cantidades que antes salian sin el suyo (2026-11-19). Ninguna macro de
        # arriba cambia: estas se anaden al lado.
        "datTacBrutaSigma": _f(x["bruta_sigma"][0], 3), "datStBrutaSigma": _f(x["bruta_sigma"][1], 3),
        "datHHTacInc": _f(x["hh_tac_inc"], 0), "datHHStInc": _f(x["hh_st_inc"], 0),
        "datPInc": _f(P_ABS_INC / 100, 1), "datXInc": _f(P_ABS_INC / G / 10, 0),
        "datDPInc": _f(x["dp_inc"] / 100, 1), "datDXInc": _f(x["dp_inc"] / G / 10, 1),
        "datSubidaInc": _f(100 * x["r_tot"] / c.r ** 2, 0),
        "datRClasInc": _f(x["r_clas_inc"], 2), "datRRelInc": _f(x["r_rel_inc"], 3),
        "datPerdidaClasInc": _f(100 * x["r_clas_inc"], 0),
        "datPerdidaRelInc": _f(100 * x["r_rel_inc"], 1),
        "datRUmbralASigma": _f(x["r_umbral_tot"][0], 2),
        "datRUmbralBSigma": _f(x["r_umbral_tot"][1], 2),
        "datTacDispInc": _f(x["disp_inc"][0], 2), "datStDispInc": _f(x["disp_inc"][1], 2),
        "datPeqTacPrec": _f(x["tasa_peq_tac"], 3), "datPeqStPrec": _f(x["tasa_peq_st"], 3),
        "datPeqTacSigma": _f(x["sigma_peq"][0], 3), "datPeqStSigma": _f(x["sigma_peq"][1], 3),
        "datRPrimerasSigma": _f(x["mitades_sigma"][0], 3),
        "datRUltimasSigma": _f(x["mitades_sigma"][1], 3),
        "datCorrTempMin": _f(x["corr_ic"][0], 2), "datCorrTempMax": _f(x["corr_ic"][1], 2),
        "datExcesoPctInc": _f(100 * x["exceso_tac_inc"] / tac.tasa, 1),
        "datExcesoStPctInc": _f(100 * x["exceso_st_inc"] / st.tasa, 1),
        "datTempTacMedia": _f(x["t_tac"][2], 1), "datTempStMedia": _f(x["t_st"][2], 1),
        "datTempTacSd": _f(x["t_sd"][0], 1), "datTempStSd": _f(x["t_sd"][1], 1),
        "datTempDifPrec": _f(x["t_tac"][2] - x["t_st"][2], 1),
        "datRafagaTasaPrec": _f(x["tasa_rafaga"], 1),
        "datRafagaTasaInc": _f(np.sqrt(x["tasa_rafaga"] * 180.0) / 180.0, 1),
        "datTacPorMinPrec": _f(60 * tac.tasa, 1), "datStPorMinPrec": _f(60 * st.tasa, 1),
        "datTacPorMinSigma": _f(60 * tac.sigma, 1), "datStPorMinSigma": _f(60 * st.sigma, 1),
        "datFmuClasicaInc": _f(100 * x["r_tot"] / (1 - x["r_clas"]), 0),
        # Respaldo R10: el detalle de la lamina de Poisson
        **{f"dat{p}{k}": v for p, (n_min, med, var, (chi2, gl, pval, ng)) in
           zip(("Tac", "St"), x["por_minuto"]) for k, v in (
               ("Minutos", _thousands(n_min)), ("MediaMin", _f(med, 2)),
               ("VarMin", _f(var, 2)), ("ChiDos", _f(chi2, 1)), ("ChiGl", f"{gl}"),
               ("ChiP", _f(pval, 2)), ("ChiGrupos", f"{ng}"))},
        # Planificacion con la tasa medida
        "datNUnoPct": _thousands(x["n_1pct"]),
        # Tiempo de reloj para juntar esas cuentas: con la tasa bruta, no con la viva.
        "datHorasUnoPctTac": _f(x["n_1pct"] / tac.tasa_bruta / 3600, 1),
        "datHorasUnoPctSt": _f(x["n_1pct"] / st.tasa_bruta / 3600, 1),
        # Lineas reales
        "datLineaA": lineas[0], "datLineaB": lineas[1], "datLineaC": lineas[2],
    }
    out = [
        "% Generado por analisis/analisis.py a partir de los datos crudos. No se edita a mano.",
        "% Cada cifra de resultados de la presentacion sale de aqui.",
    ]
    out += [rf"\newcommand{{\{k}}}{{{v}}}" for k, v in m.items()]
    ruta.write_text("\n".join(out) + "\n", encoding="utf-8")


def main() -> int:
    archivos = {}
    for clave, (nombre, sha) in ARCHIVOS.items():
        arch = leer(HERE / nombre)
        if arch.sha256 != sha:
            print(f"[FALLA] {nombre}: el SHA-256 no es el del archivo original")
            return 1
        archivos[clave] = arch
    tac_arch, st_arch = archivos["tacachico"], archivos["santatecla"]
    tac, st, c = calcular(tac_arch, st_arch)
    checks = comprobaciones(tac_arch, st_arch, tac, st, c)

    FIGURES.mkdir(parents=True, exist_ok=True)
    escribir_cifras(tac_arch, st_arch, tac, st, c, DECK / "cifras_datos.tex")
    _style()
    escritas = [
        fig_tasa_tacachico(tac_arch.adquisiciones[0]),
        fig_separaciones(tac_arch.adquisiciones[0], tac.datos),
        fig_presion_temperatura(tac_arch.adquisiciones[0], st),
        fig_poisson([tac, st]),
        fig_amplitudes(tac, st),
        fig_histograma_amplitudes(tac, st),
        fig_cociente(c),
    ]

    x = c.extra
    for arch in (tac_arch, st_arch):
        print(f"{arch.nombre}: {arch.lineas} lineas, {arch.comentarios} comentarios, "
              f"{len(arch.rechazadas)} rechazadas, presion y temperatura intercambiadas: "
              f"{arch.intercambiadas}")
        for i, texto in arch.rechazadas:
            print(f"   rechazada linea {i}: {texto}")
        for k, a in enumerate(arch.adquisiciones, 1):
            print(f"   adquisicion {k}: {len(a.t)} filas, eventos {int(a.evento[0])} a "
                  f"{int(a.evento[-1])}, {a.t[-1] / 3600:.2f} h, saltos {a.saltos()}")
    for s in (tac, st):
        print(f"{s.nombre}: [{s.t0:.1f}, {s.t1:.1f}) s, N = {s.n}, muerto "
              f"{100 * s.muerto / s.duracion:.2f} %, bruta {s.tasa_bruta:.4f}, viva "
              f"{s.tasa:.4f} +- {s.sigma:.4f} /s")
    print(f"dispersion por minuto: Tacachico {x['d_tac']:.3f} (z = {x['z_tac']:.1f}), "
          f"Santa Tecla {x['d_st']:.3f} (z = {x['z_st']:.1f})")
    print(f"P media: {x['p_tac']:.1f} y {x['p_st']:.1f} Pa; dX = {x['dX']:.2f} g/cm2")
    print(f"dh = {c.dh:.1f} +- {c.dh_inc:.1f} m (columna {x['dh_t']:.1f}, tiempo "
          f"{x['dh_p']:.1f}); atmosfera estandar {x['h_tac']:.0f} y {x['h_st']:.0f} m; "
          f"hipsometrica desde el mar {x['hh_tac']:.0f} y {x['hh_st']:.0f} m frente a las "
          f"publicadas {ALT_PUBLICADA['Tacachico']} y {ALT_PUBLICADA['Santa Tecla'][0]:.0f} m")
    print(f"R = {c.r:.4f} +- {c.r_sigma:.4f}; clasico {x['r_clas']:.4f}, relativista "
          f"{x['r_rel']:.4f}; gamma_min = {x['gmin']:.2f} +- {x['gmin_inc']:.2f}, al 95 % "
          f"{x['gmin95']:.2f}; longitud aparente {x['lam']:.0f} g/cm2")
    print(f"ventana de Tacachico: exceso entre horas {x['exceso_tac']:.4f} /s "
          f"({100 * x['exceso_tac'] / tac.tasa:.1f} %), correlacion con la temperatura "
          f"{x['corr_t']:.2f}; R sistematico {x['r_sis']:.4f}, total {x['r_tot']:.4f}; "
          f"mitades {[(round(a, 3), round(b, 1)) for a, b in x['mitades']]}; exceso en Santa "
          f"Tecla {100 * x['exceso_st'] / st.tasa:.1f} %; a la clasica {x['nsig_clas']:.1f} sigma")
    print(f"muones esperados en {AREA_CM2:.0f} cm2: {x['mu_axani']:.3f} a {x['mu_pdg']:.3f} /s; "
          f"fraccion maxima compatible con la clasica {x['fmu_max']:.3f}")
    print(f"R por encima de ADC2 {UMBRALES_ADC2}: {np.round(c.r_umbral, 3)}; pulsos con ADC2 < "
          f"600: {x['tasa_peq_tac']:.3f} y {x['tasa_peq_st']:.3f} /s")
    print(f"episodios en Tacachico: {x['n_episodios']}, {100 * x['frac_episodios']:.1f} % de "
          f"los eventos; rafaga {x['tasa_rafaga']:.2f} /s, separacion mediana "
          f"{x['sep_rafaga_med']:.0f} ms, el {100 * x['frac_sep_6_10']:.2f} % entre 6 y 10 ms")
    for nombre, bien in checks:
        print(f"[{'OK' if bien else 'FALLA'}] {nombre}")
    for ruta in escritas + [DECK / "cifras_datos.tex"]:
        print("escrito:", ruta.relative_to(HERE.parent))
    return 0 if all(b for _, b in checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
