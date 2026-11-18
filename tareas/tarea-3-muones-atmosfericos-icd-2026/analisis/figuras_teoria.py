#!/usr/bin/env python3
"""Cifras y figuras de la parte teorica de la presentacion de la Tarea 3.

Calcula lo que la presentacion afirma sin necesitar los datos: la longitud de
decaimiento del muon, su factor de Lorentz tipico en el suelo, la fraccion que sobrevive
a 15 km de vuelo con y sin dilatacion del tiempo, el flujo esperado en el centelleador y
el espectro primario. Lo que depende de la campana (las predicciones para la diferencia
de altitud medida, el cociente y la cota gamma_min) lo calcula analisis.py, que importa
de aqui las constantes, el estilo y las funciones del modelo.

Escribe dos cosas, con rutas relativas a este archivo:
  ../presentacion/cifras.tex     una macro de LaTeX por cifra: ninguna se teclea en
                                 las laminas
  ../presentacion/figures/*.pdf  tres figuras de la parte 1

No hay nada estocastico: dos ejecuciones dan los mismos bytes, asi que regenerar no
pierde ningun resultado previo. Por eso las salidas no llevan sufijo de version.

Fuentes de cada constante:
  - masa y vida media del muon: PDG 2024, tabla resumen de leptones;
  - 15 km de altura de produccion, 4 GeV de energia media en el suelo, cos^2 del angulo
    cenital y 1 muon por cm2 y minuto: PDG 2020, seccion 30.3.1;
  - pendientes del espectro primario: PDG 2024, introduccion del capitulo 30;
  - 25 cm2 de centelleador: CosmicWatch v3X (Axani et al., JINST 20, P10040, 2025).

Uso:
    .venv/bin/python tareas/tarea-3-muones-atmosfericos-icd-2026/analisis/figuras_teoria.py
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
DECK = HERE.parent / "presentacion"
FIGURES = DECK / "figures"

# Constantes fisicas (PDG 2024) y del detector.
C_LIGHT = 299_792_458.0          # m/s, exacta
TAU_MU = 2.1969811e-6            # s, vida media del muon en reposo
M_MU = 105.6583755               # MeV/c2
M_E = 0.51099895                 # MeV/c2
E_MEAN = 4000.0                  # MeV, energia media de los muones en el suelo (PDG 2020)
H_PROD = 15_000.0                # m, altura tipica de produccion (PDG 2020)
AREA_CM2 = 25.0                  # cm2, centelleador de 5 x 5 cm
FLUX_CM2_MIN = 1.0               # muones por cm2 y minuto, detector horizontal (PDG 2020)
SPECTRAL_INDEX_LOW = 2.7         # indice del espectro primario bajo la rodilla (PDG 2024)

# Tamano de figura cercano al que ocupa en la lamina (media lamina de 16:9, unos
# 7 a 8 cm): asi la letra de 9.5 pt llega a la pantalla con unos 8 pt y no a la mitad.
FIGSIZE = (3.8, 2.6)

# Colores de la presentacion: el morado del tema (#240545) y un acento calido.
PURPLE = "#240545"
ACCENT = "#C8501E"
GREY = "#6B6B6B"


# ----------------------------------------------------------------------------------------
# Nucleo puro: no imprime, no grafica, no toca archivos.
# ----------------------------------------------------------------------------------------

def decay_length(gamma: np.ndarray | float) -> np.ndarray:
    """Longitud media de decaimiento gamma * c * tau, en metros (v aproximada a c)."""
    return np.asarray(gamma, dtype=np.float64) * C_LIGHT * TAU_MU


def survival(distance_m: np.ndarray, gamma: float) -> np.ndarray:
    """Fraccion de muones que sobrevive tras recorrer distance_m, sin perdida de energia."""
    d = np.asarray(distance_m, dtype=np.float64)
    return np.exp(-d / decay_length(gamma))


def gamma_min(dh_m: float, ratio: float) -> float:
    """Factor de dilatacion que explica `ratio` = N_bajo / N_alto solo con decaimiento.

    gamma_min = Delta h / (c tau ln(N_alto / N_bajo)). Es una cota inferior porque cualquier
    otra perdida entre los dos sitios (absorcion, energia) baja tambien el cociente.
    """
    return dh_m / (C_LIGHT * TAU_MU * np.log(1.0 / ratio))


@dataclass(frozen=True)
class Numbers:
    ctau_m: float
    tau_us: float
    mass_mev: float
    mass_in_electrons: float
    gamma_mean: float
    gamma_ctau_km: float
    flight_time_us: float
    lifetimes_in_flight: float
    survival_classical: float
    survival_relativistic: float
    rate_per_min: float


def compute() -> Numbers:
    gamma_mean = E_MEAN / M_MU
    ctau = float(decay_length(1.0))
    rate = FLUX_CM2_MIN * AREA_CM2
    flight_time = H_PROD / C_LIGHT
    return Numbers(
        ctau_m=ctau,
        tau_us=TAU_MU * 1e6,
        mass_mev=M_MU,
        mass_in_electrons=M_MU / M_E,
        gamma_mean=gamma_mean,
        gamma_ctau_km=float(decay_length(gamma_mean)) / 1e3,
        flight_time_us=flight_time * 1e6,
        lifetimes_in_flight=flight_time / TAU_MU,
        survival_classical=float(survival(H_PROD, 1.0)),
        survival_relativistic=float(survival(H_PROD, gamma_mean)),
        rate_per_min=rate,
    )


def closure_checks(n: Numbers) -> list[tuple[str, bool]]:
    """Comprobaciones analiticas: cada cifra derivada se reconstruye por otro camino."""
    checks = []
    # cτ coincide con el valor tabulado por el PDG 2024 (658.6384 m).
    checks.append(("c tau igual al PDG (658.6384 m)", abs(n.ctau_m - 658.6384) < 5e-4))
    # Sin dilatacion la supervivencia a 15 km es exp(-vidas medias recorridas).
    checks.append(("supervivencia clasica = exp(-t/tau)",
                   abs(np.log(n.survival_classical) + n.lifetimes_in_flight) < 1e-9))
    return checks


# ----------------------------------------------------------------------------------------
# Entrada y salida.
# ----------------------------------------------------------------------------------------

def _mantissa_exponent(x: float) -> tuple[str, int]:
    exponent = int(np.floor(np.log10(x)))
    return f"{x / 10.0**exponent:.1f}", exponent


def _thousands(x: float) -> str:
    """Entero con separador de miles de LaTeX (espacio fino), como pide la norma ISO."""
    return f"{round(x):,}".replace(",", r"\,")


def write_numbers_tex(n: Numbers, path: Path) -> None:
    mant, expo = _mantissa_exponent(n.survival_classical)
    macros = {
        "cifTau": f"{n.tau_us:.3f}",
        "cifCtau": f"{n.ctau_m:.0f}",
        "cifCtauPrecisa": f"{n.ctau_m:.1f}",
        "cifMasa": f"{n.mass_mev:.1f}",
        "cifMasaElectrones": f"{n.mass_in_electrons:.0f}",
        "cifEnergiaMedia": f"{E_MEAN / 1e3:.0f}",
        "cifGamma": f"{n.gamma_mean:.0f}",
        "cifGammaCtau": f"{n.gamma_ctau_km:.0f}",
        "cifAlturaProd": f"{H_PROD / 1e3:.0f}",
        "cifVuelo": f"{n.flight_time_us:.0f}",
        "cifVidasMedias": f"{n.lifetimes_in_flight:.0f}",
        "cifSobrevClasMant": mant,
        "cifSobrevClasExp": f"{expo}",
        "cifSobrevRelPct": f"{100 * n.survival_relativistic:.0f}",
        "cifTasa": f"{n.rate_per_min:.0f}",
        "cifArea": f"{AREA_CM2:.0f}",
        # Cuantas veces menos particulas por cada factor 10 en energia, con el indice
        # 2.7 del tramo bajo la rodilla (PDG 2024): 10^2.7 = 501.
        "cifFactorDecada": f"{10.0 ** SPECTRAL_INDEX_LOW:.0f}",
        # "Uno de cada N millones" sobrevive sin dilatacion, redondeado al millar.
        "cifInversaClasMillones": f"{round(1.0 / n.survival_classical / 1e6, -3):.0f}",
        # Los 15 km de atmosfera vistos desde el muon, redondeados a la decena de metros.
        "cifContraida": f"{round(H_PROD / n.gamma_mean, -1):.0f}",
    }
    lines = [
        "% Generado por analisis/figuras_teoria.py. No se edita a mano: se regenera.",
        "% Las fuentes de cada constante estan en la cabecera del script.",
    ]
    lines += [rf"\newcommand{{\{name}}}{{{value}}}" for name, value in macros.items()]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _style() -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlesize": 11,
        "legend.frameon": False,
        "pdf.fonttype": 42,
    })


def _save(fig, name: str) -> Path:
    path = FIGURES / name
    # Sin fecha de creacion: asi el PDF sale identico en cada ejecucion.
    fig.savefig(path, bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)
    return path


def figure_survival(n: Numbers) -> Path:
    d_km = np.linspace(0.0, 15.0, 301, dtype=np.float64)
    fig, ax = plt.subplots(figsize=FIGSIZE)
    ax.semilogy(d_km, survival(d_km * 1e3, 1.0), color=GREY, lw=2,
                label=r"sin dilatación, $e^{-d/c\tau}$")
    ax.semilogy(d_km, survival(d_km * 1e3, n.gamma_mean), color=PURPLE, lw=2.5,
                label=rf"con dilatación, $\gamma \approx {n.gamma_mean:.0f}$")
    ax.plot([15.0], [n.survival_classical], "o", color=GREY)
    ax.plot([15.0], [n.survival_relativistic], "o", color=PURPLE)
    mant, expo = _mantissa_exponent(n.survival_classical)
    ax.annotate(rf"${mant}\times10^{{{expo}}}$", (15.0, n.survival_classical),
                xytext=(-10, -14), textcoords="offset points", ha="right", color=GREY)
    ax.annotate(f"{100 * n.survival_relativistic:.0f} %", (15.0, n.survival_relativistic),
                xytext=(-10, -16), textcoords="offset points", ha="right", color=PURPLE)
    ax.set_xlabel("Distancia recorrida por el muón [km]")
    ax.set_ylabel("Fracción que sobrevive")
    ax.set_xlim(0.0, 15.6)
    ax.set_ylim(1e-11, 2.0)
    ax.legend(loc="lower left", fontsize=8)
    return _save(fig, "supervivencia.pdf")


def figure_angular() -> Path:
    theta_deg = np.linspace(0.0, 90.0, 181, dtype=np.float64)
    intensity = np.cos(np.radians(theta_deg)) ** 2
    fig, ax = plt.subplots(figsize=FIGSIZE)
    ax.plot(theta_deg, intensity, color=PURPLE, lw=2.5)
    for angle in (45.0, 60.0):
        value = np.cos(np.radians(angle)) ** 2
        ax.plot([angle], [value], "o", color=ACCENT)
        ax.annotate(f"{angle:.0f}°: {value:.2f}", (angle, value), xytext=(8, 4),
                    textcoords="offset points", color=ACCENT)
    ax.set_xlabel(r"Ángulo cenital del muón $\theta$ [°]")
    ax.set_ylabel(r"Intensidad relativa $I(\theta)/I(0)$")
    ax.set_xlim(0.0, 90.0)
    ax.set_ylim(0.0, 1.05)
    ax.set_xticks(np.arange(0, 91, 15))
    return _save(fig, "angular.pdf")


def figure_spectrum() -> Path:
    """Espectro esquematico: tramos de ley de potencias con los indices del PDG 2024.

    Las energias de quiebre son ilustrativas dentro de lo que dice el PDG (rodilla "a
    unos pocos PeV", segunda rodilla "a unos 100 PeV", tobillo "a unos pocos EeV",
    supresion "por encima de unas decenas de EeV"); la normalizacion es arbitraria.
    """
    breaks = np.array([1e9, 3e15, 1e17, 5e18, 4e19, 3e20], dtype=np.float64)
    indices = np.array([SPECTRAL_INDEX_LOW, 3.0, 3.3, 2.5, 4.5], dtype=np.float64)
    log_e = np.linspace(9.0, np.log10(breaks[-1]), 600, dtype=np.float64)
    seg = np.clip(np.searchsorted(np.log10(breaks), log_e, side="right") - 1, 0,
                  len(indices) - 1)
    # Continuidad en cada quiebre: el log del flujo en el inicio de cada tramo.
    log_start = np.concatenate(([0.0], np.cumsum(
        -indices[:-1] * np.diff(np.log10(breaks[:-1])))))
    log_flux = log_start[seg] - indices[seg] * (log_e - np.log10(breaks[seg]))
    fig, ax = plt.subplots(figsize=FIGSIZE)
    ax.plot(10.0**log_e, 10.0**log_flux, color=PURPLE, lw=2.5)
    for energy, label in ((3e15, "rodilla"), (5e18, "tobillo")):
        k = np.searchsorted(log_e, np.log10(energy))
        ax.annotate(label, (energy, 10.0**log_flux[k]), xytext=(10, 10),
                    textcoords="offset points", color=ACCENT,
                    arrowprops={"arrowstyle": "-", "color": ACCENT})
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Energía de la partícula primaria [eV]")
    ax.set_ylabel("Flujo (escala arbitraria)")
    ax.minorticks_off()
    ax.set_yticks([])
    ax.text(0.98, 0.95, "esquema, no datos:\npendientes del PDG 2024", ha="right",
            va="top", transform=ax.transAxes, fontsize=8, color=GREY)
    return _save(fig, "espectro.pdf")


def main() -> int:
    n = compute()
    checks = closure_checks(n)
    FIGURES.mkdir(parents=True, exist_ok=True)
    write_numbers_tex(n, DECK / "cifras.tex")
    _style()
    written = [figure_survival(n), figure_angular(), figure_spectrum()]

    print("Constantes: tau = %.7e s, m = %.7f MeV, E media = %.0f MeV, h = %.0f m"
          % (TAU_MU, M_MU, E_MEAN, H_PROD))
    print(f"c tau                        = {n.ctau_m:.4f} m")
    print(f"m_mu / m_e                   = {n.mass_in_electrons:.2f}")
    print(f"gamma (E = 4 GeV)            = {n.gamma_mean:.2f}")
    print(f"gamma c tau                  = {n.gamma_ctau_km:.2f} km")
    print(f"vuelo de 15 km a c           = {n.flight_time_us:.2f} us"
          f" = {n.lifetimes_in_flight:.2f} vidas medias")
    print(f"sobrevive 15 km, clasico     = {n.survival_classical:.3e}")
    print(f"sobrevive 15 km, gamma media = {n.survival_relativistic:.4f}")
    print(f"muones esperados en {AREA_CM2:.0f} cm2  = {n.rate_per_min:.1f} por minuto")
    print(f"uno de cada                  = {1.0 / n.survival_classical:.3e} sin dilatacion")
    print(f"15 km vistos desde el muon   = {H_PROD / n.gamma_mean:.1f} m")
    for name, ok in checks:
        print(f"[{'OK' if ok else 'FALLA'}] {name}")
    for path in written + [DECK / "cifras.tex"]:
        print("escrito:", path.relative_to(HERE.parent))
    return 0 if all(ok for _, ok in checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
