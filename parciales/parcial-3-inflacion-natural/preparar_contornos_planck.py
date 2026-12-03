#!/usr/bin/env python3
"""Extrae mallas 2D de densidad (n_s, r) de las cadenas de Planck 2018 y BK18.

Lee las cadenas oficiales de Planck 2018 PR3 (COM_CosmoParams_fullGrid_R3.01.zip, IRSA/PLA)
con getdist (descartando 30 % de burn-in) y la densidad 2D publicada por BICEP/Keck XIII
(rns_code.tgz, http://bicepkeck.org/bk18_2021_release.html, en el plano (n_s, r_0.002) segun
su propio BK18_rns.py), y escribe un unico archivo compacto datos/contornos_planck.npz que
Parcial3_AV18012.ipynb lee solo con numpy y scipy.

Ni las cadenas ni getdist estan en el repositorio ni en requirements.txt: este script se
corrio una vez para producir el .npz, que si se versiona. Uso:
    python preparar_contornos_planck.py CADENAS_BASE_R RNS_CODE
con CADENAS_BASE_R el directorio base_r/ de la malla de Planck y RNS_CODE el directorio
rns_code/ del paquete de BICEP/Keck.
"""

from __future__ import annotations

import sys
from pathlib import Path
import numpy as np
from getdist import loadMCSamples

if len(sys.argv) != 3:
    raise SystemExit(__doc__)
CADENAS = Path(sys.argv[1])
BK18_DIR = Path(sys.argv[2])
SALIDA = Path(__file__).resolve().parent / "datos" / "contornos_planck.npz"
SALIDA.parent.mkdir(parents=True, exist_ok=True)


def extraer_2d(samples, xname: str, yname: str) -> dict[str, np.ndarray]:
    d = samples.get2DDensityGridData(xname, yname, num_plot_contours=2, get_density=True)
    # Ordenados de menor a mayor densidad: [nivel_95, nivel_68], el orden que pide contourf.
    niveles = np.sort(np.asarray(d.getContourLevels(contours=(0.68, 0.95)), dtype=float))
    return {
        "x": np.asarray(d.x, dtype=float),
        "y": np.asarray(d.y, dtype=float),
        "P": np.asarray(d.P, dtype=float),
        "levels": niveles,  # [nivel_95, nivel_68]
    }


def cota_95(samples, name: str) -> float:
    st = samples.getMargeStats().parWithName(name)
    return float(st.limits[1].upper)


def media_std(samples, name: str) -> tuple[float, float]:
    st = samples.getMargeStats().parWithName(name)
    return float(st.mean), float(st.err)


def main() -> int:
    conjuntos = {
        "p18": "plikHM_TTTEEE_lowl_lowE_lensing",
        "p18_bk15": "plikHM_TTTEEE_lowl_lowE_BK15_lensing",
    }
    datos: dict[str, np.ndarray] = {}

    for clave, nombre in conjuntos.items():
        raiz = str(CADENAS / nombre / f"base_r_{nombre}")
        s = loadMCSamples(raiz, settings={"ignore_rows": 0.3})
        ns_m, ns_s = media_std(s, "ns")
        r05_95 = cota_95(s, "r")
        r02_95 = cota_95(s, "r02")
        print(f"{clave}: N_muestras={s.numrows}, n_s={ns_m:.4f}+-{ns_s:.4f}, "
              f"r_0.05<{r05_95:.4f} (95%), r_0.002<{r02_95:.4f} (95%)")
        datos[f"{clave}_ns_mean"] = np.array(ns_m)
        datos[f"{clave}_ns_std"] = np.array(ns_s)
        datos[f"{clave}_r05_95"] = np.array(r05_95)
        datos[f"{clave}_r02_95"] = np.array(r02_95)
        datos[f"{clave}_nrows"] = np.array(s.numrows)

        for suf, ycol in (("r05", "r"), ("r02", "r02")):
            g = extraer_2d(s, "ns", ycol)
            for k, arr in g.items():
                datos[f"{clave}_{suf}_{k}"] = arr

    # Densidad oficial publicada por BICEP/Keck XIII (Planck18 + BK18 + BAO en r_0.002).
    xy = np.loadtxt(BK18_DIR / "BK18density_xy.txt")
    P_bk = np.loadtxt(BK18_DIR / "BK18density_P.txt")
    lv_bk = np.sort(np.loadtxt(BK18_DIR / "BK18density_levels.txt")[:2])
    datos["p18_bk18_r02_x"] = xy[:, 0]
    datos["p18_bk18_r02_y"] = xy[:, 1]
    datos["p18_bk18_r02_P"] = P_bk
    datos["p18_bk18_r02_levels"] = lv_bk

    np.savez_compressed(SALIDA, **datos)
    print(f"Escrito {SALIDA} ({SALIDA.stat().st_size / 1024:.1f} KiB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
