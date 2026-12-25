"""Verifica el repositorio: los comprobadores de los desarrollos y los cuadernos.

1. Corre en paralelo los seis comprobar_*.py. Cada uno contrasta un desarrollo hecho a mano
   con un calculo independiente y sale con codigo 1 si algo no cuadra.
2. Mira que los cinco cuadernos esten ejecutados de principio a fin y sin errores.

Uso, desde cualquier sitio:  .venv/bin/python verificar.py      (sale con 1 si algo falla)
"""
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RAIZ = Path(__file__).resolve().parent
N_COMPROBADORES, N_CUADERNOS = 6, 5      # un archivo que desaparece tambien es un fallo


def visibles(patron):
    return sorted(r for r in RAIZ.rglob(patron)
                  if not any(p.startswith(".") for p in r.relative_to(RAIZ).parts))


def correr(ruta):
    t = time.time()
    r = subprocess.run([sys.executable, "-B", str(ruta)], cwd=RAIZ, capture_output=True, text=True)
    return ruta, r, time.time() - t


def revisar_cuaderno(ruta):
    """Devuelve la lista de problemas; vacia si el cuaderno esta ejecutado y sin errores."""
    problemas = []
    codigo = [c for c in json.loads(ruta.read_text(encoding="utf-8"))["cells"]
              if c["cell_type"] == "code" and "".join(c["source"]).strip()]
    for i, c in enumerate(codigo, 1):
        if c["execution_count"] is None:
            problemas.append(f"celda de codigo {i} sin ejecutar")
        if any(s["output_type"] == "error" for s in c["outputs"]):
            problemas.append(f"celda de codigo {i} con error")
    return problemas if codigo else ["sin celdas de codigo"]


def main():
    fallos = 0
    comprobadores, cuadernos = visibles("comprobar_*.py"), visibles("*.ipynb")
    for que, hay, esperados in (("comprobadores", len(comprobadores), N_COMPROBADORES),
                                ("cuadernos", len(cuadernos), N_CUADERNOS)):
        if hay != esperados:
            fallos += 1
            print(f"[FALLA] hay {hay} {que} y se esperaban {esperados}")
    with ThreadPoolExecutor() as ex:
        for ruta, r, seg in ex.map(correr, comprobadores):
            fallos += r.returncode != 0
            print(f"[{'FALLA' if r.returncode else 'ok'}] {ruta.relative_to(RAIZ)} ({seg:.0f} s)")
            if r.returncode:
                print("    " + "\n    ".join((r.stdout + r.stderr).strip().splitlines()[-12:]))
    for ruta in cuadernos:
        problemas = revisar_cuaderno(ruta)
        fallos += bool(problemas)
        print(f"[{'FALLA' if problemas else 'ok'}] {ruta.relative_to(RAIZ)}"
              + (": " + "; ".join(problemas) if problemas else ""))
    print("\nTODO CORRECTO" if not fallos else f"\nFALLAN {fallos}")
    return 1 if fallos else 0


if __name__ == "__main__":
    raise SystemExit(main())
