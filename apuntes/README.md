# Apuntes: la ecuación de Boltzmann en cosmología

Clases del 21, 22 y 23 de septiembre de 2026, pasadas a LaTeX. En negro va lo que se vio en las clases del Dr. Raúl Henríquez Ortiz; en azul, el desarrollo completo, paso a paso. Los pasos (0 a 52) y las ecuaciones (1 a 67) se numeran de corrido en los dos documentos.

| Documento | Contenido | Comprobaciones |
|---|---|---|
| [boltzmann-fotones.pdf](boltzmann-fotones/boltzmann-fotones.pdf) | Pasos 0 a 10: ecuación sin colisiones a primer orden y su solución en Fourier | [comprobar_solucion.py](boltzmann-fotones/comprobar_solucion.py) |
| | Pasos 11 a 28: dispersión de Compton, solución de línea de visión y multipolos | [comprobar_colisiones.py](boltzmann-fotones/comprobar_colisiones.py) |
| | Pasos 29 a 43: acoplamiento fuerte, oscilador fotón-barión y picos acústicos | [comprobar_oscilador.py](boltzmann-fotones/comprobar_oscilador.py) |
| [boltzmann-materia-oscura.pdf](boltzmann-materia-oscura/boltzmann-materia-oscura.pdf) | Pasos 44 a 52: momentos de la ecuación, continuidad y Euler para la materia oscura fría | [comprobar_materia_oscura.py](boltzmann-materia-oscura/comprobar_materia_oscura.py) |

## Qué se comprueba

Ningún comprobador repite el desarrollo: cada uno llega al resultado por otro camino e incluye controles con un error puesto a propósito, que tienen que fallar.

- **Sin colisiones:** el operador de Boltzmann completo, sin linealizar, se aplica a la distribución perturbada; el residuo decrece como el cuadrado de la perturbación.
- **Con colisiones:** el término de colisiones se compara con uno exacto, calculado con una transformación de Lorentz al reposo de los electrones.
- **Oscilador:** la ecuación (48) se compara con el sistema completo sin aproximar, y el horizonte de sonido (144.4 Mpc) con el valor de Planck 2018.
- **Materia oscura:** las ecuaciones (66) y (67) reproducen la solución de CLASS con un error relativo menor que 10⁻⁵ en toda la evolución.

## Cómo se ejecuta

Desde la raíz del repositorio, con el entorno de `requirements.txt`:

```bash
.venv/bin/python apuntes/boltzmann-fotones/comprobar_solucion.py
cd apuntes/boltzmann-fotones && latexmk -pdf boltzmann-fotones.tex
```
