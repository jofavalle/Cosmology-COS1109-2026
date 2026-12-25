# Parcial 3: inflación natural frente a Planck y BICEP/Keck

Examen para casa de 24 horas, entregado el 3 de diciembre de 2026: informe, código y defensa oral. Se estudia el potencial *V*(φ) = *m*⁴ [1 + cos(φ/*f*)] en la aproximación de slow-roll y con la dinámica exacta, y se comparan sus predicciones con Planck 2018 y BICEP/Keck 2018. Incluye los dos extras opcionales del enunciado: los contornos publicados en el plano *n*ₛ-*r* y el espectro exacto de Mukhanov-Sasaki.

## Resultado

Con el valor central de *n*ₛ de Planck, la solución autoconsistente es:

| *f* / *M*_P | *m* | *N* | *n*ₛ | *r* en 0.05 Mpc⁻¹ | *r* en 0.002 Mpc⁻¹ |
|---|---|---|---|---|---|
| 8.946 | 1.75 × 10¹⁶ GeV | 59.09 | 0.9649 | 0.0904 | 0.0839 |

El valor de *r* es 2.5 veces la cota de BICEP/Keck 2018 (*r* < 0.036 en 0.05 Mpc⁻¹) y 1.5 veces la de Planck con BK15 (*r* < 0.056 en 0.002 Mpc⁻¹). La primera no se cumple en ningún punto de la banda de *n*ₛ al 95 por ciento, así que el modelo queda excluido. El espectro exacto cambia *r* en +0.00008 y *n*ₛ en −0.0004: la conclusión no depende de la aproximación de slow-roll.

## Archivos

| Archivo | Contenido |
|---|---|
| [enunciado.pdf](enunciado.pdf) | Enunciado, del Dr. Raúl Henríquez Ortiz |
| [Parcial3_AV18012.pdf](Parcial3_AV18012.pdf) | Informe, tal como se entregó (24 páginas) |
| [Parcial3_AV18012.ipynb](Parcial3_AV18012.ipynb) | Código: escribe `cifras.tex` y las once figuras |
| `cifras.tex` | Las cifras de resultados que carga el informe |
| [comprobar_derivaciones.py](comprobar_derivaciones.py) | Comprobación simbólica con SymPy: 36 controles, tres de ellos con un error puesto a propósito |
| `datos/contornos_planck.npz` | Densidades en el plano *n*ₛ-*r* de Planck 2018, Planck con BK15 y Planck con BK18 y BAO |
| [preparar_contornos_planck.py](preparar_contornos_planck.py) | Cómo se obtuvieron esas densidades. Necesita `getdist`, las cadenas de Planck y los datos de BICEP/Keck, que no están aquí |

## Cómo se reproduce

Desde la raíz del repositorio; el cuaderno tarda unos 30 segundos:

```bash
.venv/bin/python parciales/parcial-3-inflacion-natural/comprobar_derivaciones.py
cd parciales/parcial-3-inflacion-natural
../../.venv/bin/jupyter nbconvert --to notebook --execute --inplace Parcial3_AV18012.ipynb
latexmk -pdf Parcial3_AV18012.tex
```
