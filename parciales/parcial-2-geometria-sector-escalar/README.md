# Parcial 2: geometría del sector escalar

Examen para casa de 24 horas, resuelto a mano y entregado el 21 de octubre de 2026. Pide deducir, a primer orden en las perturbaciones y en el gauge newtoniano conforme, la geometría de un universo de Friedmann perturbado. Son los ejercicios 6.4 y 6.5 de Dodelson y Schmidt, *Modern Cosmology* (2.ª ed., 2020).

| Problema | Qué se deduce |
|---|---|
| 1 | La métrica inversa y los símbolos de Christoffel Γⁱ₀₀, Γⁱ₀ⱼ y Γⁱⱼₖ |
| 2 | Los símbolos Γ⁰ que hacen falta y el tensor de Ricci *R*ᵢⱼ, con el orden cero separado del primero |

| Archivo | Contenido |
|---|---|
| [enunciado.pdf](enunciado.pdf) | Enunciado, del Dr. Raúl Henríquez Ortiz |
| [Parcial2_AV18012.pdf](Parcial2_AV18012.pdf) | Solución a mano, tal como se entregó (10 páginas) |
| [desarrollo.pdf](desarrollo.pdf) | El mismo desarrollo en LaTeX, paso a paso, con la comparación final con la ec. (6.27) del libro (12 páginas) |
| [comprobar_geometria.py](comprobar_geometria.py) | Comprobación simbólica con SymPy |

El comprobador calcula la métrica, los símbolos de Christoffel y *R*ᵢⱼ exactos, los trunca a primer orden y los compara con cada resultado intermedio del desarrollo. Son 27 controles, dos de ellos con un error puesto a propósito, que tienen que fallar. Incluye los límites de De Sitter y de Schwarzschild débil. Desde la raíz del repositorio:

```bash
.venv/bin/python parciales/parcial-2-geometria-sector-escalar/comprobar_geometria.py
```
