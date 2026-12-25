# Tarea 2: cosmología de fondo y ecuaciones de Boltzmann con CLASS

Dos prácticas con el código [CLASS](https://github.com/lesgourg/class_public). En cada ejercicio, la solución propia se programa en Python y se compara con la del código. El enunciado está dentro de los cuadernos. Entregada en octubre de 2026.

| Archivo | Contenido |
|---|---|
| [practica0_CLASS.ipynb](practica0_CLASS.ipynb) | Fondo: ecuación de Friedmann, épocas de igualdad, edad y tiempo conforme, distancias, energía oscura con *w*₀ y *w*ₐ |
| [practica1_CLASS.ipynb](practica1_CLASS.ipynb) | Perturbaciones: visibilidad y horizonte de sonido, materia oscura fría, bariones con arrastre de Compton, oscilador fotón-barión y picos acústicos, con tres derivaciones en LaTeX |

## Resultados

| Magnitud | Solución propia | CLASS |
|---|---|---|
| *H*(*z*), error relativo máximo | 6.7 × 10⁻¹⁶ | referencia |
| Igualdad materia-radiación | *z* = 3402.9 | 3402.9 |
| Edad del Universo | 13.8140 Gyr | 13.8140 Gyr |
| Máximo de la función de visibilidad | *z* = 1089.0 | 1088.8 |
| Horizonte de sonido en la recombinación | 144.55 Mpc | 144.55 Mpc |
| δ de la materia oscura hoy, error relativo (tres valores de *k*) | de 0.007 a 0.11 por ciento | referencia |

La escala acústica es ℓ_A = 302.0, y los tres primeros picos de CLASS están en ℓ = 221, 537 y 816. El corrimiento respecto a *n* ℓ_A se discute en el ejercicio 5 de la práctica 1.

## Cómo se ejecuta

Los cuadernos corren en Google Colab, donde la primera celda instala CLASS, o en local con el entorno de `requirements.txt`, que ya lo incluye.
