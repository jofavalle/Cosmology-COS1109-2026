# Parcial 1: crecimiento lineal de las perturbaciones de materia

Diez ejercicios que parten de la función *H*(*a*) de la Tarea 1 y comparan ΛCDM con un universo de Einstein-de Sitter. El enunciado está dentro del cuaderno, [Parcial_1_Cosmología_n.ipynb](Parcial_1_Cosmología_n.ipynb), que está tal como se entregó en agosto de 2026.

Los parámetros no se toman de tablas: salen de las tres densidades actuales de la Tarea 1 y de suponer un universo plano. Dan *H*₀ = 67.75 km/s/Mpc, Ω_m = 0.3155 y Ω_Λ = 0.6844.

## Resultados

| Ejercicio | Tema | Resultado |
|---|---|---|
| 1 | Derivada numérica de *H*(*a*) | error relativo máximo de 6.3 × 10⁻⁵ |
| 2 | Ecuación de δ(*a*) como sistema de primer orden | δ(1) = 7.10 × 10⁻³ con δ inicial de 10⁻⁵ |
| 3 | Comparación con Einstein-de Sitter | δ proporcional a *a*, con error de 3 × 10⁻¹³ |
| 4 | Factor de crecimiento *D*(*a*) y cociente con Einstein-de Sitter | *R*(1) = 0.7104 |
| 5 | Validez de la aproximación lineal | δ = 1 se alcanza en uno de cuatro casos en ΛCDM |
| 6 | Tasa de crecimiento *f* = d ln *D* / d ln *a* | *f*(1) = 0.5276 |
| 7 | Comienzo de la expansión acelerada | *a* = 0.6133, *z* = 0.6304 |
| 8 | Sensibilidad del crecimiento a Ω_m | *D*(1) de 448 a 966, con Ω_m de 0.1 a 1 |
| 9 | Crecimiento lineal y formación de estructuras | umbral de δ inicial de 1.41 × 10⁻³ |
| 10 | Edad del Universo | 13.71 Gyr, frente a 9.62 Gyr en Einstein-de Sitter |

El cuaderno lleva sus propios controles contra las soluciones analíticas que existen y contra la aproximación de Linder para *f*. No lee ningún archivo externo.
