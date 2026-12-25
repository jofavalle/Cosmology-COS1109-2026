# Tarea 1: física estadística y evolución térmica del Universo

Dieciséis ejercicios, numéricos y gráficos, que siguen al Universo desde el régimen relativista hasta la nucleosíntesis primordial. El enunciado está dentro del cuaderno. Entregada en agosto de 2026.

| Archivo | Contenido |
|---|---|
| [Tarea1_Cosmología.ipynb](Tarea1_Cosmología.ipynb) | Cuaderno resuelto, tal como se entregó |
| [firas_monopole_spec_v1.txt](firas_monopole_spec_v1.txt) | Espectro del monopolo del CMB medido por COBE/FIRAS (NASA/LAMBDA), que usa el ejercicio 6 |

## Resultados

| Ejercicio | Magnitud | Valor |
|---|---|---|
| 2 | Corrimiento al rojo de la igualdad materia-radiación | 3486 |
| 5 | Frecuencia del máximo del espectro del CMB a 2.7255 K | 160.23 GHz |
| 6 | Temperatura ajustada a los datos de COBE/FIRAS (error solo estadístico) | 2.725015 ± 0.000008 K |
| 9 | *g*⋆ antes y después de la aniquilación de pares | 10.75 y 3.36 |
| 11 | Temperatura de desacoplamiento de los neutrinos | 1.49 MeV |
| 12 | Temperatura actual de los neutrinos | 1.945 K |
| 14 | Edad del Universo cuando la temperatura era de 1 MeV | 0.74 s |
| 16 | Fracción de masa de helio-4 (valor observado: 0.245 ± 0.003) | 0.244 |

En el ejercicio 6, los residuos frente a 2.7255 K llegan a 23 sigmas porque los datos publicados se construyeron con un cuerpo negro de 2.725 K; frente a esa temperatura, χ²/gl = 1.17.

## Cómo se ejecuta

Se abre con `.venv/bin/jupyter lab` y se ejecuta entero en unos diez segundos. El archivo de FIRAS debe estar junto al cuaderno.
