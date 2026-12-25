# Cosmología (COS1109) - Portafolio del curso

[English](README.md) | Español

Trabajo realizado en el curso **COS1109 (Cosmología)**, Escuela de Física, Facultad de Ciencias Naturales y Matemática, Universidad de El Salvador, Ciclo II de 2026, impartido por el Dr. Raúl Henríquez Ortiz. Libro de referencia principal: Dodelson y Schmidt, *Modern Cosmology* (2.ª ed., Academic Press, 2020).

El repositorio reúne las tres tareas y los tres exámenes parciales del curso, tal como se entregaron, y unos apuntes desarrollados sobre la ecuación de Boltzmann. Abarca la **historia térmica del Universo, el crecimiento lineal de estructuras, las ecuaciones de Boltzmann con CLASS, la teoría de perturbaciones cosmológicas y la inflación**, además de una medición de campo de la tasa de muones atmosféricos a dos altitudes. Cada derivación larga tiene una comprobación independiente, numérica o simbólica, que se ejecuta con una sola orden.

Todo es trabajo individual de [jofavalle](https://github.com/jofavalle), salvo la tercera tarea, que es de grupo.

## Contenido

| Trabajo | Tema | Resultados principales |
|---|---|---|
| [Tarea 1](tareas/tarea-1-historia-termica/) | Historia térmica, del plasma relativista a la nucleosíntesis primordial (16 ejercicios) | Espectro de COBE/FIRAS ajustado con *T* = 2.7250 K (χ²/gl = 1.17); desacoplamiento de los neutrinos en 1.49 MeV; fracción de masa de helio *Y*ₚ = 0.244 |
| [Parcial 1](parciales/parcial-1-crecimiento-de-perturbaciones/) | Crecimiento lineal de las perturbaciones de materia en ΛCDM y en Einstein-de Sitter | Crecimiento reducido a 0.710 del valor de Einstein-de Sitter; tasa de crecimiento *f*(1) = 0.528; la aceleración empieza en *z* = 0.63; edad de 13.71 Gyr |
| [Tarea 2](tareas/tarea-2-fondo-y-boltzmann-class/) | Cosmología de fondo y ecuaciones de Boltzmann, resueltas en Python y comparadas con CLASS | *H*(*z*) igual a la de CLASS en 7 partes en 10¹⁶; horizonte de sonido de 144.55 Mpc; escala acústica ℓ_A = 302.0 |
| [Parcial 2](parciales/parcial-2-geometria-sector-escalar/) | Geometría del sector escalar: símbolos de Christoffel y tensor de Ricci a primer orden, a mano | *R*ᵢⱼ en el gauge newtoniano conforme, comprobado con SymPy (27 controles) |
| [Tarea 3](tareas/tarea-3-muones-atmosfericos-icd-2026/) (de grupo) | Tasa de muones atmosféricos a dos altitudes con un detector de tipo CosmicWatch, expuesta en el International Cosmic Day 2026 | Cociente de tasas de 0.828 ± 0.004 (estadístico) ± 0.038 (sistemático) con un desnivel de 603 ± 28 m, y un análisis de por qué un solo detector no basta para decidir la prueba de la dilatación del tiempo |
| [Parcial 3](parciales/parcial-3-inflacion-natural/) | Inflación natural frente a Planck 2018 y BICEP/Keck 2018, con el espectro exacto de Mukhanov-Sasaki | Solución autoconsistente con *f* = 8.95 *M*_P, *N* = 59.1 y *r* = 0.090, excluida por BICEP/Keck 2018 (*r* < 0.036) |
| [Apuntes](apuntes/) | Ecuación de Boltzmann para los fotones (con dispersión de Compton y oscilaciones acústicas) y para la materia oscura fría | 53 pasos y 67 ecuaciones numeradas, con cuatro comprobaciones numéricas |

## Tarea de grupo

La Tarea 3 la realizaron tres estudiantes:

| Estudiante | Usuario de GitHub | Código universitario |
|---|---|---|
| José Francisco Argueta Valle | [jofavalle](https://github.com/jofavalle) | AV18012 |
| César Elías Peña Aparicio | [cesarp03](https://github.com/cesarp03) | PA22006 |
| Andrés Alexander Rivera Zelaya | [aalexanderrz](https://github.com/aalexanderrz) | RZ22004 |

Los datos crudos y un análisis más completo de la campaña están en [muon-flux-analysis](https://github.com/jofavalle/muon-flux-analysis).

## Estructura del repositorio

| Ruta | Contenido |
|---|---|
| [tareas/](tareas/) | Las tres tareas |
| [parciales/](parciales/) | Los tres exámenes parciales: soluciones, informes, código y enunciados |
| [apuntes/](apuntes/) | Apuntes sobre la ecuación de Boltzmann, en LaTeX, con sus comprobaciones |
| [referencias/](referencias/) | Programa del curso |
| [verificar.py](verificar.py) | Corre todas las comprobaciones y confirma que los cuadernos están ejecutados enteros |

Cada carpeta tiene un README corto con lo que se pedía, los resultados y cómo se ejecuta.

## Habilidades técnicas demostradas

- **Teoría de perturbaciones cosmológicas:** símbolos de Christoffel y tensor de Ricci a primer orden, momentos de la ecuación de Boltzmann, acoplamiento fuerte, solución WKB del oscilador fotón-barión.
- **Métodos numéricos:** ecuaciones diferenciales ordinarias con integradores adaptativos, cuadratura, búsqueda de raíces, ajuste por mínimos cuadrados, estudios de convergencia.
- **CLASS:** fondo, termodinámica, funciones de transferencia de las perturbaciones y espectros de potencias del CMB desde su interfaz de Python.
- **Cálculo simbólico:** verificación independiente de derivaciones analíticas con SymPy, con controles negativos que deben fallar.
- **Inflación:** aproximación de slow-roll y dinámica exacta del fondo, ecuación de Mukhanov-Sasaki, comparación con los contornos publicados.
- **Análisis de datos experimentales:** validación de los archivos crudos del detector, corrección por tiempo muerto, estadística de Poisson, incertidumbres estadísticas y sistemáticas.
- **Redacción científica:** informes y presentaciones en LaTeX cuyos resultados numéricos se cargan de archivos que genera el código.

## Cómo ejecutar el código

Probado en Linux con Python 3.13 y las versiones fijadas en [requirements.txt](requirements.txt), que reproducen las de Google Colab en octubre de 2026. CLASS se compila durante la instalación, así que hacen falta `gcc` y `make`. Con [uv](https://docs.astral.sh/uv/):

```bash
uv venv --seed --python 3.13 .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python verificar.py        # unos 15 segundos
.venv/bin/jupyter lab
```

`verificar.py` corre en paralelo los seis `comprobar_*.py` y sale con código 1 si alguna comprobación falla.

## Licencia

- **Código** (los archivos `.py` y las celdas de código de los cuadernos): [licencia MIT](LICENSE).
- **Todo lo demás** (textos, informes, presentaciones y figuras): [Creative Commons Atribución 4.0 Internacional (CC BY 4.0)](LICENSES/CC-BY-4.0.txt).
- **La Tarea 3** lleva las mismas dos licencias, con sus tres autores como [titulares](tareas/tarea-3-muones-atmosfericos-icd-2026/LICENSE).
- **Quedan excluidos**, porque son de terceros y se incluyen solo como contexto y con su atribución. Vale también donde aparecen dentro de las presentaciones, los informes y los cuadernos:
  - del docente del curso, el Dr. Raúl Henríquez Ortiz: los archivos `enunciado.pdf`, las celdas de enunciado y el código de plantilla de los cuadernos, el [programa](referencias/programa_cos1109.pdf) y la fotografía [placa_superior.jpeg](tareas/tarea-3-muones-atmosfericos-icd-2026/presentacion/figures/placa_superior.jpeg);
  - [axani2025_fig12.png](tareas/tarea-3-muones-atmosfericos-icd-2026/presentacion/figures/axani2025_fig12.png): figura 12 de Axani et al. (2025), [arXiv:2508.12111](https://arxiv.org/abs/2508.12111), CC BY-NC-ND 4.0;
  - [icd.png](tareas/tarea-3-muones-atmosfericos-icd-2026/presentacion/figures/icd.png): logo del International Cosmic Day (DESY);
  - [firas_monopole_spec_v1.txt](tareas/tarea-1-historia-termica/firas_monopole_spec_v1.txt): datos de COBE/FIRAS, NASA/LAMBDA;
  - [contornos_planck.npz](parciales/parcial-3-inflacion-natural/datos/contornos_planck.npz): densidades derivadas de las cadenas públicas de Planck 2018 y de los datos publicados por BICEP/Keck 2018.
