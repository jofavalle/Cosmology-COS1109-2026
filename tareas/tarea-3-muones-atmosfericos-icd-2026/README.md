# Tarea 3: tasa de muones atmosféricos a dos altitudes

Trabajo de grupo, expuesto el 19 de noviembre de 2026 en el International Cosmic Day. Se midió la tasa de disparos de un detector de tipo CosmicWatch (MuNRa) en dos sitios de El Salvador, Tacachico y Santa Tecla, con el mismo aparato y el mismo montaje. El muón vive 2.197 µs en reposo: sin dilatación del tiempo, casi ninguno llegaría al suelo desde unos 15 km, y la tasa cambiaría mucho más con la altitud de lo que predice la relatividad.

**Autores:** José Francisco Argueta Valle ([jofavalle](https://github.com/jofavalle), AV18012), César Elías Peña Aparicio ([cesarp03](https://github.com/cesarp03), PA22006) y Andrés Alexander Rivera Zelaya ([aalexanderrz](https://github.com/aalexanderrz), RZ22004).

| Archivo | Contenido |
|---|---|
| [presentacion/Muones_Grupo_Argueta_Pena_Rivera.pdf](presentacion/Muones_Grupo_Argueta_Pena_Rivera.pdf) | Presentación: 26 láminas principales y 10 de respaldo |
| [analisis/analisis.py](analisis/analisis.py) | Validación de los datos, tasas, cociente, altitudes por presión y figuras de resultados |
| [analisis/figuras_teoria.py](analisis/figuras_teoria.py) | Cifras y figuras de la parte teórica |
| [enunciado.pdf](enunciado.pdf) | Enunciado, del Dr. Raúl Henríquez Ortiz |

## Resultados

| Magnitud | Tacachico | Santa Tecla |
|---|---|---|
| Duración usada | 14.0 h | 32.1 h |
| Eventos | 72 755 | 200 858 |
| Tasa, corregida por tiempo muerto | 1.587 ± 0.006 s⁻¹ | 1.917 ± 0.004 s⁻¹ |
| Presión media | 978.2 ± 1.0 hPa | 912.9 ± 1.0 hPa |
| Altitud, por presión | 307 ± 21 m | 911 ± 26 m |

- **Cociente de tasas:** 0.828 ± 0.004 (estadístico) ± 0.038 (dispersión entre horas en Tacachico), con un desnivel de 603 ± 28 m.
- **Predicciones para el cociente, solo con decaimiento:** 0.40 ± 0.02 sin dilatación del tiempo y 0.976 ± 0.001 con ella.
- **Por qué no basta para decidir:** solo entre 16 y 26 de cada 100 disparos son muones según el flujo esperado, y el cociente baja a 0.48 ± 0.01 al quedarse con los pulsos grandes. Separar los muones del fondo exige dos detectores en coincidencia.

De Tacachico se usan las horas 26 a 40: el resto de la toma tiene episodios de tasa anómala por un fallo mecánico del detector, que se analiza en [detector_fault.md](https://github.com/jofavalle/muon-flux-analysis/blob/main/docs/detector_fault.md).

## Cómo se reproduce

Los datos crudos (33 MB) están en [muon-flux-analysis](https://github.com/jofavalle/muon-flux-analysis) y se descargan junto a los scripts. `analisis.py` comprueba su suma SHA-256 y se detiene si no son los originales. Desde la raíz del repositorio:

```bash
cd tareas/tarea-3-muones-atmosfericos-icd-2026/analisis
URL=https://raw.githubusercontent.com/jofavalle/muon-flux-analysis/main/data/raw/altitude_2026
curl -fL -O $URL/tacachico -O $URL/santa-tecla.txt
../../../.venv/bin/python figuras_teoria.py
../../../.venv/bin/python analisis.py
cd ../presentacion && make
```

| Archivo de datos | SHA-256 |
|---|---|
| `tacachico` | `0e6d19ef771f526ea3496246dad9a70a8a8e8f7bafb217a77c8e89dfe9a67d3e` |
| `santa-tecla.txt` | `f255bfeb496e12f30fb2f2cc7b93cb78909ec5e07dfa91c1eac7fc413e35019c` |

Los scripts escriben `presentacion/cifras.tex`, `presentacion/cifras_datos.tex` y las figuras; las láminas toman de ahí todas las cifras calculadas. La presentación compila con TeX Live 2022 o posterior.

## Licencia

Código con [licencia MIT](LICENSE) y el resto con [CC BY 4.0](../../LICENSES/CC-BY-4.0.txt), a nombre de los tres autores. Quedan excluidos el enunciado y la fotografía `placa_superior.jpeg`, del Dr. Raúl Henríquez Ortiz; la figura 12 de Axani et al. (2025), CC BY-NC-ND 4.0; y el logo del International Cosmic Day (DESY).
