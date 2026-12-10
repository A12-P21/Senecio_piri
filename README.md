# Senecio inaequidens en el Pirineo Catalán

Autómata celular que simula la expansión de *Senecio inaequidens* durante 10 años y compara tres estrategias de eliminación manual (aleatoria, por carreteras y por uso del suelo) con distintas frecuencias de tratamiento.

- **Autores:** Stijn Buelens, Cèlia González, Albert Puerta
- **Asignatura:** Estadística i Modelització ambiental

## Qué hace el modelo

Cada celda de la malla (500 m) está ocupada (1) o vacía (0). Cada año:

- **Celda vacía → colonización:** `P = S · [1 − (1 − a)^Y · (1 − R)]`, con `R = b · exp(−D/c)`.
- **Celda ocupada → extinción:** `E = e · (1 − S)`.
- **Con gestión**, la celda ocupada sobrevive con probabilidad `(1 − E) · (1 − η · m)`.

| Símbolo | Significado |
|---|---|
| `S` | Idoneidad del uso del suelo (0-1) |
| `Y` | Número de vecinos ocupados (8 vecinos, Moore) |
| `D` | Distancia (km) a la carretera o núcleo urbano más cercano |
| `a` | Propagación local, por cada vecino ocupado |
| `b`, `c` | Propagación por carreteras: probabilidad máxima y distancia característica del decaimiento (km) |
| `e` | Extinción máxima (cuando `S = 0`) |
| `η` | Eficacia del tratamiento (1 = elimina toda la población de la celda) |
| `m` | 1 si la celda se trata ese año, 0 si no |

**Regla de gestión:** en cada año de tratamiento se trata el `p_trat` (50 %) de las celdas ocupadas en ese momento. La estrategia decide *cuáles*:

- **A. Random:** celdas ocupadas al azar.
- **B. Roads:** las ocupadas más cercanas a carreteras y núcleos (menor `D`).
- **C. Land use:** las ocupadas con mayor idoneidad `S`.

El número de celdas tratadas **no es fijo**: depende de cuántas haya ocupadas. Por eso el esfuerzo total difiere entre estrategias (columna `celdas_tratadas` de `out/resumen_escenarios.csv`).

## Área de estudio

Rectángulo en WGS84: longitud 1.70 a 2.40, latitud 42.00 a 42.30. Se proyecta a EPSG:25831 (ETRS89 / UTM 31N). 


## Datos de entrada

Van en la carpeta `data/`

| Archivo | Contenido | Fuente |
|---|---|---|
| `data/occ_sene_piri.csv` | Registros de presencia de *S. inaequidens* | GBIF, descarga del 11/11/2026. DOI: <https://doi.org/10.15468/dl.jvkzbc> |
| `data/cobertes_sol_2024.tif` | Mapa de usos del suelo 2024, 41 clases, EPSG:25831 | ICGC. 
https://www.icgc.cat/es/Geoinformacion-y-mapas/Mapas/Mapa-de-cubiertas-del-suelo-de-Cataluna
https://creativecommons.org/licenses/by/4.0/


## Estructura del proyecto

```
senecio_piri/
├── senecio_piri.Rproj
├── base_model_sene_1_3.R        # script principal
├── README.md
├── data/                        # datos de entrada y caché (no se sube a GitHub)
│   ├── occ_sene_piri.csv
│   ├── cobertes_sol_2024.tif
│   └── S_d_500m.rds             # caché de S y D (se genera sola)
└── out/                         # resultados (se generan al ejecutar)
    ├── fig/                     # gráficos PNG
    ├── tif/                     # mapas GeoTIFF
    └── *.csv, sessionInfo.txt
```
## Cómo ejecutarlo

1. Descomprime o clona el proyecto en una carpeta normal, sin tildes ni espacios en la ruta y fuera de carpetas sincronizadas.
2. Abre `senecio_piri.Rproj` en RStudio, no el script suelto, para que las rutas relativas funcionen.
3. Abre `base_model_sene_1_3.R` y ejecútalo entero (*Source*).
4. La primera vez calcula S y D, que es lento, y guarda el resultado en `data/S_d_500m.rds`. Las siguientes ejecuciones usan la caché mientras no cambien el área, los grupos o los valores de `S_grupo`.


## Resultados

| Ubicación | Contenido |
|---|---|
| `out/resumen_escenarios.csv` | Ocupación final, reducción (%) y celdas tratadas de cada escenario |
| `out/trayectorias.csv` | Ocupación por año: media y banda 5-95 % |
| `out/parametros.csv` | Parámetros usados, para reproducir el análisis |
| `out/sessionInfo.txt` | Versiones de R y paquetes |
| `out/fig/` | Gráficos PNG: trayectorias y coste-efectividad |
| `out/tif/` | GeoTIFF en EPSG:25831: presencia inicial, idoneidad `S`, distancia `D`, probabilidad de presencia final y nº medio de tratamientos por escenario |



