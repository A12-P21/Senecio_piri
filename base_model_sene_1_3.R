#######################################################################################
#  Senecio inaequidens en el Pirineo Catalán
#  Autómata celular con gestión: tratamiento proporcional a las celdas ocupadas   
#######################################################################################
#  Estructura del script:
#    0. Paquetes y reproducibilidad     4. Gestión (qué celdas se tratan)
#    1. Parámetros                      5. Simulación (año a año y réplicas)
#    2. Datos (malla, presencia, S, D)  6. Escenarios (sin gestión + 3 estrategias x 5 frecuencias)
#    3. Modelo (reglas de transición)   7. Resultados (tablas, gráficos, GeoTIFF)
#
#  Trabajar siempre dentro del proyecto "senecio_piri".
#  Entradas : data/occ_sene_piri.csv (GBIF) y data/cobertes_sol_2024.tif (ICGC, clases 1-41).
#  Salidas  : out/*.csv, out/fig/*.png, out/tif/*.tif, out/parametros.csv, out/sessionInfo.txt.
#######################################################################################


# 0. Paquetes y reproducibilidad ------------------------------------------

pkgs  <- c("terra", "ggplot2", "readr")                  # paquetes: terra (ráster), ggplot2 (gráficos), readr (leer CSV)
falta <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]  # paquetes de la lista que R no puede cargar
if (length(falta)) install.packages(falta)               # instala solo los que faltan
invisible(lapply(pkgs, library, character.only = TRUE))  # carga todos los paquetes (invisible: no imprime nada)

set.seed(123)                                            # semilla fija: ejecutar el script entero da siempre los mismos resultados
message("Directorio de trabajo: ", getwd(), "  (debe ser el proyecto senecio_piri)")   # avisa de dónde se trabaja
for (d in c("data", "out/fig", "out/tif")) dir.create(d, showWarnings = FALSE, recursive = TRUE)   # crea las carpetas si no existen

# 1. Parámetros -----------------------------------------------------------

size_cel <- 500        # tamaño de celda del modelo (m)
maxIter  <- 10         # años simulados por corrida (usar 20 para el segundo horizonte de la presentación)
nrep     <- 30         # réplicas de cada escenario (el modelo es estocástico; para publicar se recomiendan >= 100)

# Parámetros del modelo 
par_mod <- list(a = 0.6,    # propagación local: probabilidad por cada vecino ocupado (0-1)
                b = 0.0625, # propagación por carreteras/núcleos: probabilidad máxima de llegada (0-1)
                c = 0.1,    # distancia característica del decaimiento exponencial de b (km)
                e = 0.05)    # extinción máxima, cuando la idoneidad es 0 (0-1)

# Idoneidad de cada grupo de usos del suelo, de 0 a 1 (óptimo):
S_grupo <- c(cultivos         = 0.5,    # campos de cultivo
             prados           = 0.8,    # prados y pastos
             matorral         = 0.4,    # matorral
             bosque_denso     = 0.1,   # bosque denso (la especie lo evita)
             bosque_claro     = 0.3,    # bosque claro
             suelo_perturbado = 0.9,    # suelo desnudo o perturbado (hábitat típico)
             roca_nieve       = 0,      # roca, nieve y hielo
             urbano           = 0,      # zonas urbanas
             agua_humedal     = 0,      # agua y humedales (no colonizable)
             infraestructura  = 0.8)    # carreteras y ferrocarril (taludes y cunetas)

# Gestión
eta         <- 1       # eficacia del tratamiento (1 = elimina toda la población de la celda; <1 = parcial)
inicio      <- 1       # primer año en que se trata
frecuencias <- 1:5     # se trata cada 1, 2, 3, 4 y 5 años
p_trat      <- 0.5     # fracción de las celdas OCUPADAS que se trata cada año de tratamiento 

# Estrategias: clave interna, nombre en gráficos, nombre corto para archivos y color
estr <- data.frame(clave  = c("aleatoria", "carreteras", "suelo"),        # claves usadas en el código
                   nombre = c("A. Random",  "B. Roads",   "C. Land use"), # nombres que aparecen en tablas y gráficos
                   slug   = c("random",     "roads",      "landuse"),     # nombres cortos para los archivos
                   color  = c("#7f7f7f",    "#1f77b4",    "#2ca02c"))     # color de cada estrategia
colores <- c(setNames(estr$color, estr$nombre), "No management" = "black")   # paleta con nombre: estrategias + referencia sin gestión

stopifnot(all(unlist(par_mod[c("a", "b", "e")]) >= 0),    # a, b y e son probabilidades: no pueden ser negativas
          all(unlist(par_mod[c("a", "b", "e")]) <= 1),    # ni mayores que 1
          par_mod$c > 0,                                  # la distancia característica debe ser positiva
          eta >= 0, eta <= 1,                             # la eficacia es una probabilidad
          p_trat > 0, p_trat <= 1,                        # la fracción tratada está entre 0 (excluido) y 1
          all(S_grupo >= 0 & S_grupo <= 1),               # las idoneidades están entre 0 y 1
          inicio >= 1, all(frecuencias >= 1))             # el primer año y las frecuencias son enteros >= 1

# Área de estudio: rectángulo en grados (WGS84)
xmin <- 1.7;  xmax <- 2.40;  ymin <- 42.00;  ymax <- 42.30   # límites oeste, este, sur y norte


# 2. Datos ----------------------------------------------------------------

# 2.1 Malla de celdas -------------------------------------------------------
# El rectángulo se pasa a UTM 31N (EPSG:25831) y se ajusta a múltiplos del tamaño de celda.

e_utm <- unname(as.vector(ext(project(as.polygons(ext(xmin, xmax, ymin, ymax), crs = "EPSG:4326"), "EPSG:25831"))))  # extensión en UTM: xmin, xmax, ymin, ymax
ext_ajust <- ext(floor(e_utm[1]   / size_cel) * size_cel,     # xmin redondeado hacia abajo a un múltiplo de la celda
                 ceiling(e_utm[2] / size_cel) * size_cel,     # xmax redondeado hacia arriba
                 floor(e_utm[3]   / size_cel) * size_cel,     # ymin redondeado hacia abajo
                 ceiling(e_utm[4] / size_cel) * size_cel)     # ymax redondeado hacia arriba
r_base <- rast(ext_ajust, resolution = size_cel, crs = "EPSG:25831")   # ráster vacío que define la malla del modelo

# 2.2 Presencia inicial: celdas con al menos un registro de GBIF ------------

cols_xy <- c("decimalLongitude", "decimalLatitude")                    # únicas columnas necesarias del CSV
occ <- read_delim("data/occ_sene_piri.csv", quote = "",                # lee el CSV sin interpretar comillas (evita avisos con GBIF)
                  col_select = all_of(cols_xy), show_col_types = FALSE)   # y solo las dos columnas de coordenadas
occ <- as.data.frame(occ[complete.cases(occ), ])                       # descarta registros sin coordenadas
message("Registros con coordenadas: ", nrow(occ))                      # informa de cuántos registros se usan

pres_vect <- project(vect(occ, geom = cols_xy, crs = "EPSG:4326"), "EPSG:25831")   # puntos de GBIF en UTM
pres_rast <- rasterize(pres_vect, r_base, field = 1L, background = 0)   # 1 = celda con algún registro, 0 = sin registros

mat <- as.matrix(pres_rast, wide = TRUE)                               # matriz de presencia inicial x(0)
storage.mode(mat) <- "integer"                                         # enteros: ocupa menos y la suma de vecinos es exacta

writeVector(                                          # Guarda un objeto vectorial en un archivo
  as.polygons(ext_ajust, crs = "EPSG:25831"),         # Convierte la extensión ajustada en un polígono en UTM 31N
  "out/study_area.gpkg",                              # Ruta y nombre del archivo GeoPackage de salida
  overwrite = TRUE                                   # Sobrescribe el archivo si ya existe
)

writeRaster(                                         # Guarda un objeto ráster en un archivo
  pres_rast,                                         # Ráster de presencia inicial (1 = presencia, 0 = sin registros)
  "out/pres_rast.tif",                                # Ruta y nombre del archivo GeoTIFF de salida
  overwrite = TRUE                                   # Sobrescribe el archivo si ya existe
)

# 2.3 Idoneidad S (uso del suelo) y distancia D (km a carreteras) -----------
# A partir de cobertes_sol_2024.tif (ICGC, clases 1-41). El cálculo es lento: se guarda en
# data/S_d_<size_cel>m.rds y se recalcula solo si cambia el área, S_grupo, los grupos o res_aux.

grupos <- list(                                         # clases del ICGC (1-41) agrupadas por tipo de hábitat
  cultivos         = c(1, 2, 3, 4, 5, 6),               # cultivos
  prados           = 14,                                # prados
  matorral         = 10,                                # matorral
  bosque_denso     = c(7, 8, 9, 15),                    # bosque denso
  bosque_claro     = c(11, 12, 13),                     # bosque claro
  suelo_perturbado = c(16, 17, 29, 30, 32),             # suelo desnudo o perturbado
  roca_nieve       = 18,                                # roca y nieve
  urbano           = 21:28,                             # zonas urbanas
  agua_humedal     = c(20, 36, 37, 38, 39, 40),         # agua y humedales
  infraestructura  = c(31, 34)                          # carreteras (31) y ferrocarril (34): solo afecta a S
)

incluir_nucleos <- TRUE   # TRUE: D mide también la distancia a núcleos urbanos 
res_aux         <- 25     # resolución auxiliar (m) a la que se agrega el ráster de usos

cache_key <- list(size_cel = size_cel, ext = unname(as.vector(ext_ajust)), res_aux = res_aux,   # todo lo que, si cambia, invalida la caché
                  S_grupo = S_grupo, grupos = grupos, incluir_nucleos = incluir_nucleos)
f_cache <- paste0("data/S_d_", size_cel, "m.rds")                      # archivo de caché "data/S_d_500m.rds"
tmp     <- if (file.exists(f_cache)) readRDS(f_cache) else NULL        # lee la caché si existe

if (!is.null(tmp) && identical(tmp$key, cache_key)) {                  # caché válida: mismos ajustes que ahora
  message("Usando caché: ", f_cache)                                   # avisa de que no se recalcula
  S <- tmp$S; D <- tmp$D                                               # recupera idoneidad y distancia
} else {                                                               # caché ausente o desactualizada: se calcula
  message("Calculando S y D (lento; se guardará en ", f_cache, ")")    # avisa de que será lento

  lc <- rast("data/cobertes_sol_2024.tif")                             # Abre el ráster original
  if (!same.crs(lc, r_base))                                           # Comprueba que ambos CRS coinciden
    stop("Los sistemas de coordenadas no coinciden")
  lc <- crop(lc, ext(r_base))                                          # Recorta el ráster

  fact_aux <- max(1, round(res_aux / res(lc)[1]))                      # factor de agregación para llegar a ~res_aux m
  message("Resolución del ráster de usos: ", res(lc)[1], " m -> se agrega x", fact_aux)   # informa de la agregación

  lc_aux <- aggregate(lc, fact = fact_aux, fun = "modal")              # clase dominante en cada bloque (rápido), usa la moda 
  vals   <- na.omit(unique(lc_aux)[, 1])                               # clases presentes en la zona
  fuera <- vals[vals > 41 | vals < 1]                                  # valores que no son clases 1-41 (relleno, sin dato...)
  if (length(fuera))                                                   # si los hay, no se para: quedan con S = 0 (others = 0)
    message("Valores fuera de las clases 1-41 (S = 0): ", paste(sort(fuera), collapse = ", "),
            " | ", round(100 * mean(values(lc_aux)[, 1] %in% fuera, na.rm = TRUE), 2), "% de los bloques")

  tab <- data.frame(idx = unname(unlist(grupos)),                      # tabla clase -> idoneidad: clase del ICGC
                    S   = rep(S_grupo[names(grupos)], lengths(grupos)))   # idoneidad de su grupo, repetida por clase
  sin_grupo <- setdiff(vals, tab$idx)                                  # clases presentes que no están en ningún grupo
  if (length(sin_grupo))                                               # si las hay...
    message("Clases presentes que no están en ningún grupo (S = 0): ", paste(sort(sin_grupo), collapse = ", "))   # ...se avisa

  inf_idx <- c(31, if (incluir_nucleos) c(21, 22, 23, 27))             # clases de las que se mide la distancia
  inf_aux <- aggregate(lc %in% inf_idx, fact = fact_aux, fun = "max")  # 1 si el bloque contiene alguna de esas clases
  if (!isTRUE(global(inf_aux, "max", na.rm = TRUE)[1, 1] == 1))        # debe haber al menos una celda de carretera/núcleo
    stop("No hay celdas de carretera/núcleo en la zona: revisa las clases o el ráster")   # si no, se detiene
  D <- as.matrix(distance(r_base, as.points(classify(inf_aux, cbind(0, NA)))), wide = TRUE) / 1000   # distancia (km) a la más cercana

  S <- as.matrix(project(classify(lc_aux, cbind(tab$idx, tab$S), others = 0), r_base,   # cada clase -> su idoneidad (resto = 0)
                         method = "average"), wide = TRUE)             # y media en cada celda del modelo
  S[is.na(S)] <- 0                                                     # sin dato = no colonizable

  saveRDS(list(S = S, D = D, key = cache_key), f_cache)                # guarda S, D y la clave para la próxima ejecución
}                                                                      # fin del bloque de caché

stopifnot(identical(dim(S), dim(mat)), identical(dim(D), dim(mat)),    # las tres matrices deben tener la misma forma
          !anyNA(S), !anyNA(D), all(S >= 0 & S <= 1))                  # sin NA y con S entre 0 y 1
message("Celdas: ", length(mat), " | ocupadas al inicio: ", sum(mat))  # resumen de la malla y de la presencia inicial

# 3. Modelo ---------------------------------------------------------------
#   Celda vacía (colonización):  Pc  = S * [ 1 - (1 - a)^Y * (1 - b * exp(-D/c)) ]
#   Celda ocupada (extinción):   Pex = e * (1 - S)
#   Con gestión, la celda ocupada sobrevive con probabilidad (1 - Pex) * (1 - eta * M)
#   S = idoneidad, Y = vecinos ocupados (0-8), D = distancia a carreteras (km),
#   eta = eficacia del tratamiento, M = 1 si la celda se trata (0 si no).

R_car <- par_mod$b * exp(-D / par_mod$c)                # R: probabilidad de llegada por carreteras (fija en toda la simulación)
capas <- list(S    = S,                                 # idoneidad
              noR  = 1 - R_car,                         # complemento de R, precalculado para no repetirlo cada año
              sob0 = 1 - par_mod$e * (1 - S))           # supervivencia natural (1 - Pex), precalculada

vecinos <- function(x) {                                # cuenta los 8 vecinos ocupados de cada celda, sin bucles
  nr <- nrow(x); nc <- ncol(x)                          # filas y columnas de la matriz
  pad <- matrix(0L, nr + 2, nc + 2)                     # matriz con un borde de ceros (fuera del área no hay vecinos)
  pad[2:(nr + 1), 2:(nc + 1)] <- x                      # coloca el estado dentro del borde
  i0 <- 1:nr; i1 <- 2:(nr + 1); i2 <- 3:(nr + 2)        # filas: arriba, centro y abajo
  j0 <- 1:nc; j1 <- 2:(nc + 1); j2 <- 3:(nc + 2)        # columnas: izquierda, centro y derecha
  pad[i0, j0] + pad[i0, j1] + pad[i0, j2] +             # vecinos de la fila superior
  pad[i1, j0]               + pad[i1, j2] +             # vecinos izquierdo y derecho (la celda central no cuenta)
  pad[i2, j0] + pad[i2, j1] + pad[i2, j2]               # vecinos de la fila inferior
}                                                       # fin de vecinos()

paso_anual <- function(x, y, M, capas, a, n) {          # un año: x = estado, y = vecinos, M = tratadas, n = eficacia
  pc  <- capas$S * (1 - (1 - a)^y * capas$noR)          # probabilidad de colonización (se usa en celdas vacías)
  sob <- capas$sob0 * (1 - n * M)                       # probabilidad de sobrevivir (se usa en celdas ocupadas)
  p   <- pc + x * (sob - pc)                            # x = 0 -> pc ; x = 1 -> sob (sin subíndices, más rápido)
  (runif(length(p)) < p) * 1L                           # sorteo de cada celda y actualización síncrona (0/1)
}                                                       # fin de paso_anual()


# 4. Gestión --------------------------------------------------------------
# Cada año de tratamiento se trata una fracción p_trat de las celdas OCUPADAS en ese momento
# (redondeada hacia arriba), empezando por las de mayor puntuación; los empates se rompen al azar.
# Todas las estrategias aplican la misma regla, pero el nº de celdas tratadas depende de cuántas
# haya ocupadas, así que el esfuerzo total puede diferir entre estrategias (ver `celdas_tratadas`).
# Solo cambia DÓNDE se trata:
#   aleatoria: todas puntúan igual | carreteras: puntúa más la menor D | suelo: puntúa más la mayor S

M0     <- matrix(0L, nrow(mat), ncol(mat))              # matriz sin tratamiento (todo ceros)
puntos <- list(carreteras = -D, suelo = S)              # puntuación de cada celda según la estrategia (mayor = antes)

matriz_trat <- function(clave, U) {                     # matriz de celdas tratadas según la estrategia y el estado actual U
  M <- M0                                               # parte de una matriz vacía
  if (clave == "ninguna") return(M)                     # sin gestión: no se trata nada
  idx <- which(U == 1L)                                 # posiciones de las celdas ocupadas
  if (!length(idx)) return(M)                           # si no queda ninguna ocupada, no hay nada que tratar
  pt <- if (clave == "aleatoria") numeric(length(idx)) else puntos[[clave]][idx]   # puntuación de las ocupadas (iguales si es aleatoria)
  if (is.null(pt)) stop("Estrategia desconocida: ", clave)   # protege contra claves mal escritas
  M[idx[order(-pt, runif(length(idx)))][seq_len(ceiling(p_trat * length(idx)))]] <- 1L   # elige la fracción p_trat de ocupadas con mejor puntuación (mínimo 1)
  M                                                     # devuelve la matriz de tratamiento
}                                                       # fin de matriz_trat()

# 5. Simulación -----------------------------------------------------------

simular <- function(clave = "ninguna", cada = 1) {      # una réplica de maxIter años
  a_trat <- if (inicio > maxIter) integer(0) else seq(inicio, maxIter, by = cada)   # años en los que se trata
  U    <- mat                                           # estado inicial
  ocup <- numeric(maxIter + 1)                          # proporción de celdas ocupadas en cada año (incluye el año 0)
  ocup[1] <- mean(U)                                    # ocupación inicial
  trat <- M0 * 1                                        # nº de veces que se trata cada celda (acumulado)

  for (j in seq_len(maxIter)) {                         # bucle sobre los años
    Mj   <- if (j %in% a_trat) matriz_trat(clave, U) else M0   # ¿se trata este año?
    U    <- paso_anual(U, vecinos(U), Mj, capas, par_mod$a, eta)   # pasa al año siguiente
    trat <- trat + Mj                                   # acumula las celdas tratadas
    ocup[j + 1] <- mean(U)                              # guarda la ocupación del nuevo año
  }                                                     # fin del bucle de años
  list(U = U, ocup = ocup, trat = trat)                 # estado final, trayectoria y mapa de tratamientos
}                                                       # fin de simular()

repetir <- function(clave = "ninguna", cada = 1) {      # repite la simulación nrep veces (el modelo es aleatorio)
  ocup  <- matrix(0, maxIter + 1, nrep)                 # trayectorias: una fila por año, una columna por réplica
  p_fin <- trat <- matrix(0, nrow(mat), ncol(mat))      # acumuladores de los mapas finales y de tratamientos
  for (r in seq_len(nrep)) {                            # bucle sobre las réplicas
    s <- simular(clave, cada)                           # ejecuta una réplica
    ocup[, r] <- s$ocup                                 # guarda su trayectoria
    p_fin <- p_fin + s$U                                # suma su mapa final (0/1)
    trat  <- trat + s$trat                              # suma su mapa de tratamientos
  }                                                     # fin del bucle de réplicas
  list(ocup  = ocup,                                    # trayectorias de todas las réplicas
       p_fin = p_fin / nrep,                            # probabilidad de presencia al final (0-1) en cada celda
       trat  = trat / nrep)                             # nº medio de tratamientos por celda
}                                                       # fin de repetir()


# 6. Escenarios -----------------------------------------------------------

sin_gestion <- repetir("ninguna")                       # referencia: sin ningún tratamiento

escenarios <- expand.grid(clave = estr$clave, cada = frecuencias, stringsAsFactors = FALSE)   # 3 estrategias x 5 frecuencias
i_e <- match(escenarios$clave, estr$clave)              # posición de cada estrategia en la tabla `estr`
escenarios$estrategia <- factor(estr$nombre[i_e], levels = estr$nombre)   # nombre de la estrategia (factor ordenado A, B, C)
escenarios$id         <- sprintf("%s_every%dy", estr$slug[i_e], escenarios$cada)   # identificador para archivos, p. ej. roads_every2y

resultados <- lapply(seq_len(nrow(escenarios)), function(i) {   # ejecuta cada escenario
  message("Escenario ", i, " de ", nrow(escenarios), ": ", escenarios$id[i])   # muestra el progreso
  repetir(escenarios$clave[i], escenarios$cada[i])      # nrep réplicas del escenario i
})                                                      # fin de lapply


# 7. Resultados -----------------------------------------------------------

# 7.1 Tablas y registro de parámetros ------------------------------------------

resumen <- function(ocup, estrategia, cada) {           # media y banda 5-95 % de la ocupación en cada año
  q <- apply(ocup, 1, quantile, probs = c(0.05, 0.95))  # percentiles 5 y 95 entre réplicas, año a año
  data.frame(estrategia = estrategia, cada = cada, paso = 0:maxIter,   # una fila por año
             media = rowMeans(ocup), q05 = q[1, ], q95 = q[2, ])       # media y banda
}                                                       # fin de resumen()

tray_sg <- resumen(sin_gestion$ocup, "No management", NA)   # trayectoria sin gestión
tray <- do.call(rbind, lapply(seq_len(nrow(escenarios)), function(i)   # trayectorias de todos los escenarios
  resumen(resultados[[i]]$ocup, as.character(escenarios$estrategia[i]), escenarios$cada[i])))
tray$estrategia <- factor(tray$estrategia, levels = estr$nombre)   # estrategia como factor ordenado

final_sg <- mean(sin_gestion$ocup[maxIter + 1, ])       # ocupación final media sin gestión (referencia)
tabla <- escenarios[c("estrategia", "cada")]            # una fila por escenario
tabla$ocup_final      <- sapply(resultados, function(r) mean(r$ocup[maxIter + 1, ]))   # ocupación final media
tabla$reduccion_pct   <- 100 * (1 - tabla$ocup_final / final_sg)    # reducción (%) respecto a no gestionar
tabla$celdas_tratadas <- sapply(resultados, function(r) sum(r$trat))   # esfuerzo total medio (celdas tratadas por réplica; difiere entre estrategias)

write.csv(tabla, "out/resumen_escenarios.csv", row.names = FALSE)   # tabla resumen de escenarios
write.csv(rbind(tray_sg, transform(tray, estrategia = as.character(estrategia))),   # trayectorias de todos los casos
          "out/trayectorias.csv", row.names = FALSE)    # guardadas en CSV

write.csv(data.frame(parametro = c(names(par_mod), "eta", "inicio", "p_trat", "nrep", "maxIter", "size_cel",   # parámetros del análisis
                                   paste0("S_", names(S_grupo))),                                              # idoneidad de cada grupo
                     valor = unname(c(unlist(par_mod), eta, inicio, p_trat, nrep, maxIter, size_cel, S_grupo))),   # valores usados
          "out/parametros.csv", row.names = FALSE)      # registro de los parámetros para reproducir el análisis
writeLines(capture.output(sessionInfo()), "out/sessionInfo.txt")   # versiones de R y paquetes usadas


# 7.2 Gráficos  ----------------------------------------------

tema      <- theme_minimal(base_size = 11) + theme(legend.position = "bottom")   # tema para gráficos de líneas

guardar <- function(p, nombre, w, h)                    # guarda un gráfico en out/fig/
  ggsave(file.path("out/fig", nombre), p, width = w, height = h, dpi = 200, bg = "white")   # PNG a 200 dpi con fondo blanco

lab_cada <- function(x) ifelse(x == 1, "every year", paste0("every ", x, " years"))   # etiqueta de cada frecuencia

# Plot 1. Sin gestión: ocupación en el tiempo
rep_sg <- data.frame(paso = rep(0:maxIter, nrep),                    # año de cada punto
                     rep  = rep(seq_len(nrep), each = maxIter + 1),  # réplica de cada punto
                     ocup = as.vector(sin_gestion$ocup))             # ocupación de cada punto
g1 <- ggplot() +                                                     # gráfico vacío al que se añaden capas
  geom_line(data = rep_sg, aes(paso, 100 * ocup, group = rep), colour = "grey60", alpha = .5) +   # cada réplica en gris
  geom_ribbon(data = tray_sg, aes(paso, ymin = 100 * q05, ymax = 100 * q95), alpha = .15) +       # banda 5-95 %
  geom_line(data = tray_sg, aes(paso, 100 * media), linewidth = 1.2) +                            # media en negro
  labs(title = "No management: occupancy over time",                 # título
       subtitle = paste0(nrep, " replicates (grey), mean (black) and 5-95% band"),   # subtítulo con el nº de réplicas
       x = "Year", y = "Occupied cells (%)") + tema                  # ejes y tema
guardar(g1, "1_no_management_trajectory.png", 7, 4.5)               # guarda el gráfico 1

# Plot 2. Trayectorias con tratamiento: un panel por frecuencia
sg_rep <- do.call(rbind, lapply(frecuencias, function(f) transform(tray_sg, cada = f)))   # repite la referencia en cada panel
g3 <- ggplot() +                                                     # gráfico vacío
  geom_ribbon(data = sg_rep, aes(paso, ymin = 100 * q05, ymax = 100 * q95), fill = "grey70", alpha = .4) +   # banda sin gestión
  geom_line(data = sg_rep, aes(paso, 100 * media, linetype = "No management"), colour = "black") +           # media sin gestión
  geom_ribbon(data = tray, aes(paso, ymin = 100 * q05, ymax = 100 * q95, fill = estrategia), alpha = .2) +   # banda de cada estrategia
  geom_line(data = tray, aes(paso, 100 * media, colour = estrategia), linewidth = 1) +                       # media de cada estrategia
  scale_colour_manual(values = colores, name = "Strategy") +         # colores de las líneas
  scale_fill_manual(values = colores, name = "Strategy") +           # colores de las bandas
  scale_linetype_manual(values = c("No management" = "dashed"), name = NULL) +   # línea discontinua para la referencia
  facet_wrap(~cada, nrow = 1, labeller = labeller(cada = lab_cada)) +            # un panel por frecuencia
  labs(title = "Occupancy over time with periodic treatments",       # título
       subtitle = paste0("Efficacy = ", eta, "; ", 100 * p_trat, "% of occupied cells treated per treatment year"),   # parámetros de gestión
       x = "Year", y = "Occupied cells (%)") + tema                  # ejes y tema
guardar(g3, "3_strategy_trajectories.png", 16, 4.5)                 # guarda el gráfico 3

# Plot 3. Reducción vs frecuencia de tratamiento: una línea por estrategia
red_rep <- data.frame(escenarios[rep(seq_len(nrow(escenarios)), each = nrep), c("estrategia", "cada")],   # una fila por réplica de cada escenario
                      red = 100 * (1 - unlist(lapply(resultados, function(r) r$ocup[maxIter + 1, ])) / final_sg))   # reducción (%) respecto a la media sin gestión
g4 <- ggplot(red_rep, aes(cada, red, colour = estrategia, fill = estrategia)) +   # reducción según la frecuencia
  stat_summary(fun.min = function(v) quantile(v, .05), fun.max = function(v) quantile(v, .95),   # banda 5-95 % entre réplicas
               geom = "ribbon", alpha = .15, colour = NA) +          # dibujada como banda sin borde
  stat_summary(fun = mean, geom = "line", linewidth = 1) +           # línea de la media
  stat_summary(fun = mean, geom = "point", size = 2) +               # puntos de la media
  scale_colour_manual(values = colores, name = "Strategy") +         # colores de líneas
  scale_fill_manual(values = colores, name = "Strategy") +           # colores de bandas
  scale_x_continuous(breaks = frecuencias) +                         # eje x con las frecuencias simuladas
  labs(title = paste0("Reduction in occupancy at year ", maxIter, " vs no management"),   # título
       subtitle = paste0(100 * p_trat, "% of occupied cells treated per treatment year; mean and 5-95% band"),   # subtítulo
       x = "Treatment every N years", y = "Reduction in occupied cells (%)") + tema   # ejes y tema
guardar(g4, "4_reduction_vs_frequency.png", 7, 4.5)                 # guarda el gráfico 4

# Plot 3b. Coste-efectividad: celdas tratadas en total vs reducción
g4b <- ggplot(tabla, aes(celdas_tratadas, reduccion_pct, colour = estrategia)) +   # reducción según el esfuerzo total
  geom_line(linewidth = 1) +                                         # une los escenarios de cada estrategia
  geom_point(aes(shape = factor(cada)), size = 2.5) +                # un punto por frecuencia (forma = frecuencia)
  scale_colour_manual(values = colores, name = "Strategy") +         # colores de las estrategias
  scale_shape_discrete(name = "Every N years") +                     # leyenda de las formas
  labs(title = "Cost-effectiveness of each strategy",                # título
       x = "Total cells treated (mean per replicate)", y = "Reduction in occupied cells (%)") + tema   # ejes y tema
guardar(g4b, "4b_cost_effectiveness.png", 7, 4.5)                   # guarda el gráfico 4b

# 7.3 GeoTIFF (out/tif/) --------------------------------------------------------
# Mismo CRS (EPSG:25831), extensión y tamaño de celda que la malla del modelo.

mat_a_rast <- function(m, nombre) {                     # convierte una matriz del modelo en ráster
  r <- rast(m * 1, extent = ext(r_base), crs = crs(r_base))   # rast() lee la matriz fila a fila; m * 1 la pasa a numérica
  names(r) <- nombre                                    # nombre de la capa
  r                                                     # devuelve el ráster
}                                                       # fin de mat_a_rast()

guardar_stack <- function(st, nombre_stack) {           # escribe un apilado completo y un archivo por capa
  writeRaster(st, file.path("out/tif", paste0(nombre_stack, ".tif")), overwrite = TRUE, datatype = "FLT4S")   # apilado
  for (k in seq_len(nlyr(st)))                          # recorre las capas
    writeRaster(st[[k]], file.path("out/tif", paste0(names(st)[k], ".tif")), overwrite = TRUE, datatype = "FLT4S")   # capa suelta
}                                                       # fin de guardar_stack()

writeRaster(mat_a_rast(mat, "presence_initial_y0"), "out/tif/presence_initial_y0.tif",   # presencia inicial (0/1)
            overwrite = TRUE, datatype = "INT1U")       # entero de 8 bits sin signo (ocupa muy poco)

writeRaster(mat_a_rast(S, "suitability_S"), "out/tif/suitability_S.tif",   # capa S: idoneidad del uso del suelo (0-1)
            overwrite = TRUE, datatype = "FLT4S")       # decimal de 32 bits
writeRaster(mat_a_rast(D, "dist_roads_settlements_km"), "out/tif/dist_roads_settlements_km.tif",   # capa D: distancia (km) a carreteras y núcleos
            overwrite = TRUE, datatype = "FLT4S")       # decimal de 32 bits

p_fin <- c(list(no_management = sin_gestion$p_fin),     # mapas de presencia final: sin gestión...
           setNames(lapply(resultados, `[[`, "p_fin"), escenarios$id))   # ...y los 15 escenarios con su identificador
stack_pres <- rast(Map(mat_a_rast, p_fin, paste0("presence_prob_y", maxIter, "_", names(p_fin))))   # una capa por escenario (16)
guardar_stack(stack_pres, paste0("presence_prob_y", maxIter, "_ALL_scenarios"))   # escribe el apilado y las 16 capas

stack_trat <- rast(Map(mat_a_rast, lapply(resultados, `[[`, "trat"),   # mapas de nº medio de tratamientos por celda
                       paste0("treatments_mean_", escenarios$id)))     # una capa por escenario (15)
guardar_stack(stack_trat, "treatments_mean_ALL_scenarios")   # escribe el apilado y las 15 capas

message("Listo. Tablas en out/, gráficos en out/fig/, mapas GeoTIFF en out/tif/")   # fin del script
