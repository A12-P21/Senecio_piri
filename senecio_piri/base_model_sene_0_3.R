#######################################################################################
#  Senecio inaequidens en el Pirineo Catalán
#  Autómata celular con gestión: tratamientos periódicos            (v0.2)
#######################################################################################
#  Qué hace este script (en orden):
#    1. Parámetros            -> todo lo que se puede cambiar está aquí
#    2. Datos                 -> área, presencia inicial (mat), idoneidad (S) y distancia (D)
#    3. Modelo                -> funciones que pasan de un año al siguiente
#    4. Gestión               -> qué celdas se tratan según la estrategia
#    5. Simulación            -> repetir el modelo año a año, muchas veces
#    6. Escenarios            -> sin gestión + 3 estrategias x 5 frecuencias de tratamiento
#    7. Resultados            -> tablas, gráficos (out/fig/) y mapas GeoTIFF (out/tif/)
#
#  Trabajar siempre dentro del proyecto "senecio_piri".
#
#  Cambios respecto a v0.1 (resumen):
#    - Corregido: `bbox` no estaba definido (el script fallaba en 2.1).
#    - Corregido: pres_rast.tif nunca se guardaba (se comprobaba el archivo equivocado).
#    - Corregido: la caché S/D no se actualizaba al cambiar S_grupo, el área o los grupos.
#    - Corregido: aggregate(fact = 25) asumía una resolución de ráster que no se comprobaba.
#    - Más rápido: capas fijas precalculadas, vecinos sin bucles, actualización sin subíndices,
#      matrices de tratamiento fijas calculadas una sola vez.
#    - Nuevo: mapas finales en GeoTIFF (out/tif/) con el CRS EPSG:25831.
#    - Gráficos con textos en inglés.
#    - Gestión con presupuesto fijo: se tratan t_trat celdas OCUPADAS por año de tratamiento,
#      el mismo número en las 3 estrategias (sustituye a los umbrales d_trat, s_trat y p_aleat).
#######################################################################################


# 0. Paquetes -------------------------------------------------------------

pkgs  <- c("terra", "sf", "ggplot2", "readr")
falta <- setdiff(pkgs, rownames(installed.packages()))   # paquetes que faltan
if (length(falta)) install.packages(falta)               # se instalan
invisible(lapply(pkgs, library, character.only = TRUE))  # se cargan

set.seed(123)                                            # para repetir los mismos resultados
message("Directorio de trabajo: ", getwd(), "  (debe ser el proyecto senecio_piri)")
for (d in c("data", "out", "out/fig", "out/tif")) dir.create(d, showWarnings = FALSE, recursive = TRUE)


# 1. Parámetros -----------------------------------------------------------

size_cel <- 500        # tamaño de celda (m)
maxIter  <- 10         # años simulados
nrep     <- 30         # repeticiones de cada escenario (el modelo es aleatorio)

# Parámetros del modelo (provisionales, a calibrar)
par_mod <- list(a = 0.15,   # propagación local (por cada vecino ocupado)
                b = 0.05,   # propagación por carreteras
                c = 2,      # cuánto decae la propagación con la distancia (km)
                e = 0.2)    # extinción máxima

# Idoneidad de cada grupo (0-1): VALORES PROVISIONALES, a calibrar
S_grupo <- c(cultivos         = 0.8,
             prados           = 0.7,
             matorral         = 0.5,
             bosque_denso     = 0.15,
             bosque_claro     = 0.4,
             suelo_perturbado = 0.9,
             roca_nieve       = 0.1,
             urbano           = 0.1,
             agua_humedal     = 0,
             infraestructura  = 0.5)

# Gestión
eta         <- 1           # eficacia del tratamiento (1 = elimina todo; <1 = parcial)
inicio      <- 1           # primer año en que se trata
frecuencias <- 1:5         # se trata cada 1, 2, 3, 4 y 5 años
cada_ref    <- 1           # frecuencia que se usa en los mapas comparativos

# Presupuesto: en cada año de tratamiento se tratan como máximo t_trat celdas OCUPADAS,
# el mismo número para las 3 estrategias (solo cambia DÓNDE se trata).
# Si hay menos de t_trat celdas ocupadas, se tratan todas.
t_trat  <- 100             # celdas tratadas por año de tratamiento

# Nombres de las estrategias (aparecen en tablas y gráficos) y nombres cortos para archivos
estrategias <- c(aleatoria  = "A. Random",
                 carreteras = "B. Roads",
                 suelo      = "C. Land use")
slug_estr   <- c(aleatoria = "random", carreteras = "roads", suelo = "landuse")

colores <- c("A. Random"    = "#7f7f7f",
             "B. Roads"     = "#1f77b4",
             "C. Land use"  = "#2ca02c",
             "No management" = "black")

# Comprobación de parámetros (evita probabilidades fuera de 0-1)
stopifnot(all(unlist(par_mod[c("a", "b", "e")]) >= 0), all(unlist(par_mod[c("a", "b", "e")]) <= 1),
          par_mod$c > 0, eta >= 0, eta <= 1, t_trat >= 1,
          all(S_grupo >= 0 & S_grupo <= 1), inicio >= 1, all(frecuencias >= 1))

# 1.1 Área de estudio -----------------------------------------------------
# Rectángulo (grados, WGS84)

xmin <- 1.7      # longitud oeste
xmax <- 2.40     # longitud este
ymin <- 42.00    # latitud sur
ymax <- 42.30    # latitud norte


# 2. Datos ----------------------------------------------------------------

# 2.1 Área de estudio y malla de celdas -------------------------------------

bbox_ll  <- st_bbox(c(xmin = xmin, ymin = ymin, xmax = xmax, ymax = ymax), crs = st_crs(4326))
bbox_utm <- st_bbox(st_transform(st_as_sfc(bbox_ll), 25831))

# Se ajusta a múltiplos del tamaño de celda
ext_ajust <- ext(
  floor(unname(bbox_utm["xmin"])   / size_cel) * size_cel,
  ceiling(unname(bbox_utm["xmax"]) / size_cel) * size_cel,
  floor(unname(bbox_utm["ymin"])   / size_cel) * size_cel,
  ceiling(unname(bbox_utm["ymax"]) / size_cel) * size_cel
)

r_base <- rast(ext_ajust, resolution = size_cel, crs = "EPSG:25831")
e_aj   <- unname(as.vector(ext_ajust))              # xmin, xmax, ymin, ymax (sin nombres)
study_area <- st_sf(geometry = st_as_sfc(st_bbox(
  c(xmin = e_aj[1], ymin = e_aj[3], xmax = e_aj[2], ymax = e_aj[4]), crs = st_crs(25831))))
dentro <- matrix(TRUE, nrow(r_base), ncol(r_base))   # TRUE/FALSE: celda dentro del área


# 2.2 Presencia inicial: celdas con al menos un registro de GBIF ------------

occ <- read_delim("data/occ_sene_piri.csv", show_col_types = FALSE)
cols_xy <- c("decimalLatitude", "decimalLongitude")
stopifnot(all(cols_xy %in% names(occ)))
coord <- occ[complete.cases(occ[, cols_xy]), cols_xy]          # quitar filas sin coordenadas
pts   <- st_as_sf(coord, coords = c("decimalLongitude", "decimalLatitude"), crs = 4326)

pres_vect <- vect(st_transform(pts, st_crs(study_area)))              # puntos en UTM
pres_rast <- rasterize(pres_vect, r_base, field = 1, background = 0)  # 1 = hay registro, 0 = no

mat <- as.matrix(pres_rast, wide = TRUE)                      # matriz de presencia x(0)
mat[is.na(mat)] <- 0
storage.mode(mat) <- "integer"

# 2.2b Guardar área de estudio y presencia inicial en out/ (solo si no existen)
if (!file.exists("out/study_area.gpkg"))
  writeVector(vect(study_area), "out/study_area.gpkg", overwrite = TRUE)
if (!file.exists("out/pres_rast.tif"))
  writeRaster(pres_rast, "out/pres_rast.tif", overwrite = TRUE)


# 2.3 Idoneidad S (uso del suelo) y distancia D (km a carreteras) -----------
# Se calculan a partir de cobertes_sol_2024.tif (ICGC, 41 clases).
# El cálculo es lento, así que se hace una vez y se guarda en data/S_d_<size_cel>m.rds.
# La caché se vuelve a calcular sola si cambia el área, S_grupo, los grupos o res_aux.

# Clases del ICGC agrupadas (número de la leyenda, 1-41)
grupos <- list(
  cultivos         = c(1, 2, 3, 4, 5, 6),
  prados           = 14,
  matorral         = 10,
  bosque_denso     = c(7, 8, 9, 15),
  bosque_claro     = c(11, 12, 13),
  suelo_perturbado = c(16, 17, 29, 30, 32),
  roca_nieve       = 18,
  urbano           = 21:28,
  agua_humedal     = c(20, 36, 37, 38, 39, 40),
  infraestructura  = c(31, 34)          # carreteras (31) y ferrocarril (34): solo afecta a S
)
incluir_nucleos <- TRUE   # TRUE: D mide también la distancia a núcleos urbanos
res_aux         <- 25     # resolución auxiliar (m) para agregar el ráster de usos

cache_key <- list(size_cel = size_cel, ext = unname(as.vector(ext_ajust)), res_aux = res_aux,
                  S_grupo = S_grupo, grupos = grupos, incluir_nucleos = incluir_nucleos)
f_cache <- paste0("data/S_d_", size_cel, "m.rds")
tmp     <- if (file.exists(f_cache)) readRDS(f_cache) else NULL

if (!is.null(tmp) && identical(tmp$key, cache_key)) {
  message("Usando caché: ", f_cache)
  S <- tmp$S; D <- tmp$D
} else {
  message("Calculando S y D (lento; se guardará en ", f_cache, ")")

  # Si el ráster usa códigos de 3 cifras (111-466) en vez de 1-41, se convierten
  a_cod3 <- function(i) i + ifelse(i <= 6, 110, ifelse(i <= 20, 214, ifelse(i <= 35, 320, 425)))

  lc <- rast("data/cobertes_sol_2024.tif")
  if (!isTRUE(crs(lc, describe = TRUE)$code == "25831"))
    warning("El CRS del ráster no es EPSG:25831: comprueba que coincide con r_base")
  lc <- crop(lc, ext(r_base))                       # solo la zona de estudio

  fact_aux <- max(1, round(res_aux / res(lc)[1]))   # factor para llegar a ~res_aux m
  message("Resolución del ráster de usos: ", res(lc)[1], " m -> se agrega x", fact_aux,
          " (", fact_aux * res(lc)[1], " m)")

  tab <- data.frame(idx = unname(unlist(grupos)),   # tabla clase -> idoneidad
                    S   = rep(S_grupo[names(grupos)], lengths(grupos)))
  tab$cod3 <- a_cod3(tab$idx)

  lc_aux   <- aggregate(lc, fact = fact_aux, fun = "modal")   # clase dominante (más rápido)
  vals     <- na.omit(unique(lc_aux)[, 1])
  usa_cod3 <- max(vals) > 41                                  # ¿códigos de 3 cifras?
  cod      <- if (usa_cod3) tab$cod3 else tab$idx

  sin_grupo <- setdiff(vals, cod)
  if (length(sin_grupo))
    message("Clases presentes que no están en ningún grupo (S = 0): ",
            paste(sort(sin_grupo), collapse = ", "))

  # D: distancia (km) a la carretera más cercana (clase 31; el ferrocarril, clase 34, no cuenta)
  inf_idx <- c(31, if (incluir_nucleos) c(21, 22, 23, 27))
  inf_cod <- if (usa_cod3) a_cod3(inf_idx) else inf_idx
  inf_aux <- aggregate(lc %in% inf_cod, fact = fact_aux, fun = "max")
  if (!isTRUE(global(inf_aux, "max", na.rm = TRUE)[1, 1] == 1))
    stop("No hay celdas de carretera/núcleo en la zona: revisa las clases o el ráster")
  inf_pts <- as.points(classify(inf_aux, cbind(0, NA)))
  D <- as.matrix(distance(r_base, inf_pts), wide = TRUE) / 1000

  # S: cambiar cada clase por su idoneidad y promediar en cada celda del modelo
  S_aux <- classify(lc_aux, cbind(cod, tab$S), others = 0)
  S     <- as.matrix(project(S_aux, r_base, method = "average"), wide = TRUE)
  S[is.na(S)] <- 0

  saveRDS(list(S = S, D = D, key = cache_key), f_cache)
}

S[!dentro]   <- 0     # fuera del área no se puede colonizar
mat[!dentro] <- 0L
stopifnot(identical(dim(S), dim(mat)), identical(dim(D), dim(mat)))   # las 3 matrices miden lo mismo
stopifnot(!anyNA(S), !anyNA(D), all(S >= 0 & S <= 1))

n_dentro <- sum(dentro)
message("Celdas dentro del área: ", n_dentro, " | ocupadas al inicio: ", sum(mat))


# 3. Modelo ---------------------------------------------------------------
# Ecuaciones:
#   Celda vacía (colonización):   Pc  = S * [ 1 - (1 - a)^Y * (1 - b * exp(-D/c)) ]
#   Celda ocupada (extinción):    Pex = e * (1 - S)
#   Con gestión, la celda ocupada sobrevive con prob.:  (1 - Pex) * (1 - n * M)
# S = idoneidad, Y = nº de vecinos ocupados, D = distancia a carreteras (km)
# n = eficacia del tratamiento, M = 1 si la celda se trata (0 si no)

# Capas que no cambian durante la simulación: se calculan UNA vez
capas <- list(S    = S,
              R    = par_mod$b * exp(-D / par_mod$c),   # llegada por carreteras
              extin = par_mod$e * (1 - S))              # extinción natural

# Cuenta los vecinos ocupados (los 8 que rodean a cada celda), sin bucles.
# x debe ser una matriz de 0/1.
vecinos <- function(x) {
  nr  <- nrow(x); nc <- ncol(x)
  pad <- matrix(0L, nr + 2, nc + 2)                       # borde de ceros alrededor
  pad[2:(nr + 1), 2:(nc + 1)] <- x
  i0 <- 1:nr; i1 <- 2:(nr + 1); i2 <- 3:(nr + 2)          # filas: arriba, centro, abajo
  j0 <- 1:nc; j1 <- 2:(nc + 1); j2 <- 3:(nc + 2)          # columnas: izq., centro, dcha.
  pad[i0, j0] + pad[i0, j1] + pad[i0, j2] +
  pad[i1, j0]               + pad[i1, j2] +
  pad[i2, j0] + pad[i2, j1] + pad[i2, j2]
}

# Un año (con o sin gestión): devuelve la nueva matriz de 0/1.
#   x = estado actual, y = vecinos ocupados, M = celdas tratadas (0/1), n = eficacia
paso_anual <- function(x, y, M, capas, a, n) {
  pc  <- capas$S * (1 - (1 - a)^y * (1 - capas$R))   # prob. de colonización (celdas vacías)
  sob <- (1 - capas$extin) * (1 - n * M)             # prob. de sobrevivir (celdas ocupadas)
  p   <- pc + x * (sob - pc)                         # x = 0 -> pc ; x = 1 -> sob
  (runif(length(p)) < p) * 1L                        # actualización síncrona
}


# 4. Gestión --------------------------------------------------------------
# Cada estrategia devuelve una matriz M con 1 en las celdas que se tratan.
# Se tratan las t_trat celdas OCUPADAS con mayor puntuación; los empates se rompen al azar.
# La selección se hace al principio de cada año de tratamiento (con el estado de ese momento).
#   aleatoria : todas las ocupadas puntúan igual -> t_trat ocupadas al azar
#   carreteras: puntúa más la celda más cercana a carreteras/núcleos (menor D)
#   suelo     : puntúa más la celda con mayor idoneidad S

M0 <- matrix(0L, nrow(mat), ncol(mat))                  # matriz vacía: no se trata nada

puntos <- list(aleatoria  = M0 * 0,                     # misma puntuación en todas las celdas
               carreteras = -D,
               suelo      = S)

# Elige las t_trat celdas ocupadas de U con mayor puntuación
seleccionar <- function(U, puntuacion) {
  idx <- which(U == 1L & dentro)                        # posiciones de las celdas ocupadas
  M   <- M0
  if (length(idx) == 0) return(M)
  orden <- order(-puntuacion[idx], runif(length(idx)))  # mayor puntuación primero; empates al azar
  M[idx[orden[seq_len(min(t_trat, length(idx)))]]] <- 1L
  M
}

# Elige la matriz según la estrategia (necesita el estado actual U)
matriz_trat <- function(estrategia, U) {
  if (estrategia == "ninguna") return(M0)
  pt <- puntos[[estrategia]]
  if (is.null(pt)) stop("Estrategia desconocida: ", estrategia)
  seleccionar(U, pt)
}


# 5. Simulación -----------------------------------------------------------

# Una simulación de maxIter años.
#   estrategia: "ninguna", "aleatoria", "carreteras" o "suelo"
#   cada:       se trata cada 'cada' años, a partir del año 'inicio'
simular <- function(estrategia = "ninguna", cada = 1) {
  anios_trat <- if (inicio > maxIter) integer(0) else seq(inicio, maxIter, by = cada)
  U    <- mat                                    # estado inicial
  ocup <- numeric(maxIter + 1)                   # proporción de celdas ocupadas cada año
  ocup[1] <- sum(U[dentro]) / n_dentro
  trat <- M0 * 1                                 # nº de veces que se trata cada celda

  for (j in seq_len(maxIter)) {
    Mj   <- if (j %in% anios_trat) matriz_trat(estrategia, U) else M0   # ¿se trata este año?
    U    <- paso_anual(x = U, y = vecinos(U), M = Mj, capas = capas,
                       a = par_mod$a, n = eta)
    trat <- trat + Mj
    ocup[j + 1] <- sum(U[dentro]) / n_dentro
  }
  list(U = U, ocup = ocup, trat = trat, n_trat = sum(trat))   # n_trat: celdas tratadas en total
}

# Repite la simulación nrep veces (el modelo es aleatorio, cada vez sale algo distinto)
repetir <- function(estrategia = "ninguna", cada = 1) {
  ocup  <- matrix(0, maxIter + 1, nrep)          # una columna por repetición
  p_fin <- matrix(0, nrow(mat), ncol(mat))       # suma de los mapas finales
  trat  <- matrix(0, nrow(mat), ncol(mat))       # suma de los mapas de tratamiento
  ntrat <- numeric(nrep)                         # celdas tratadas en total en cada repetición
  for (r in seq_len(nrep)) {
    s <- simular(estrategia, cada)
    ocup[, r] <- s$ocup
    ntrat[r]  <- s$n_trat
    p_fin <- p_fin + s$U
    trat  <- trat + s$trat
  }
  list(ocup  = ocup,
       p_fin = p_fin / nrep,    # probabilidad de presencia al final (0-1) en cada celda
       trat  = trat / nrep,     # nº medio de tratamientos por celda
       ntrat = mean(ntrat))     # nº medio de celdas tratadas en total (suma de todos los años)
}


# 6. Escenarios -----------------------------------------------------------

# 6.1 Sin gestión
sin_gestion <- repetir("ninguna")

# 6.2 Tres estrategias x cinco frecuencias (15 escenarios)
escenarios <- expand.grid(estrategia = names(estrategias), cada = frecuencias,
                          stringsAsFactors = FALSE)

resultados <- vector("list", nrow(escenarios))
for (i in seq_len(nrow(escenarios))) {
  message("Escenario ", i, " de ", nrow(escenarios), ": ",
          estrategias[[escenarios$estrategia[i]]], ", cada ", escenarios$cada[i], " año(s)")
  resultados[[i]] <- repetir(escenarios$estrategia[i], escenarios$cada[i])
}


# 7. Resultados -----------------------------------------------------------

# 7.1 Tablas ------------------------------------------------------------------

# Evolución de la ocupación: media y banda 5-95 % de las repeticiones
resumen <- function(ocup, estrategia, cada) {
  q <- apply(ocup, 1, quantile, probs = c(0.05, 0.95))
  data.frame(estrategia = estrategia, cada = cada, paso = 0:maxIter,
             media = rowMeans(ocup), q05 = q[1, ], q95 = q[2, ])
}

tray_sg <- resumen(sin_gestion$ocup, "No management", NA)
tray <- do.call(rbind, lapply(seq_along(resultados), function(i)
  resumen(resultados[[i]]$ocup, estrategias[[escenarios$estrategia[i]]], escenarios$cada[i])))
tray$estrategia <- factor(tray$estrategia, levels = unname(estrategias))

# Resultado final de cada escenario y reducción respecto a no gestionar
final_sg <- mean(sin_gestion$ocup[maxIter + 1, ])
tabla <- escenarios
tabla$ocup_final    <- sapply(resultados, function(r) mean(r$ocup[maxIter + 1, ]))
tabla$reduccion_pct <- 100 * (1 - tabla$ocup_final / final_sg)
tabla$celdas_tratadas <- sapply(resultados, function(r) r$ntrat)   # esfuerzo total (para comprobar que es igual)
tabla$estrategia    <- factor(unname(estrategias[tabla$estrategia]), levels = unname(estrategias))

write.csv(tabla, "out/resumen_escenarios.csv", row.names = FALSE)
write.csv(rbind(tray_sg, transform(tray, estrategia = as.character(estrategia))),
          "out/trayectorias.csv", row.names = FALSE)


# 7.2 Gráficos (textos en inglés) ----------------------------------------------

tema      <- theme_minimal(base_size = 11) + theme(legend.position = "bottom")
tema_mapa <- theme_void(base_size = 11)    + theme(legend.position = "bottom")

guardar <- function(p, nombre, w, h) {
  dir.create("out/fig", showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path("out/fig", nombre), p, width = w, height = h, dpi = 200, bg = "white")
}

lab_cada <- function(x) ifelse(x == 1, "every year", paste0("every ", x, " years"))

# Coordenadas de las celdas: se calculan una sola vez
# (as.vector recorre la matriz por columnas: la fila cambia más rápido)
rejilla <- data.frame(x = rep(xFromCol(r_base, seq_len(ncol(r_base))), each  = nrow(r_base)),
                      y = rep(yFromRow(r_base, seq_len(nrow(r_base))), times = ncol(r_base)))

# Convierte una matriz en tabla (x, y, valor) para dibujarla como mapa
mat_a_df <- function(m) {
  m <- m * 1
  m[!dentro] <- NA
  cbind(rejilla, valor = as.vector(m))
}

# Escala de color común para los mapas de probabilidad (0-1)
escala_prob <- scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 1),
                                    na.value = "grey95", name = "Presence probability")

# --- Plot 1. No management: occupancy over time ---------------------------------
rep_sg <- data.frame(paso = rep(0:maxIter, nrep),
                     rep  = rep(seq_len(nrep), each = maxIter + 1),
                     ocup = as.vector(sin_gestion$ocup))

g1 <- ggplot() +
  geom_line(data = rep_sg, aes(paso, 100 * ocup, group = rep), colour = "grey60", alpha = .5) +
  geom_ribbon(data = tray_sg, aes(paso, ymin = 100 * q05, ymax = 100 * q95), alpha = .15) +
  geom_line(data = tray_sg, aes(paso, 100 * media), linewidth = 1.2) +
  labs(title = "No management: occupancy over time",
       subtitle = paste0(nrep, " replicates (grey), mean (black) and 5-95% band"),
       x = "Year", y = "Occupied cells (%)") + tema
guardar(g1, "1_no_management_trajectory.png", 7, 4.5)

# --- Plot 2. No management: initial and final maps -------------------------------
niv2 <- c("Year 0 (initial presence)", paste0("Year ", maxIter, " (presence probability)"))
d2 <- rbind(cbind(mat_a_df(mat),               panel = niv2[1]),
            cbind(mat_a_df(sin_gestion$p_fin), panel = niv2[2]))
d2$panel <- factor(d2$panel, levels = niv2)
g2 <- ggplot(d2, aes(x, y, fill = valor)) + geom_raster() + coord_equal() +
  escala_prob + facet_wrap(~panel) +
  labs(title = "No management: initial and final state") + tema_mapa
guardar(g2, "2_no_management_maps.png", 10, 4.5)

# --- Plot 3. Trajectories with treatment: one panel per frequency, 3 strategies together ---
sg_rep <- do.call(rbind, lapply(frecuencias, function(f) transform(tray_sg, cada = f)))

g3 <- ggplot() +
  geom_ribbon(data = sg_rep, aes(paso, ymin = 100 * q05, ymax = 100 * q95), fill = "grey70", alpha = .4) +
  geom_line(data = sg_rep, aes(paso, 100 * media, linetype = "No management"), colour = "black") +
  geom_ribbon(data = tray, aes(paso, ymin = 100 * q05, ymax = 100 * q95, fill = estrategia), alpha = .2) +
  geom_line(data = tray, aes(paso, 100 * media, colour = estrategia), linewidth = 1) +
  scale_colour_manual(values = colores, name = "Strategy") +
  scale_fill_manual(values = colores, name = "Strategy") +
  scale_linetype_manual(values = c("No management" = "dashed"), name = NULL) +
  facet_wrap(~cada, nrow = 1, labeller = labeller(cada = lab_cada)) +
  labs(title = "Occupancy over time with periodic treatments",
       subtitle = paste0("Efficacy = ", eta, "; ", t_trat, " occupied cells treated per treatment year"),
       x = "Year", y = "Occupied cells (%)") + tema
guardar(g3, "3_strategy_trajectories.png", 16, 4.5)

# --- Plot 5. Final presence maps: 15 scenarios -----------------------------------
d5 <- do.call(rbind, lapply(seq_along(resultados), function(i)
  cbind(mat_a_df(resultados[[i]]$p_fin),
        estrategia = estrategias[[escenarios$estrategia[i]]],
        cada = escenarios$cada[i])))
d5$estrategia <- factor(d5$estrategia, levels = unname(estrategias))

g5 <- ggplot(d5, aes(x, y, fill = valor)) + geom_raster() + coord_equal() +
  escala_prob +
  facet_grid(estrategia ~ cada, labeller = labeller(cada = lab_cada)) +
  labs(title = paste0("Presence probability in year ", maxIter)) + tema_mapa
guardar(g5, "5_final_presence_maps.png", 14, 7)

# --- Plot 6. Where each strategy treats (reference frequency) --------------------
i_ref <- which(escenarios$cada == cada_ref)
d6 <- do.call(rbind, lapply(i_ref, function(i)
  cbind(mat_a_df(resultados[[i]]$trat), panel = estrategias[[escenarios$estrategia[i]]])))
d6$panel <- factor(d6$panel, levels = unname(estrategias))

g6 <- ggplot(d6, aes(x, y, fill = valor)) + geom_raster() + coord_equal() +
  scale_fill_viridis_c(na.value = "grey95", name = "Mean number of treatments") +
  facet_wrap(~panel, nrow = 1) +
  labs(title = paste0("Where treatments are applied (",
                      ifelse(cada_ref == 1, "every year", paste0("every ", cada_ref, " years")),
                      ")")) + tema_mapa
guardar(g6, "6_treatment_maps.png", 14, 4.5)


# 7.3 Mapas en GeoTIFF (out/tif/) -----------------------------------------------
# Mismo CRS (EPSG:25831), extensión y tamaño de celda que la malla del modelo.
# Fuera del área de estudio = NA.

# Convierte una matriz del modelo en un ráster con la geometría de r_base
mat_a_rast <- function(m, nombre) {
  m <- m * 1
  m[!dentro] <- NA
  r <- rast(m, extent = ext(r_base), crs = crs(r_base))   # rast() lee la matriz fila a fila
  names(r) <- nombre
  r
}

guardar_tif <- function(m, nombre, tipo = "FLT4S") {
  dir.create("out/tif", showWarnings = FALSE, recursive = TRUE)
  r <- mat_a_rast(m, nombre)
  writeRaster(r, file.path("out/tif", paste0(nombre, ".tif")), overwrite = TRUE, datatype = tipo)
  r
}

nom_esc <- function(i) sprintf("%s_every%dy", slug_estr[[escenarios$estrategia[i]]], escenarios$cada[i])

# Presencia inicial (0/1)
invisible(guardar_tif(mat, "presence_initial_y0", tipo = "INT1U"))

# Probabilidad de presencia final (0-1): un archivo por escenario + un apilado
r_pres <- list(guardar_tif(sin_gestion$p_fin, paste0("presence_prob_y", maxIter, "_no_management")))
for (i in seq_along(resultados))
  r_pres[[i + 1]] <- guardar_tif(resultados[[i]]$p_fin,
                                 paste0("presence_prob_y", maxIter, "_", nom_esc(i)))
stack_pres <- rast(r_pres)                                  # una capa por escenario (16 capas)
writeRaster(stack_pres, file.path("out/tif", paste0("presence_prob_y", maxIter, "_ALL_scenarios.tif")),
            overwrite = TRUE, datatype = "FLT4S")

# Nº medio de tratamientos por celda: un archivo por escenario
for (i in seq_along(resultados))
  invisible(guardar_tif(resultados[[i]]$trat, paste0("treatments_mean_", nom_esc(i))))

message("Listo. Tablas en out/, gráficos en out/fig/, mapas GeoTIFF en out/tif/")

