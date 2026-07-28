# ============================================================
# Validación Método qPCR – Análisis de Resultados
# Ejemplo demostrativo — validación de métodos qPCR bajo ISO/IEC 17025
# ============================================================

library(shiny)
library(shinydashboard)
library(DT)
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(car)
library(lmtest)
library(nlme)
library(gridExtra)
library(rmarkdown)
library(htmltools)

options(scipen = 999, digits = 4)
COLOR_PRINCIPAL <- "#2196F3"

# ============================================================
# DATOS DE EJEMPLO
# ============================================================

datos_eficiencia_ej <- data.frame(
  nivel         = rep(paste0("N", 1:7), each = 3),
  concentracion = rep(c(1e6, 1e5, 1e4, 1e3, 1e2, 10, 1), each = 3),
  cq = c(
    20.12, 20.28, 19.95,   # N1: 1e6
    23.45, 23.61, 23.38,   # N2: 1e5
    26.72, 26.91, 26.80,   # N3: 1e4
    30.05, 29.88, 30.14,   # N4: 1e3
    33.38, 33.22, 33.51,   # N5: 1e2
    36.68, 36.52, 36.75,   # N6: 10
    39.95, 40.08, 40.21    # N7: 1
  ),
  stringsAsFactors = FALSE
)

datos_lod_ej <- data.frame(
  concentracion = rep(c(1.0, 0.5, 0.1, 0.05, 0.01), each = 10),
  resultado = c(
    rep("POSITIVO", 10),
    c(rep("POSITIVO", 9), "NEGATIVO"),
    c(rep("POSITIVO", 6), rep("NEGATIVO", 4)),
    c(rep("POSITIVO", 2), rep("NEGATIVO", 8)),
    rep("NEGATIVO", 10)
  ),
  cq = c(
    39.8, 40.1, 40.3, 39.9, 40.2, 40.0, 40.4, 39.7, 40.1, 40.0,
    40.2, 40.5, 40.1, 40.3, 40.4, 40.0, 40.2, 40.6, 40.3, NA,
    40.1, 40.4, 40.2, 40.5, 40.3, 40.1, NA, NA, NA, NA,
    40.3, 40.5, NA, NA, NA, NA, NA, NA, NA, NA,
    rep(NA, 10)
  ),
  stringsAsFactors = FALSE
)


datos_precision_int_ej <- data.frame(
  dia           = rep(paste0("Dia", 1:5), each = 9),
  analista      = rep(c("Ana1","Ana1","Ana2","Ana2","Ana3"), each = 9),
  nivel         = rep(rep(c("N4","N5","N6"), each = 3), 5),
  concentracion = rep(rep(c(1e3, 1e2, 10), each = 3), 5),
  cq = c(
    30.05, 29.88, 30.14,  33.38, 33.22, 33.51,  36.68, 36.52, 36.75,
    30.18, 30.02, 30.28,  33.55, 33.41, 33.70,  36.82, 36.65, 36.91,
    29.95, 30.11, 29.82,  33.28, 33.14, 33.42,  36.55, 36.40, 36.62,
    30.32, 30.16, 30.44,  33.68, 33.52, 33.80,  36.95, 36.78, 37.04,
    30.08, 29.92, 30.22,  33.45, 33.30, 33.60,  36.72, 36.55, 36.82
  ),
  stringsAsFactors = FALSE
)


# ============================================================
# FUNCIONES DE ANÁLISIS (adaptadas del RMD)
# ============================================================

calcular_metricas_curva <- function(datos) {
  modelo     <- lm(cq ~ log10(concentracion), data = datos)
  pendiente  <- coef(modelo)[2]
  intercepto <- coef(modelo)[1]
  r2         <- summary(modelo)$r.squared
  eficiencia <- (10^(-1 / pendiente) - 1) * 100
  list(modelo = modelo, pendiente = pendiente,
       intercepto = intercepto, r2 = r2, eficiencia = eficiencia)
}

analizar_linealidad_completa <- function(datos, metodo = "auto") {
  datos <- datos %>%
    mutate(log_conc = log10(concentracion),
           nivel_factor = factor(nivel)) %>%
    filter(!is.na(cq), !is.na(log_conc), is.finite(log_conc))

  resultados <- list()

  # --- OLS ---
  tryCatch({
    m   <- lm(cq ~ log_conc, data = datos)
    res <- residuals(m)
    shp <- shapiro.test(res)
    dw  <- dwtest(m)
    sat <- lm(cq ~ nivel_factor, data = datos)
    lof <- anova(m, sat)$`Pr(>F)`[2]
    lev <- leveneTest(cq ~ nivel_factor, data = datos)$`Pr(>F)`[1]
    resultados$ols <- list(
      modelo = m, intercepto = coef(m)[1], pendiente = coef(m)[2],
      r2 = summary(m)$r.squared, r2_adj = summary(m)$adj.r.squared,
      residuos = res, residuos_std = rstandard(m),
      valores_ajustados = fitted(m),
      shapiro_p = shp$p.value, dw_stat = as.numeric(dw$statistic),
      dw_p = dw$p.value, levene_p = lev, lof_p = lof,
      aic = AIC(m), bic = BIC(m),
      cumple_normalidad      = shp$p.value > 0.05,
      cumple_independencia   = dw$p.value  > 0.05,
      cumple_homocedasticidad = lev        > 0.05,
      cumple_lof             = lof         > 0.05
    )
  }, error = function(e) { resultados$ols <<- list(error = TRUE, mensaje = as.character(e)) })

  # --- WLS ---
  tryCatch({
    vp <- datos %>% group_by(nivel_factor) %>%
      summarise(var_cq = var(cq, na.rm = TRUE), .groups = "drop")
    vm <- min(vp$var_cq[vp$var_cq > 0 & !is.na(vp$var_cq)], na.rm = TRUE)
    if (!is.finite(vm)) vm <- 0.01
    vp <- vp %>% mutate(
      var_adj = ifelse(is.na(var_cq) | var_cq < 1e-10, vm, var_cq),
      peso = 1 / var_adj
    )
    dw_data <- left_join(datos, select(vp, nivel_factor, peso), by = "nivel_factor")
    m   <- lm(cq ~ log_conc, data = dw_data, weights = peso)
    res <- residuals(m, type = "pearson"); res <- res[is.finite(res)]
    shp <- shapiro.test(res)
    sat <- lm(cq ~ nivel_factor, data = dw_data, weights = peso)
    lof <- anova(m, sat)$`Pr(>F)`[2]
    lev <- tryCatch({
      d2 <- dw_data %>% mutate(ra = abs(residuals(m)))
      leveneTest(ra ~ nivel_factor, data = d2)$`Pr(>F)`[1]
    }, error = function(e) NA)
    resultados$wls <- list(
      modelo = m, intercepto = coef(m)[1], pendiente = coef(m)[2],
      r2 = summary(m)$r.squared, r2_adj = summary(m)$adj.r.squared,
      residuos = res, residuos_std = res / sd(res, na.rm = TRUE),
      valores_ajustados = fitted(m),
      shapiro_p = shp$p.value, dw_stat = NA, dw_p = NA,
      levene_p = lev, lof_p = lof,
      aic = AIC(m), bic = BIC(m),
      cumple_normalidad       = shp$p.value > 0.05,
      cumple_independencia    = NA,
      cumple_homocedasticidad = if (!is.na(lev)) lev > 0.05 else NA,
      cumple_lof              = lof > 0.05
    )
  }, error = function(e) { resultados$wls <<- list(error = TRUE, mensaje = as.character(e)) })

  # --- GLS ---
  tryCatch({
    m   <- gls(cq ~ log_conc, data = datos,
               weights = varIdent(form = ~ 1 | nivel_factor), na.action = na.omit)
    res <- residuals(m, type = "normalized")
    shp <- shapiro.test(res)
    sat <- gls(cq ~ nivel_factor, data = datos,
               weights = varIdent(form = ~ 1 | nivel_factor), na.action = na.omit)
    lof <- anova(m, sat)$`p-value`[2]
    lev <- leveneTest(res ~ datos$nivel_factor)$`Pr(>F)`[1]
    resultados$gls <- list(
      modelo = m, intercepto = coef(m)[1], pendiente = coef(m)[2],
      residuos = res, residuos_std = res / sd(res, na.rm = TRUE),
      valores_ajustados = fitted(m),
      shapiro_p = shp$p.value, dw_stat = NA, dw_p = NA,
      levene_p = lev, lof_p = lof,
      aic = AIC(m), bic = BIC(m),
      cumple_normalidad       = shp$p.value > 0.05,
      cumple_independencia    = NA,
      cumple_homocedasticidad = lev > 0.05,
      cumple_lof              = lof > 0.05
    )
  }, error = function(e) { resultados$gls <<- list(error = TRUE, mensaje = as.character(e)) })

  # --- Selección automática ---
  if (metodo == "auto") {
    validos <- names(resultados)[sapply(resultados, function(x) !isTRUE(x$error))]
    if (length(validos) > 0) {
      scores <- sapply(validos, function(nm) {
        r <- resultados[[nm]]; s <- 0
        if (!is.na(r$cumple_normalidad)       && isTRUE(r$cumple_normalidad))       s <- s + 1
        if (!is.na(r$cumple_lof)              && isTRUE(r$cumple_lof))              s <- s + 1
        if (!is.null(r$cumple_independencia)    && !is.na(r$cumple_independencia)    && isTRUE(r$cumple_independencia))    s <- s + 1
        if (!is.null(r$cumple_homocedasticidad) && !is.na(r$cumple_homocedasticidad) && isTRUE(r$cumple_homocedasticidad)) s <- s + 1
        s
      })
      candidatos <- names(scores)[scores == max(scores)]
      if (length(candidatos) > 1) {
        aics <- sapply(candidatos, function(nm) resultados[[nm]]$aic)
        metodo_sel <- candidatos[which.min(aics)]
      } else metodo_sel <- candidatos[1]
    } else metodo_sel <- "ols"
  } else {
    metodo_sel <- metodo
    if (isTRUE(resultados[[metodo_sel]]$error)) metodo_sel <- "ols"
  }

  resultados$metodo_seleccionado <- metodo_sel
  resultados$datos               <- datos
  resultados
}

calcular_repetibilidad <- function(datos) {
  datos %>%
    group_by(concentracion, nivel) %>%
    summarise(n = n(), media_cq = mean(cq, na.rm = TRUE),
              sd_cq = sd(cq, na.rm = TRUE),
              cv = (sd_cq / media_cq) * 100, .groups = "drop")
}

calcular_lod <- function(datos) {
  dm <- datos %>%
    mutate(detectado = if_else(resultado == "POSITIVO", 1L, 0L),
           log_conc  = log10(concentracion)) %>%
    filter(!is.na(log_conc), is.finite(log_conc))

  tryCatch({
    m    <- glm(detectado ~ log_conc, data = dm, family = binomial)
    b    <- coef(m)
    lod50  <- 10^(-b[1] / b[2])
    lod95  <- 10^((log(19) - b[1]) / b[2])
    lod100 <- dm %>% group_by(concentracion) %>%
      summarise(p = mean(detectado), .groups = "drop") %>%
      filter(p == 1) %>% pull(concentracion) %>% min()
    list(modelo = m, lod_50 = lod50, lod_95 = lod95, lod_100 = lod100)
  }, error = function(e) list(modelo = NULL, lod_50 = NA, lod_95 = NA, lod_100 = NA))
}



# ============================================================
# UI
# ============================================================

ui <- dashboardPage(
  skin = "blue",

  dashboardHeader(
    title = tags$span(icon("dna"), " Validación qPCR"),
    titleWidth = 270,
    tags$li(class = "dropdown",
      tags$style(HTML("
        .main-header .logo {
          font-size: 17px; font-weight: bold;
          background: linear-gradient(135deg, #0D47A1, #1976D2) !important;
          letter-spacing: 0.5px;
        }
        .main-header .navbar { background: linear-gradient(135deg, #1565C0, #1E88E5) !important; }
        .skin-blue .main-sidebar { background-color: #0D47A1 !important; }
        .skin-blue .sidebar-menu > li > a { color: #BBDEFB !important; font-size: 13px; }
        .skin-blue .sidebar-menu > li.active > a,
        .skin-blue .sidebar-menu > li:hover > a {
          background-color: #1565C0 !important; border-left: 3px solid #42A5F5 !important; color: white !important;
        }
        .skin-blue .treeview-menu > li > a { color: #90CAF9 !important; font-size: 12px; }
        .skin-blue .treeview-menu > li.active > a,
        .skin-blue .treeview-menu > li:hover > a { background-color: #1976D2 !important; color: white !important; }
        .content-wrapper { background-color: #EEF2FF !important; }
        .box { border-radius: 8px; box-shadow: 0 2px 8px rgba(0,0,0,.08); }
        .box-header { border-radius: 8px 8px 0 0; }
        .badge-ok   { background:#2e7d32; color:white; padding:4px 10px; border-radius:12px; font-size:12px; font-weight:bold; }
        .badge-fail { background:#c62828; color:white; padding:4px 10px; border-radius:12px; font-size:12px; font-weight:bold; }
        .badge-na   { background:#546e7a; color:white; padding:4px 10px; border-radius:12px; font-size:12px; font-weight:bold; }
        .panel-card { background:white; border-radius:8px; padding:16px; margin:8px 0; border-left:4px solid #1976D2; box-shadow:0 1px 4px rgba(0,0,0,.06); }
        .metric-box { background:#f3f8ff; border-radius:8px; padding:14px; text-align:center; border:1px solid #BBDEFB; margin:4px; }
        .metric-val { font-size:26px; font-weight:bold; color:#1565C0; }
        .metric-lab { font-size:11px; color:#546e7a; text-transform:uppercase; letter-spacing:.5px; }
        .user-tag   { padding:12px 16px; color:#90CAF9; font-size:12px; }

        .estado-ok   { color:#2e7d32; font-weight:bold; }
        .estado-fail { color:#c62828; font-weight:bold; }
        .gum-box { background:linear-gradient(135deg,#e8f5e9,#f1f8e9); border:1px solid #a5d6a7; border-radius:8px; padding:16px; margin:6px 0; text-align:center; }
        .gum-val  { font-size:28px; font-weight:bold; color:#1b5e20; }
        .gum-lab  { font-size:11px; color:#388e3c; text-transform:uppercase; letter-spacing:.5px; }
        .u-comp   { background:#fff8e1; border:1px solid #ffe082; border-radius:6px; padding:10px 14px; margin:4px 0; }
        .formula-box { background:#f3e5f5; border-left:4px solid #7b1fa2; border-radius:4px; padding:12px; margin:10px 0; font-family:monospace; font-size:13px; color:#4a148c; }

      ")),
      tags$div(class = "user-tag",
               tags$strong("Diana Brito Hoyos", style="color:white; display:block; font-size:13px;"),
               tags$strong("Ejemplo demostrativo", style="color:#90CAF9; display:block; font-size:12px;"),
      )
    )
  ),

  dashboardSidebar(
    width = 270,
    sidebarMenu(
      id = "tabs",
      menuItem("⚙️  Configuración",          tabName = "config",        icon = icon("sliders-h")),
      menuItem("📈  Panel de Eficiencia",     icon = icon("chart-line"),
        menuSubItem("Curva Estándar",          tabName = "curva",         icon = icon("bezier-curve")),
        menuSubItem("Linealidad",              tabName = "linealidad",    icon = icon("ruler")),
        menuSubItem("Repetibilidad & LOQ",     tabName = "repetibilidad", icon = icon("sync-alt"))
      ),
      menuItem("🔬  Panel LOD",               tabName = "lod",           icon = icon("microscope")),
      menuItem("📐  Precision Intermedia & GUM", tabName = "precision_int", icon = icon("ruler-combined")),
      menuItem("📋  Conclusiones",            tabName = "conclusiones",  icon = icon("clipboard-check")),
      menuItem("📚  Bibliografía y Limitaciones", tabName = "bibliografia",  icon = icon("book"))
    )
  ),

  dashboardBody(
    tabItems(

      # ================================================================
      # CONFIGURACIÓN
      # ================================================================
      tabItem(tabName = "config",
        fluidRow(
          # Parámetros
          box(title = "Parámetros del Método", status = "primary", solidHeader = TRUE, width = 6,
            fluidRow(
              column(6, textInput("patogeno", "Patógeno:", value = "Pathogen X")),
              column(6, textInput("gen",      "Gen objetivo:", value = "Gen XXX"))
            ),
            hr(),
            h4(icon("check-circle"), " Criterios de Aceptación"),
            fluidRow(
              column(6, numericInput("ef_min",   "Eficiencia mín (%)",  value = 90,   min = 70,  max = 100, step = 1)),
              column(6, numericInput("ef_max",   "Eficiencia máx (%)",  value = 110,  min = 100, max = 130, step = 1))
            ),
            numericInput("r2_min", "R² mínimo", value = 0.98, min = 0.90, max = 1, step = 0.01, width = "50%"),
            fluidRow(
              column(6, numericInput("pend_min", "Pendiente mín", value = -3.6, step = 0.1)),
              column(6, numericInput("pend_max", "Pendiente máx", value = -3.1, step = 0.1))
            ),
            numericInput("cv_max", "CV máximo (%)", value = 5, min = 1, max = 20, width = "50%"),
            selectInput("metodo_ajuste", "Método de regresión:",
                        choices = c("Automático (recomendado)" = "auto",
                                    "OLS – Mínimos cuadrados ordinarios"  = "ols",
                                    "WLS – Mínimos cuadrados ponderados"  = "wls",
                                    "GLS – Mínimos cuadrados generalizados" = "gls"),
                        selected = "auto")
          ),

          # Datos
          box(title = "Datos de Entrada", status = "success", solidHeader = TRUE, width = 6,

            # Ejemplo
            div(style = "background:linear-gradient(135deg,#e8f5e9,#f1f8e9); border:1px solid #a5d6a7; border-radius:8px; padding:18px; margin-bottom:16px;",
              h4(icon("flask"), " Datos de Ejemplo – qPCR"),
              tags$ul(style="margin:8px 0 12px 0; padding-left:20px;",
                tags$li(strong("Eficiencia:"), " 7 niveles de concentración × 3 réplicas (N1–N7)"),
                tags$li(strong("LOD:"), " 5 concentraciones × 10 réplicas c/u")
              ),
              actionButton("btn_ejemplo", "📥  Cargar Datos de Ejemplo",
                           class = "btn-success btn-lg", style = "width:100%; font-size:15px;")
            ),

            hr(),
            h4(icon("upload"), " Cargar Datos Propios (CSV)"),
            p(style="font-size:12px; color:#546e7a;",
              "Columnas requeridas — ",
              strong("Eficiencia:"), " nivel, concentración, cq |",
              strong(" LOD:"), " concentración, resultado (POSITIVO/NEGATIVO), cq"
            ),
            fileInput("file_ef",  "Datos de Eficiencia:",  accept = ".csv", placeholder = "archivo .csv"),
            fileInput("file_lod", "Datos de LOD:",         accept = ".csv", placeholder = "archivo .csv"),
            fileInput("file_pi",  "Datos Precision Intermedia:", accept = ".csv", placeholder = "archivo .csv"),
            p(style="font-size:11px; color:#546e7a;", strong("Precisión Intermedia:"), " día, operador, nivel, concentración, cq"),

            hr(),
            uiOutput("estado_datos"),
            br(),
            actionButton("btn_analizar", "▶  Correr Análisis Completo",
                         class = "btn-primary btn-lg",
                         style = "width:100%; font-size:16px; font-weight:bold; border-radius:6px;")
          )
        )
      ),

      # ================================================================
      # CURVA ESTÁNDAR
      # ================================================================
      tabItem(tabName = "curva",
        fluidRow(
          # Métricas pequeñas arriba
          uiOutput("ui_metric_boxes")
        ),
        fluidRow(
          box(title = "Curva Estándar", status = "primary", solidHeader = TRUE, width = 8,
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_curva_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_curva", height = "420px")),
          box(title = "Métricas de Desempeño", status = "success", solidHeader = TRUE, width = 4,
            uiOutput("ui_metricas_badges"),
            hr(),
            uiOutput("tabla_metricas"))
        )
      ),

      # ================================================================
      # LINEALIDAD
      # ================================================================
      tabItem(tabName = "linealidad",
        fluidRow(
          box(title = "Comparación de Métodos de Regresión", status = "primary", solidHeader = TRUE, width = 12,
            uiOutput("ui_metodo_seleccionado"),
            br(),
            DTOutput("tabla_comparacion_metodos"),
            br(),
            div(style="background:#E3F2FD; border-left:4px solid #1976D2; padding:12px; border-radius:4px; font-size:13px;",
              strong("Métodos: "),
              "OLS – Mínimos cuadrados ordinarios (varianza constante) | ",
              "WLS – Mínimos cuadrados ponderados (diferentes varianzas por nivel) | ",
              "GLS – Mínimos cuadrados generalizados (estructura de varianza heterogénea)"
            )
          )
        ),
        fluidRow(
          box(title = "Verificación de Supuestos del Modelo Seleccionado",
              status = "warning", solidHeader = TRUE, width = 12,
            div(style="background:#FFF8E1; border-left:4px solid #FFC107; padding:12px; border-radius:4px; font-size:13px; margin-bottom:12px;",
              strong("Criterio:"), " p > 0.05 indica cumplimiento del supuesto en todos los tests."
            ),
            DTOutput("tabla_supuestos")
          )
        ),
        fluidRow(
          box(title = "Diagnóstico de Residuos", status = "info", solidHeader = TRUE, width = 12,
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_residuos_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_residuos", height = "700px"))
        )
      ),

      # ================================================================
      # REPETIBILIDAD & LOQ
      # ================================================================
      tabItem(tabName = "repetibilidad",
        fluidRow(
          box(title = "Repetibilidad por Nivel de Concentración",
              status = "primary", solidHeader = TRUE, width = 8,
            DTOutput("tabla_repetibilidad")),
          box(title = "Límite de Cuantificación (LOQ)",
              status = "success", solidHeader = TRUE, width = 4,
            div(style="background:#E8F5E9; border-left:4px solid #2e7d32; padding:12px; border-radius:4px; font-size:13px; margin-bottom:12px;",
              strong("LOQ:"), " la MENOR concentración del rango dinámico que aún puede cuantificarse",
              " con precisión aceptable (CV < criterio). Por debajo del LOQ solo hay detección cualitativa.",
              br(), br(),
              strong("Nota:"), " a concentraciones altas el CV suele ser muy bajo; el LOQ marca la frontera",
              " inferior del rango de cuantificación confiable."
            ),
            uiOutput("ui_loq")
          )
        ),
        fluidRow(
          box(title = "Dispersión de Cq por Nivel (datos crudos)",
              status = "warning", solidHeader = TRUE, width = 12,
            div(style="background:#FFF8E1; border-left:4px solid #FFC107; padding:10px; border-radius:4px; font-size:12px; margin-bottom:10px;",
              "Cada punto es una réplica. La dispersión visual por nivel permite identificar",
              " dónde la variabilidad empieza a aumentar (zona de transición al LOD)."),
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_cqraw_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_cq_raw", height = "320px"))
        ),
        fluidRow(
          box(title = "Coeficiente de Variación (CV) por Nivel",
              status = "info", solidHeader = TRUE, width = 12,
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_cv_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_cv", height = "360px"))
        )
      ),

      # ================================================================
      # PANEL LOD
      # ================================================================
      tabItem(tabName = "lod",
        fluidRow(
          box(title = "Resumen por Nivel de Concentracion", status = "primary", solidHeader = TRUE, width = 12,
            div(style="background:#E3F2FD; border-left:4px solid #1976D2; padding:12px; border-radius:4px; font-size:13px; margin-bottom:10px;",
              strong("Tabla resumen:"), " muestra para cada concentración evaluada cuántas réplicas fueron",
              " POSITIVO y NEGATIVO, la proporcion de deteccion, y si alcanza LOD 100% (100% deteccion).",
              br(),
              strong("LOD 100%"), " = menor concentracion donde TODAS las replicas fueron positivas.",
              " El cut-off Cq se calcula en ese nivel."
            ),
            DTOutput("tabla_resumen_lod")
          )
        ),
        fluidRow(
          box(title = "Punto de Corte (Cut-off Cq)", status = "warning", solidHeader = TRUE, width = 4,
            div(style="background:#FFF3E0; border-left:4px solid #E65100; padding:12px; border-radius:4px; font-size:13px; margin-bottom:10px;",
              strong("Definición:"), " se toma el nivel de MENOR concentración donde el 100% de las réplicas",
              " fueron positivas (LOD 100%). En ese nivel:",
              br(),
              "Cut-off = Media_Cq + 2 × DE_Cq",
              br(), br(),
              "Muestras con Cq por DEBAJO del cut-off se clasifican como POSITIVAS."
            ),
            uiOutput("ui_cutoff"),
            hr(),
            DTOutput("tabla_cutoff")
          ),
          box(title = "Límites de Detección (Regresión Logística)", status = "primary", solidHeader = TRUE, width = 8,
            div(style="background:#E3F2FD; border-left:4px solid #1976D2; padding:12px; border-radius:4px; font-size:13px; margin-bottom:10px;",
              strong("Modelo logistico:"), " logit(p) = b0 + b1 * log10(concentracion)",
              br(),
              "LOD 50% (analítico): concentración donde p = 0.50 — umbral analítico mínimo.",
              br(),
              "LOD 95% (diagnóstico): concentración donde p = 0.95 — umbral recomendado para uso rutinario.",
              br(),
              strong("LOD 100% (experimental):"), " valor observado directamente en la tabla de arriba."
            ),
            DTOutput("tabla_lod"),
            br(),
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_lod_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_lod", height = "380px")
          )
        )
      ),


      # ================================================================
      # PRECISION INTERMEDIA & GUM
      # ================================================================
      tabItem(tabName = "precision_int",
        fluidRow(
          box(title = "Diseño Detectado Automáticamente", status = "primary", solidHeader = TRUE, width = 12,
            uiOutput("ui_diseno_pi")
          )
        ),
        fluidRow(
          box(title = "Datos Utilizados en el Análisis", status = "info", solidHeader = TRUE, width = 12,
            div(style="background:#E3F2FD; border-left:4px solid #1976D2; padding:10px; border-radius:4px; font-size:13px; margin-bottom:10px;",
              strong("Datos crudos"), " ingresados para la precisión intermedia. ",
              "Los factores resaltados en el panel de arriba son los que se usarán para construir el modelo ANOVA."
            ),
            DTOutput("tabla_pi_datos")
          )
        ),
        fluidRow(
          box(title = "Prueba de efecto del factor principal (ANOVA)", status = "warning", solidHeader = TRUE, width = 12,
            uiOutput("ui_anova_titulo_pi"),
            DTOutput("tabla_anova_pi"),
            br(),
            DTOutput("tabla_ftest_pi")
          )
        ),
        fluidRow(
          box(title = "Componentes de Varianza por Nivel", status = "info", solidHeader = TRUE, width = 6,
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_compvar_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_componentes_varianza", height = "340px")),
          box(title = "Cq por factor(es) detectados (datos crudos)", status = "primary", solidHeader = TRUE, width = 6,
            selectInput("pi_nivel_sel", "Seleccionar nivel:", choices = NULL),
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_piraw_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_pi_raw", height = "300px")
          )
        ),
        fluidRow(
          box(title = "📋 Procedimiento Paso a Paso — Cálculo de Incertidumbre",
              status = "primary", solidHeader = TRUE, width = 12,
            div(style="background:#E3F2FD; border-left:4px solid #1976D2; padding:10px 14px;
                        border-radius:4px; font-size:13px; margin-bottom:14px;",
              icon("info-circle"), " Selecciona el nivel en el selector de arriba para ver ",
              "el procedimiento completo con ecuaciones y valores reales de ese nivel."
            ),
            uiOutput("ui_procedimiento_pi")
          )
        ),
        fluidRow(
          box(title = "📊 Resultados por Nivel — Incertidumbre Individual",
              status = "success", solidHeader = TRUE, width = 12,
            div(style="background:#E8F5E9; border-left:4px solid #2e7d32; padding:10px 14px;
                        border-radius:4px; font-size:13px; margin-bottom:12px;",
              strong("¿Qué muestra esta tabla?"), " Para cada nivel de concentración evaluado se ",
              "calcula un ANOVA independiente y se estiman los componentes de varianza. ",
              "Esto permite ver si la variabilidad del método cambia a lo largo del rango dinámico."
            ),
            fluidRow(
              column(4, div(class = "gum-box",
                div(class = "gum-lab", "Factor de cobertura k"),
                div(class = "gum-val", "2"),
                div(style="font-size:11px; color:#546e7a;", "Aprox. 95% confianza")
              )),
              column(4, uiOutput("ui_gum_summary_u")),
              column(4, uiOutput("ui_gum_summary_U"))
            ),
            br(),
            DTOutput("tabla_gum"),
            br(),
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_gumbarras_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_gum_barras", height = "380px")
          )
        ),
        fluidRow(
          box(title = "Presupuesto de Incertidumbre (Uncertainty Budget)", status = "primary", solidHeader = TRUE, width = 12,
            div(style="background:#e8f5e9; border-left:4px solid #2e7d32; padding:12px; border-radius:4px; margin-bottom:12px;",
              strong("Interpretación: "), "El presupuesto de incertidumbre desglosa la contribución relativa de cada fuente de variabilidad. ",
              "Una fuente que contribuye >70% del total debe ser el foco de mejora para reducir la incertidumbre global."
            ),
            div(style = "text-align:right; margin-bottom:4px;",
              downloadButton("dl_budget_png", "⬇ PNG", class = "btn-xs btn-default")),
            plotOutput("plot_budget", height = "360px")
          )
        )
      ),

      # ================================================================
      # BIBLIOGRAFÍA Y LIMITACIONES
      # ================================================================
      tabItem(tabName = "bibliografia",
        fluidRow(
          box(title = "📚 Referencias Normativas y Bibliografía", status = "primary", solidHeader = TRUE, width = 12,
            div(style="font-size:13px; line-height:1.9;",
              h4(icon("file-alt"), " Normas internacionales base"),
              tags$ul(
                tags$li(strong("ISO 20395:2019"), " — Biotechnology. Requirements for evaluating the performance of quantification methods for nucleic acid target sequences — qPCR and dPCR. ISO, Ginebra, Suiza."),
                tags$li(strong("ISO 98 (GUM)"), " — Evaluation of measurement data — Guide to the expression of uncertainty in measurement."),
                tags$li(strong("EURACHEM/CITAC CG 4:2012"), " — Quantifying Uncertainty in Analytical Measurement, 3.ª ed. EURACHEM.")
              ),
              hr(),
              h4(icon("calculator"), " Métodos estadísticos utilizados"),
              tags$ul(
                tags$li(strong("Regresión OLS, WLS y GLS:"), " ajuste de la curva estándar según la estructura de varianza detectada."),
                tags$li(strong("Test de Shapiro-Wilk:"), " Shapiro W.W., Wilk M.B. (1965). An analysis of variance test for normality. Biometrika, 52(3), 591–611."),
                tags$li(strong("Test de Durbin-Watson:"), " evaluación de independencia de residuos."),
                tags$li(strong("Test de Levene:"), " evaluación de homocedasticidad entre niveles."),
                tags$li(strong("Regresión logística (LOD):"), " modelamiento probabilístico de la detección según concentración."),
                tags$li(strong("Método EMS (Expected Mean Squares):"), " estimación de componentes de varianza según Cornfield y Tukey (1956).")
              )
            )
          )
        ),
        fluidRow(
          box(title = "⚠️ Limitaciones de la Aplicación", status = "warning", solidHeader = TRUE, width = 12,
            div(style="font-size:13px; line-height:1.9;",
              h4(icon("exclamation-triangle"), " Limitaciones metodológicas y de uso"),
              tags$ol(
                tags$li(strong("Supuestos estadísticos no resueltos automáticamente:"), " La app informa si los supuestos (normalidad, homocedasticidad, independencia, falta de ajuste) se cumplen, pero ", strong("no corrige"), " las violaciones detectadas. Cuando un supuesto falla, el usuario debe evaluar si el modelo sigue siendo válido o si son necesarias transformaciones adicionales."),
                tags$li(strong("Falta de ajuste (LoF):"), " Si el test es significativo (p < 0.05), la relación Cq vs log₁₀(concentración) puede no ser lineal. La app reporta este resultado pero no ofrece modelos no lineales alternativos."),
                tags$li(strong("Balance del diseño experimental:"), " Los cálculos EMS/ANOVA asumen diseños balanceados. Con diseños muy desbalanceados los estimados pueden ser sesgados."),
                tags$li(strong("Factor de cobertura fijo k = 2:"), " La incertidumbre expandida siempre usa k = 2 (~95%). Para muestras pequeñas sería necesaria la distribución t de Student con los grados de libertad efectivos de Welch-Satterthwaite, lo cual esta herramienta no implementa."),
                tags$li(strong("Independencia de las fuentes de incertidumbre:"), " La propagación cuadrática GUM asume fuentes estadísticamente independientes. La correlación entre factores puede sesgar la incertidumbre combinada."),
                tags$li(strong("Regresión logística para LOD:"), " Asume una relación monotónica entre probabilidad de detección y log(concentración). Con datos escasos el ajuste puede ser inestable."),
                tags$li(strong("Un valor de incertidumbre por nivel:"), " No se evalúa formalmente si la variabilidad cambia significativamente entre niveles (heteroscedasticidad a lo largo del rango dinámico)."),
                tags$li(strong("Sin validación de coherencia de datos:"), " La app no verifica que los datos sean biológicamente plausibles. Es responsabilidad del usuario revisar la calidad de los datos antes del análisis.")
              ),
              hr(),
              div(style="background:#E3F2FD; border-left:4px solid #1976D2; padding:12px; border-radius:6px; font-size:12px;",
                icon("info-circle"), strong(" Nota:"), " El informe HTML de la pestaña Conclusiones puede convertirse a PDF usando ",
                strong("Ctrl+P → Guardar como PDF"), " en el navegador."
              )
            )
          )
        ),
        fluidRow(
          box(title = "👤 Sobre esta Herramienta", status = "success", solidHeader = TRUE, width = 12,
            div(style="font-size:14px; line-height:2; text-align:center; padding:16px;",
              div(style="font-size:22px; font-weight:bold; color:#0D47A1; margin-bottom:6px;",
                  "Diana Marcela Brito Hoyos"),
              div(style="font-size:15px; color:#546e7a;",
                  "Data Analyst"),
              div(style="font-size:15px; color:#546e7a;",
              div(style="font-size:15px; color:#546e7a;",
              br(),
              div(style="font-size:12px; color:#546e7a; border:1px solid #e0e0e0; border-radius:8px; padding:12px; display:inline-block;",
                  "Aplicación desarrollada para la validación de métodos qPCR", br(),
                  "conforme a ISO 20395:2020 y Guía GUM ISO 98 ")
            )
          )
        )
      ),

      # ================================================================
      # CONCLUSIONES
      # ================================================================
      tabItem(tabName = "conclusiones",
        fluidRow(
          box(title = "Informe Descargable (HTML)", status = "success", solidHeader = TRUE, width = 12,
            fluidRow(
              column(8,
                p("Genera un informe completo con todos los paneles de validación, resultados de incertidumbre GUM y conclusiones."),
                p(style="font-size:12px; color:#546e7a;",
                  icon("info-circle"), " El archivo se descarga en formato HTML. Para obtener un PDF,",
                  " ábralo en su navegador y use ", strong("Ctrl+P"), " → Guardar como PDF.")
              ),
              column(4,
                downloadButton("descargar_html", "Descargar Informe HTML",
                               class = "btn-success btn-lg",
                               style = "width:100%; font-weight:bold;")
              )
            )
          )
        ),
        fluidRow(
          box(title = "Resultado de la Validación", status = "primary", solidHeader = TRUE, width = 12,
            uiOutput("ui_veredicto"))
        ),
        fluidRow(
          box(title = "Estado de los Paneles", status = "info", solidHeader = TRUE, width = 6,
            uiOutput("ui_paneles")),
          box(title = "Parámetros del Método Validado", status = "success", solidHeader = TRUE, width = 6,
            uiOutput("ui_parametros"))
        ),
        fluidRow(
          box(title = "Recomendaciones", status = "warning", solidHeader = TRUE, width = 12,
            uiOutput("ui_recomendaciones"))
        )
      )
    )
  )
)

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {

  rv <- reactiveValues(df_ef = NULL, df_lod = NULL, df_pi = NULL)

  # --- Cargar ejemplo ---
  observeEvent(input$btn_ejemplo, {
    rv$df_ef  <- datos_eficiencia_ej
    rv$df_lod <- datos_lod_ej
    rv$df_pi  <- datos_precision_int_ej
    showNotification("Datos de ejemplo cargados correctamente. Puede ejecutar el análisis.", type = "message", duration = 5)
  })

  # --- Cargar CSVs propios ---
  observeEvent(input$file_ef,  { rv$df_ef  <- read.csv(input$file_ef$datapath,  stringsAsFactors = FALSE) })
  observeEvent(input$file_lod, { rv$df_lod <- read.csv(input$file_lod$datapath, stringsAsFactors = FALSE) })
  observeEvent(input$file_pi,  { rv$df_pi  <- read.csv(input$file_pi$datapath,  stringsAsFactors = FALSE) })

  # --- Estado datos ---
  output$estado_datos <- renderUI({
    iconOk   <- function(txt) tags$li(span(icon("check-circle"), " ", txt, class = "estado-ok"))
    iconPend <- function(txt) tags$li(span(icon("clock"), " ", txt, style = "color:#546e7a;"))
    tags$ul(style="list-style:none; padding:0; margin:0;",
      if (!is.null(rv$df_ef))  iconOk("Eficiencia cargada \u2014 requerida")
        else iconPend("Eficiencia: no cargada \u2014 requerida"),
      if (!is.null(rv$df_lod)) iconOk("LOD cargado (opcional)")
        else iconPend("LOD: no cargado \u2014 opcional"),
      if (!is.null(rv$df_pi))  iconOk("Precisión intermedia cargada (opcional)")
        else iconPend("Precisión intermedia: no cargada \u2014 opcional")
    )
  })

  # ---- ANÁLISIS REACTIVO ----
  # Solo df_ef es obligatorio; LOD y PI son opcionales.
  analisis <- eventReactive(input$btn_analizar, {
    req(rv$df_ef)
    withProgress(message = "Ejecutando análisis...", value = 0, {
      incProgress(0.15, detail = "Curva estándar...")
      metricas <- calcular_metricas_curva(rv$df_ef)

      incProgress(0.30, detail = "Linealidad OLS / WLS / GLS...")
      linealidad <- tryCatch(
        analizar_linealidad_completa(rv$df_ef, metodo = input$metodo_ajuste),
        error = function(e) NULL
      )

      incProgress(0.30, detail = "Repetibilidad...")
      repet <- calcular_repetibilidad(rv$df_ef)

      # LOD solo si hay datos
      lod_res <- if (!is.null(rv$df_lod)) {
        incProgress(0.20, detail = "LOD (regresión logística)...")
        tryCatch(calcular_lod(rv$df_lod),
                 error = function(e) list(modelo=NULL, lod_50=NA, lod_95=NA, lod_100=NA))
      } else {
        list(modelo = NULL, lod_50 = NA, lod_95 = NA, lod_100 = NA)
      }

      incProgress(0.05, detail = "Listo.")
      list(metricas = metricas, linealidad = linealidad,
           repet = repet, lod_res = lod_res)
    })
  })

  # ================================================================
  # CURVA ESTÁNDAR
  # ================================================================

  output$ui_metric_boxes <- renderUI({
    req(analisis())
    m <- analisis()$metricas
    fluidRow(
      column(3, div(class = "metric-box",
        div(class = "metric-val", sprintf("%.3f", m$pendiente)),
        div(class = "metric-lab", "Pendiente"))),
      column(3, div(class = "metric-box",
        div(class = "metric-val", sprintf("%.4f", m$r2)),
        div(class = "metric-lab", "R²"))),
      column(3, div(class = "metric-box",
        div(class = "metric-val", sprintf("%.1f%%", m$eficiencia)),
        div(class = "metric-lab", "Eficiencia"))),
      column(3, div(class = "metric-box",
        div(class = "metric-val", sprintf("%.2f", m$intercepto)),
        div(class = "metric-lab", "Intercepto")))
    )
  })

  output$plot_curva <- renderPlot({
    req(analisis(), rv$df_ef)
    m  <- analisis()$metricas
    df <- rv$df_ef

    ggplot(df, aes(x = log10(concentracion), y = cq)) +
      geom_point(size = 3.5, color = COLOR_PRINCIPAL, alpha = 0.75) +
      geom_smooth(method = "lm", se = TRUE,
                  color = COLOR_PRINCIPAL, fill = COLOR_PRINCIPAL, alpha = 0.12) +
      annotate("label",
               x = min(log10(df$concentracion)) + 0.1,
               y = max(df$cq) - 0.3,
               label = sprintf("y = %.3fx + %.3f\nR² = %.4f\nEficiencia = %.1f%%",
                               m$pendiente, m$intercepto, m$r2, m$eficiencia),
               hjust = 0, vjust = 1, size = 4.2, fontface = "bold",
               fill = "white", color = "#1a1a1a", label.size = 0.3) +
      scale_x_continuous(labels = function(x) paste0("10^", x)) +
      labs(title = paste("Curva Estándar –", input$patogeno),
           subtitle = paste("Gen objetivo:", input$gen),
           x = "log₁₀(Concentración)", y = "Cq") +
      theme_minimal(base_size = 13) +
      theme(plot.title    = element_text(face = "bold", size = 15, color = "#0D47A1"),
            plot.subtitle = element_text(color = "#546e7a", size = 11),
            panel.grid.minor = element_blank())
  })

  output$ui_metricas_badges <- renderUI({
    req(analisis())
    m <- analisis()$metricas
    ok_pend <- m$pendiente >= input$pend_min & m$pendiente <= input$pend_max
    ok_r2   <- m$r2 >= input$r2_min
    ok_ef   <- m$eficiencia >= input$ef_min & m$eficiencia <= input$ef_max
    badge <- function(ok) span(if (ok) "✓ Cumple" else "✗ No cumple",
                               class = if (ok) "badge-ok" else "badge-fail")
    tagList(
      div(class = "panel-card", style = "border-left-color:#1976D2;",
        div(strong("Pendiente"), style="font-size:12px; color:#546e7a;"),
        div(sprintf("%.4f", m$pendiente), style="font-size:20px; font-weight:bold; color:#0D47A1;"),
        div(paste("Criterio:", input$pend_min, "a", input$pend_max)), badge(ok_pend)
      ),
      div(class = "panel-card", style = "border-left-color:#1976D2;",
        div(strong("R²"), style="font-size:12px; color:#546e7a;"),
        div(sprintf("%.4f", m$r2), style="font-size:20px; font-weight:bold; color:#0D47A1;"),
        div(paste("Criterio: ≥", input$r2_min)), badge(ok_r2)
      ),
      div(class = "panel-card", style = "border-left-color:#1976D2;",
        div(strong("Eficiencia"), style="font-size:12px; color:#546e7a;"),
        div(sprintf("%.1f%%", m$eficiencia), style="font-size:20px; font-weight:bold; color:#0D47A1;"),
        div(paste("Criterio:", input$ef_min, "-", input$ef_max, "%")), badge(ok_ef)
      )
    )
  })

  output$tabla_metricas <- renderUI({
    req(analisis(), rv$df_ef)
    m  <- analisis()$metricas

    filas <- list(
      list("N puntos",      nrow(rv$df_ef),   "\u2265 5",
           nrow(rv$df_ef) >= 5),
      list("Pendiente",     round(m$pendiente, 4),
           paste(input$pend_min, "a", input$pend_max),
           m$pendiente >= input$pend_min & m$pendiente <= input$pend_max),
      list("R\u00b2",       round(m$r2, 4),   paste("\u2265", input$r2_min),
           m$r2 >= input$r2_min),
      list("Eficiencia (%)", round(m$eficiencia, 2),
           paste(input$ef_min, "-", input$ef_max, "%"),
           m$eficiencia >= input$ef_min & m$eficiencia <= input$ef_max)
    )

    make_row <- function(f, even) {
      ok    <- f[[4]]
      bg    <- if (even) "#f8f9ff" else "white"
      icono <- if (ok) "\u2713" else "\u2717"
      col   <- if (ok) "#2e7d32" else "#c62828"
      tags$tr(style = paste0("background:", bg, ";"),
        tags$td(style = "padding:7px 8px; font-size:12px; color:#37474f; white-space:nowrap;",
                as.character(f[[1]])),
        tags$td(style = "padding:7px 8px; font-size:12px; font-weight:bold; color:#1565C0; text-align:right;",
                as.character(f[[2]])),
        tags$td(style = "padding:7px 8px; font-size:11px; color:#546e7a; text-align:center; white-space:nowrap;",
                as.character(f[[3]])),
        tags$td(style = paste0("padding:7px 8px; font-size:14px; font-weight:bold;",
                               "text-align:center; color:", col, ";"),
                icono)
      )
    }

    tags$table(
      style = "width:100%; border-collapse:collapse; table-layout:fixed;",
      tags$thead(
        tags$tr(style = "background:#1565C0; color:white;",
          tags$th(style = "padding:7px 8px; font-size:11px; width:36%; text-align:left;",  "Par\u00e1metro"),
          tags$th(style = "padding:7px 8px; font-size:11px; width:22%; text-align:right;", "Valor"),
          tags$th(style = "padding:7px 8px; font-size:11px; width:28%; text-align:center;","Criterio"),
          tags$th(style = "padding:7px 8px; font-size:11px; width:14%; text-align:center;","\u2714")
        )
      ),
      tags$tbody(
        lapply(seq_along(filas), function(i) make_row(filas[[i]], i %% 2 == 0))
      )
    )
  })

  # ================================================================
  # LINEALIDAD
  # ================================================================

  output$ui_metodo_seleccionado <- renderUI({
    req(analisis()$linealidad)
    l <- analisis()$linealidad
    div(class = "alert alert-info",
        icon("info-circle"), strong("  Método seleccionado: "),
        tags$span(toupper(l$metodo_seleccionado),
                  style = "font-size:16px; color:#0D47A1; font-weight:bold;"),
        "  — elegido por mayor cumplimiento de supuestos y menor AIC.")
  })

  output$tabla_comparacion_metodos <- renderDT({
    req(analisis()$linealidad)
    l <- analisis()$linealidad
    filas <- lapply(c("ols", "wls", "gls"), function(nm) {
      r <- l[[nm]]; if (isTRUE(r$error)) return(NULL)
      etiq <- if (nm == l$metodo_seleccionado) paste0(toupper(nm), " ★") else toupper(nm)
      data.frame(
        Metodo      = etiq,
        Intercepto  = round(r$intercepto, 4),
        Pendiente   = round(r$pendiente, 4),
        `R2`        = round(if (!is.null(r$r2)) r$r2 else NA_real_, 4),
        AIC         = round(r$aic, 2),
        `Shapiro p` = round(r$shapiro_p, 4),
        `DW p`      = round(if (!is.null(r$dw_p)) r$dw_p else NA_real_, 4),
        `Levene p`  = round(r$levene_p, 4),
        `LOF p`     = round(r$lof_p, 4),
        check.names = FALSE
      )
    })
    df <- do.call(rbind, filas)
    datatable(df, options = list(dom = 't', scrollX = TRUE), rownames = FALSE)
  })

  output$tabla_supuestos <- renderDT({
    req(analisis()$linealidad)
    l  <- analisis()$linealidad
    rs <- l[[l$metodo_seleccionado]]
    df <- data.frame(
      Supuesto  = c("Normalidad de residuos", "Independencia de residuos",
                    "Homocedasticidad", "Ausencia de falta de ajuste (LoF)"),
      Prueba    = c("Shapiro-Wilk", "Durbin-Watson", "Levene", "ANOVA LoF"),
      `Valor p` = round(c(
        rs$shapiro_p,
        if (!is.null(rs$dw_p))    rs$dw_p    else NA_real_,
        if (!is.null(rs$levene_p)) rs$levene_p else NA_real_,
        rs$lof_p), 4),
      Criterio  = rep("> 0.05", 4),
      Cumple    = c(
        rs$cumple_normalidad,
        if (!is.null(rs$cumple_independencia))    rs$cumple_independencia    else NA,
        if (!is.null(rs$cumple_homocedasticidad)) rs$cumple_homocedasticidad else NA,
        rs$cumple_lof),
      check.names = FALSE
    )
    df$Cumple <- ifelse(is.na(df$Cumple), "N/A", ifelse(df$Cumple, "✓ Sí", "✗ No"))
    datatable(df, options = list(dom = 't'), rownames = FALSE)
  })

  output$plot_residuos <- renderPlot({
    req(analisis()$linealidad)
    l  <- analisis()$linealidad
    rs <- l[[l$metodo_seleccionado]]
    d  <- l$datos
    dp <- data.frame(ajustados = rs$valores_ajustados, res = rs$residuos,
                     res_std = rs$residuos_std, nivel = d$nivel_factor) %>%
      mutate(orden = row_number())

    p1 <- ggplot(dp, aes(ajustados, res_std)) +
      geom_point(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
      geom_hline(yintercept = c(-2, 2), linetype = "dotted", alpha = .4) +
      geom_smooth(method = "loess", se = FALSE, color = "orange", linewidth = .8) +
      labs(title = "Residuos vs Ajustados", x = "Valores ajustados", y = "Residuos std.") + theme_minimal()

    p2 <- ggplot(dp, aes(sample = res_std)) +
      stat_qq(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
      stat_qq_line(color = "red", linetype = "dashed") +
      labs(title = "Q-Q Plot (Normalidad)", x = "Cuantiles teóricos", y = "Cuantiles muestrales") + theme_minimal()

    p3 <- ggplot(dp, aes(ajustados, sqrt(abs(res_std)))) +
      geom_point(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
      geom_smooth(method = "loess", se = FALSE, color = "orange", linewidth = .8) +
      labs(title = "Scale-Location", x = "Valores ajustados", y = "√|Residuos std.|") + theme_minimal()

    p4 <- ggplot(dp, aes(res_std)) +
      geom_histogram(aes(y = after_stat(density)), bins = 12,
                     fill = COLOR_PRINCIPAL, alpha = .6, color = "white") +
      geom_density(color = "red", linewidth = 1) +
      stat_function(fun = dnorm, args = list(mean = 0, sd = 1),
                    color = "navy", linetype = "dashed", linewidth = 1) +
      labs(title = "Distribución de Residuos", x = "Residuos std.", y = "Densidad") + theme_minimal()

    p5 <- ggplot(dp, aes(orden, res_std)) +
      geom_point(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
      geom_line(alpha = .3, color = COLOR_PRINCIPAL) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
      labs(title = "Residuos vs Orden (Independencia)", x = "Orden de observación", y = "Residuos std.") + theme_minimal()

    p6 <- ggplot(dp, aes(nivel, res_std)) +
      geom_boxplot(fill = COLOR_PRINCIPAL, alpha = .6) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
      labs(title = "Residuos por Nivel (Homocedasticidad)", x = "Nivel", y = "Residuos std.") +
      theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

    grid.arrange(p1, p2, p3, p4, p5, p6, ncol = 2,
                 top = paste("Diagnóstico de Residuos –", toupper(l$metodo_seleccionado)))
  })

  # ================================================================
  # REPETIBILIDAD & LOQ
  # ================================================================

  output$tabla_repetibilidad <- renderDT({
    req(analisis())
    df <- analisis()$repet %>%
      mutate(Clasif = ifelse(cv < input$cv_max, "Aceptable", "Cuestionable")) %>%
      transmute(Concentracion = concentracion, Nivel = nivel, n,
                `Media Cq` = round(media_cq, 3),
                DE = round(sd_cq, 4),
                `CV (%)` = round(cv, 2), Clasif)
    datatable(df, options = list(dom = 't', pageLength = 15), rownames = FALSE)
  })

  output$ui_loq <- renderUI({
    req(analisis())
    # LOQ = MENOR concentracion con CV aceptable (slice_min sobre las que pasan el criterio)
    # Esto define la frontera inferior del rango de cuantificacion
    loq <- tryCatch(
      analisis()$repet %>% filter(cv < input$cv_max) %>% slice_min(concentracion, n = 1),
      error = function(e) NULL
    )
    todas <- tryCatch(analisis()$repet, error = function(e) NULL)
    if (is.null(loq) || nrow(loq) == 0) {
      return(div(class = "alert alert-warning",
                 "No se pudo establecer LOQ con el criterio actual."))
    }
    n_falla <- if (!is.null(todas)) sum(todas$cv >= input$cv_max, na.rm = TRUE) else 0
    tagList(
      div(style = "background:#E8F5E9; border-radius:8px; padding:18px; text-align:center;",
          div(class = "metric-lab", "LOQ — Limite de Cuantificacion"),
          div(class = "metric-val", style = "color:#2e7d32; font-size:32px;", loq$concentracion),
          div(style = "color:#546e7a; margin-top:6px;",
              strong("Nivel: "), loq$nivel, br(),
              strong("CV en LOQ = "), sprintf("%.2f%%", loq$cv), " < criterio ", input$cv_max, "%"
          )
      ),
      br(),
      div(style="background:#f1f8e9; border-radius:6px; padding:12px; font-size:13px;",
          strong("Rango de cuantificacion: "), loq$concentracion, " hasta ",
          if (!is.null(todas)) max(todas$concentracion, na.rm=TRUE) else "N/A",
          br(),
          if (n_falla > 0)
            span(style="color:#c62828;", n_falla, " nivel(es) por debajo del LOQ no cumplen CV < ", input$cv_max, "%")
          else
            span(style="color:#2e7d32;", "Todos los niveles del rango cumplen el criterio de CV")
      )
    )
  })

  output$plot_cq_raw <- renderPlot({
    req(rv$df_ef, analisis())
    df    <- rv$df_ef
    repet <- analisis()$repet
    loq_conc <- tryCatch(
      repet %>% filter(cv < input$cv_max) %>% slice_min(concentracion, n = 1) %>% pull(concentracion),
      error = function(e) NA_real_
    )
    loq_val <- if (length(loq_conc) > 0 && !is.na(loq_conc[1])) loq_conc[1] else -Inf
    df2 <- df %>%
      mutate(etiq     = paste0(nivel, "\n(", format(concentracion, scientific = TRUE, digits = 1), ")"),
             en_rango = concentracion >= loq_val)
    ggplot(df2, aes(x = reorder(etiq, concentracion), y = cq)) +
      geom_jitter(aes(color = en_rango), width = 0.15, size = 3, alpha = 0.8) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.5,
                   color = "#1565C0", linewidth = 0.8) +
      stat_summary(fun.data = function(x) data.frame(y    = mean(x),
                                                     ymin = mean(x) - sd(x),
                                                     ymax = mean(x) + sd(x)),
                   geom = "errorbar", width = 0.3,
                   color = "#1565C0", linewidth = 0.8) +
      scale_color_manual(values = c("TRUE" = "#2e7d32", "FALSE" = "#c62828"),
                         labels = c("TRUE" = "En rango LOQ", "FALSE" = "Bajo LOQ"), name = "") +
      labs(title = "Valores Cq por nivel (puntos = réplicas, barra = media ± 1 SD)",
           subtitle = "Verde: dentro del rango de cuantificación | Rojo: por debajo del LOQ",
           x = "Nivel / Concentración", y = "Cq") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "top", plot.title = element_text(face = "bold"),
            axis.text.x = element_text(size = 9))
  })

  output$plot_cv <- renderPlot({
    req(analisis())
    df <- analisis()$repet %>%
      mutate(etiq = paste0(nivel, "\n(", format(concentracion, scientific = TRUE, digits = 1), ")"))
    ggplot(df, aes(x = reorder(etiq, concentracion), y = cv, fill = cv < input$cv_max)) +
      geom_col(alpha = .85, width = .65) +
      geom_hline(yintercept = input$cv_max, linetype = "dashed", color = "#c62828", linewidth = 1.1) +
      geom_text(aes(label = paste0(round(cv, 1), "%")), vjust = -0.4, fontface = "bold", size = 4) +
      scale_fill_manual(values = c("TRUE" = "#2e7d32", "FALSE" = "#c62828"),
                        labels = c("TRUE" = "Cumple", "FALSE" = "No cumple"), name = "") +
      labs(title = "CV por Nivel de Concentración",
           subtitle = paste0("Línea roja: criterio CV < ", input$cv_max, "%"),
           x = "Nivel / Concentración", y = "CV (%)") +
      theme_minimal(base_size = 13) +
      theme(legend.position = "top", plot.title = element_text(face = "bold"),
            axis.text.x = element_text(size = 10))
  })

  # ================================================================
  # PANEL LOD
  # ================================================================

  lod100_cutoff <- reactive({
    if (is.null(rv$df_lod)) return(list(conc = NA, cutoff = NA, stats = NULL))
    c100 <- rv$df_lod %>%
      group_by(concentracion) %>%
      summarise(pp = mean(resultado == "POSITIVO", na.rm = TRUE), .groups = "drop") %>%
      filter(pp == 1) %>% slice_min(concentracion, n = 1) %>% pull(concentracion)
    if (length(c100) == 0) return(list(conc = NA, cutoff = NA, stats = NULL))
    cts <- rv$df_lod %>%
      filter(concentracion == c100, !is.na(cq)) %>%
      summarise(n = n(), media = mean(cq), sd = sd(cq), cutoff = mean(cq) + 2 * sd(cq))
    list(conc = c100, cutoff = cts$cutoff, stats = cts)
  })

  output$tabla_resumen_lod <- renderDT({
    if (is.null(rv$df_lod)) {
      return(datatable(data.frame(Mensaje = "No hay datos LOD cargados."),
                       options = list(dom = "t"), rownames = FALSE))
    }
    df <- rv$df_lod %>%
      group_by(concentracion) %>%
      summarise(
        n_total    = n(),
        n_positivo = sum(resultado == "POSITIVO", na.rm = TRUE),
        n_negativo = sum(resultado == "NEGATIVO", na.rm = TRUE),
        prop_det   = round(n_positivo / n_total, 4),
        prop_pct   = paste0(round(n_positivo / n_total * 100, 1), "%"),
        .groups = "drop"
      ) %>%
      arrange(desc(concentracion)) %>%
      mutate(
        LOD_flag = case_when(
          prop_det == 1.0 ~ "LOD 100% (candidato cut-off)",
          prop_det >= 0.95 ~ "LOD 95% zona",
          prop_det >= 0.50 ~ "LOD 50% zona",
          TRUE             ~ "Por debajo LOD"
        )
      )
    datatable(df %>% transmute(
        Concentracion = concentracion,
        `N total` = n_total, `N positivo` = n_positivo, `N negativo` = n_negativo,
        `Proporcion det.` = prop_pct, `Categoria LOD` = LOD_flag),
      options = list(dom = 't', pageLength = 15, scrollX = TRUE),
      rownames = FALSE
    )
  })

  output$ui_cutoff <- renderUI({
    ct <- lod100_cutoff()
    if (is.null(ct) || is.na(ct$cutoff)) {
      return(div(class = "alert alert-info", "No hay datos LOD cargados o no se pudo calcular el cut-off."))
    }
    div(style = "background:#FFF3E0; border-radius:8px; padding:18px; text-align:center;",
        div(class = "metric-lab", "Cut-off Cq"),
        div(class = "metric-val", style = "color:#E65100; font-size:34px;",
            round(ct$cutoff, 2)),
        div(style = "color:#546e7a; margin-top:6px;",
            paste0("Muestras con Cq < ", round(ct$cutoff, 2), " \u2192 POSITIVO"))
    )
  })

  output$tabla_cutoff <- renderDT({
    ct <- lod100_cutoff(); cts <- ct$stats
    if (is.null(ct) || is.na(ct$cutoff))
      return(datatable(data.frame(Mensaje="Sin datos LOD"), options=list(dom="t"), rownames=FALSE))
    if (is.null(cts)) return(datatable(data.frame(Mensaje = "Sin datos")))
    df <- data.frame(
      Parametro = c("Concentracion LOD100", "N replicas", "Media Cq", "DE Cq", "Cut-off"),
      Valor     = round(c(ct$conc, cts$n, cts$media, cts$sd, cts$cutoff), 4),
      Formula   = c("-", "-", "mean(Cq)", "sd(Cq)", "Media + 2*DE")
    )
    datatable(df, options = list(dom = 't'), rownames = FALSE)
  })

  output$tabla_lod <- renderDT({
    req(analisis())
    lod <- analisis()$lod_res
    if (is.null(lod) || (is.na(lod$lod_50) && is.null(lod$modelo))) {
      return(datatable(data.frame(Mensaje = "No hay datos LOD cargados."),
                       options = list(dom = "t"), rownames = FALSE))
    }
    df <- data.frame(
      `Tipo LOD`  = c("LOD 50%", "LOD 95%", "LOD 100%"),
      Valor       = round(c(lod$lod_50, lod$lod_95, lod$lod_100), 5),
      Descripcion = c(
        "Concentración con 50% de probabilidad de detección",
        "Concentración con 95% de probabilidad de detección",
        "Menor concentración con 100% de detección experimental"
      ),
      check.names = FALSE
    )
    datatable(df, options = list(dom = 't'), rownames = FALSE)
  })

  output$plot_lod <- renderPlot({
    req(analisis())
    if (is.null(rv$df_lod)) {
      plot.new(); text(0.5, 0.5, "No hay datos LOD cargados.", cex = 1.4, col = "#546e7a")
      return(invisible(NULL))
    }
    lod  <- analisis()$lod_res
    prop <- rv$df_lod %>%
      group_by(concentracion) %>%
      summarise(n = n(), n_det = sum(resultado == "POSITIVO", na.rm = TRUE),
                prop = n_det / n, .groups = "drop")

    p <- ggplot(prop, aes(x = concentracion, y = prop)) +
      geom_point(size = 4.5, color = COLOR_PRINCIPAL, alpha = .8) +
      geom_hline(yintercept = c(.5, .95), linetype = "dashed", alpha = .5,
                 color = c("orange", "red")) +
      annotate("text", x = max(prop$concentracion) * 0.9, y = .52,
               label = "50%", color = "orange", fontface = "bold", size = 4) +
      annotate("text", x = max(prop$concentracion) * 0.9, y = .97,
               label = "95%", color = "red", fontface = "bold", size = 4) +
      scale_x_log10(labels = scales::trans_format("log10", scales::math_format(10^.x))) +
      scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, .2), limits = c(0, 1.05)) +
      labs(title = "Curva de Probabilidad de Detección (Regresión Logística Sigmoidal)",
           x = "Concentración (escala log₁₀)", y = "Proporción detectada") +
      theme_minimal(base_size = 13) +
      theme(plot.title = element_text(face = "bold", color = "#0D47A1"))

    if (!is.null(lod$modelo)) {
      conc_seq  <- 10^seq(log10(min(prop$concentracion[prop$concentracion > 0])),
                          log10(max(prop$concentracion)), length.out = 300)
      pred_d    <- data.frame(concentracion = conc_seq, log_conc = log10(conc_seq))
      pred_d$prob <- predict(lod$modelo, newdata = pred_d, type = "response")

      p <- p +
        geom_line(data = pred_d, aes(x = concentracion, y = prob),
                  color = COLOR_PRINCIPAL, linewidth = 1.3) +
        geom_vline(xintercept = lod$lod_50, linetype = "dotted", color = "orange", linewidth = 1) +
        geom_vline(xintercept = lod$lod_95, linetype = "dotted", color = "red",    linewidth = 1) +
        annotate("label",
                 x = min(prop$concentracion) * 2,
                 y = 0.35,
                 label = sprintf("LOD 50%%: %.5f\nLOD 95%%: %.5f\nLOD 100%%: %.4f",
                                 lod$lod_50, lod$lod_95, lod$lod_100),
                 hjust = 0, size = 4, fontface = "bold",
                 fill = "white", color = "#1a1a1a", label.size = 0.3)
    }
    p
  })

  # ================================================================
  # CONCLUSIONES
  # ================================================================

  evaluar_paneles <- reactive({
    req(analisis())
    a  <- analisis()
    m  <- a$metricas
    r  <- a$repet
    l  <- a$linealidad
    rs <- if (!is.null(l)) l[[l$metodo_seleccionado]] else NULL
    list(
      ok_ef  = m$pendiente >= input$pend_min & m$pendiente <= input$pend_max &
               m$r2 >= input$r2_min &
               m$eficiencia >= input$ef_min & m$eficiencia <= input$ef_max,
      ok_lin = if (!is.null(rs)) isTRUE(rs$cumple_lof) & isTRUE(rs$cumple_normalidad) else FALSE,
      ok_rep = !is.na(max(r$cv, na.rm = TRUE)) & max(r$cv, na.rm = TRUE) < input$cv_max,
      a = a, m = m, r = r, l = l, rs = rs,
      tiene_lod = !is.null(rv$df_lod),
      tiene_pi  = !is.null(rv$df_pi)
    )
  })

  output$ui_veredicto <- renderUI({
    req(evaluar_paneles())
    ev       <- evaluar_paneles()
    aprobado <- all(c(ev$ok_ef, ev$ok_lin, ev$ok_rep))
    bg_col   <- if (aprobado) "#E8F5E9" else "#FFEBEE"
    tx_col   <- if (aprobado) "#1b5e20" else "#b71c1c"
    brd_col  <- if (aprobado) "#2e7d32" else "#c62828"
    emoji    <- if (aprobado) "✅" else "❌"
    texto    <- if (aprobado) "VALIDACIÓN COMPLETA – El método cumple todos los criterios"
                else "VALIDACIÓN REQUIERE REVISIÓN – Ver paneles no aprobados"
    div(style = paste0("background:", bg_col, "; border:2px solid ", brd_col,
                       "; border-radius:10px; padding:28px; text-align:center;"),
        h2(paste(emoji, texto),
           style = paste0("color:", tx_col, "; font-weight:bold; margin:0; font-size:22px;"))
    )
  })

  output$ui_paneles <- renderUI({
    req(evaluar_paneles())
    ev <- evaluar_paneles()
    badge <- function(ok) span(if(ok) "✓ APROBADO" else "✗ NO APROBADO",
                               class = if(ok) "badge-ok" else "badge-fail")
    card <- function(...) div(class = "panel-card", ...)

    tagList(
      card(style = if(ev$ok_ef)  "border-left-color:#2e7d32;" else "border-left-color:#c62828;",
           h5(strong("Panel de Eficiencia  "), badge(ev$ok_ef)),
           p(sprintf("R² = %.4f | Eficiencia = %.1f%% | Pendiente = %.3f",
                     ev$m$r2, ev$m$eficiencia, ev$m$pendiente))),
      card(style = if(ev$ok_lin) "border-left-color:#2e7d32;" else "border-left-color:#c62828;",
           h5(strong("Panel de Linealidad  "), badge(ev$ok_lin)),
           if (!is.null(ev$rs))
             p(sprintf("Método: %s | LoF p = %.4f | Shapiro p = %.4f",
                       toupper(ev$l$metodo_seleccionado), ev$rs$lof_p, ev$rs$shapiro_p))
           else p("No calculado")),
      card(style = if(ev$ok_rep) "border-left-color:#2e7d32;" else "border-left-color:#c62828;",
           h5(strong("Panel de Repetibilidad  "), badge(ev$ok_rep)),
           p(sprintf("CV máximo = %.2f%% (criterio < %.0f%%)",
                     max(ev$r$cv, na.rm = TRUE), input$cv_max)))
    )
  })

  output$ui_parametros <- renderUI({
    req(evaluar_paneles())
    ev  <- evaluar_paneles()
    lod <- ev$a$lod_res

    loq_conc <- tryCatch(
      ev$r %>% filter(cv < input$cv_max) %>% slice_min(concentracion, n = 1) %>% pull(concentracion),
      error = function(e) NA
    )
    ct <- lod100_cutoff()

    filas <- list(
      list("LOQ",               ifelse(length(loq_conc) > 0 && !is.na(loq_conc[1]), loq_conc[1], "N/A")),
      list("LOD 95% (diagnóstico)",           ifelse(!is.na(lod$lod_95),  round(lod$lod_95,  5), "N/A")),
      list("LOD 100%",          ifelse(!is.na(lod$lod_100), round(lod$lod_100, 5), "N/A")),
      list("Cut-off Cq",        ifelse(!is.na(ct$cutoff),   round(ct$cutoff,   2), "N/A")),
      list("Método de regresión", if (!is.null(ev$l)) toupper(ev$l$metodo_seleccionado) else "N/A")
    )

    tags$table(style="width:100%; border-collapse:collapse;",
      lapply(filas, function(f) {
        tags$tr(
          tags$td(strong(f[[1]]), style="padding:8px 6px; border-bottom:1px solid #EEF2FF; color:#546e7a; font-size:13px;"),
          tags$td(as.character(f[[2]]),
                  style="padding:8px 6px; border-bottom:1px solid #EEF2FF; font-weight:bold; color:#1565C0; font-size:14px; text-align:right;")
        )
      })
    )
  })

  output$ui_recomendaciones <- renderUI({
    req(evaluar_paneles())
    ev       <- evaluar_paneles()
    aprobado <- all(c(ev$ok_ef, ev$ok_lin, ev$ok_rep))

    if (aprobado) {
      div(class = "alert alert-success",
          h4(icon("check-circle"), " El método cumple todos los criterios de validación"),
          tags$ul(
            tags$li("✅ El método puede implementarse en análisis de rutina."),
            tags$li("✅ Documentar los parámetros validados en el Procedimiento Operativo Estándar (POE)."),

            )
      )
    } else {
      acciones <- c(
        if (!ev$ok_ef)  "[Eficiencia] Revisar rango de concentraciones, temperatura de anillamiento y calidad de los estándares.",
        if (!ev$ok_lin) "[Linealidad] Evaluar valores atípicos en la curva o cambio de rango de cuantificación.",
        if (!ev$ok_rep) paste0("[Repetibilidad] CV > ", input$cv_max, "%. Revisar protocolo de pipeteo, extracción o almacenamiento de reactivos.")
      )
      div(class = "alert alert-warning",
          h4(icon("exclamation-triangle"), " Acciones requeridas antes de implementar el método:"),
          tags$ul(lapply(acciones, tags$li))
      )
    }
  })

  # ============================================================
  # PRECISION INTERMEDIA & GUM
  # ============================================================

  output$tabla_pi_datos <- renderDT({
    if (is.null(rv$df_pi))
      return(datatable(data.frame(Mensaje="No hay datos de Precisión Intermedia cargados."),
                       options=list(dom="t"), rownames=FALSE))
    datatable(rv$df_pi, options = list(pageLength = 10, scrollX = TRUE), rownames = FALSE)
  })

  # --- Resumen del diseño detectado automáticamente ---
  output$ui_diseno_pi <- renderUI({
    if (is.null(rv$df_pi)) return(div(class="alert alert-info",
      "Cargue datos de Precisión Intermedia para ver el diseño detectado."))
    dis <- detectar_diseno_pi()
    df  <- rv$df_pi

    n_niveles  <- length(unique(df$nivel))
    n_obs_tot  <- nrow(df)

    color_tipo <- switch(as.character(dis$n_factores),
      "0" = "#546e7a", "1" = "#1565C0", "#6a1b9a")
    tipo_txt <- if (dis$n_factores == 0) {
      "Sin factores de variabilidad detectados — solo repetibilidad"
    } else if (dis$n_factores == 1) {
      paste0("Un factor: ", strong(dis$factores[1]))
    } else if (dis$tiene_replicas) {
      paste0("FACTORIAL cruzado con interacciones: ",
             paste(dis$factores, collapse = " × "),
             " (réplicas por celda = ", dis$n_rep_celda, ")")
    } else {
      paste0("Aditivo (", paste(dis$factores, collapse = " + "),
             ") — sin réplicas por celda, no se estiman interacciones")
    }

    div(style = paste0("background:#EDE7F6; border-left:5px solid ", color_tipo,
                       "; border-radius:8px; padding:16px; margin-bottom:12px;"),
      h4(icon("microscope"), " Diseño detectado automáticamente",
         style = paste0("color:", color_tipo, "; margin-top:0;")),
      tags$table(style = "width:100%; font-size:13px;",
        tags$tr(
          tags$td(style="padding:4px 10px; color:#546e7a; width:35%;", strong("Factores detectados:")),
          tags$td(style="padding:4px 10px;",
            if (dis$n_factores == 0) em("Ninguno")
            else paste(dis$factores, collapse = ", "))
        ),
        tags$tr(
          tags$td(style="padding:4px 10px; color:#546e7a;", strong("Nº de factores:")),
          tags$td(style="padding:4px 10px; font-weight:bold; color:#1565C0;", dis$n_factores)
        ),
        tags$tr(
          tags$td(style="padding:4px 10px; color:#546e7a;", strong("Tipo de diseño:")),
          tags$td(style="padding:4px 10px;", tipo_txt)
        ),
        tags$tr(
          tags$td(style="padding:4px 10px; color:#546e7a;", strong("Fórmula del modelo:")),
          tags$td(style="padding:4px 10px;",
            tags$code(style="background:#f3e5f5; padding:3px 8px; border-radius:4px; color:#4a148c;",
                      dis$formula_txt))
        ),
        tags$tr(
          tags$td(style="padding:4px 10px; color:#546e7a;", strong("Niveles evaluados:")),
          tags$td(style="padding:4px 10px;",
            paste0(n_niveles, " nivel(es): ",
                   paste(sort(unique(df$nivel)), collapse = ", ")))
        ),
        tags$tr(
          tags$td(style="padding:4px 10px; color:#546e7a;", strong("Observaciones totales:")),
          tags$td(style="padding:4px 10px;", n_obs_tot)
        )
      )
    )
  })

  # ============================================================
  # DETECCIÓN AUTOMÁTICA DE DISEÑO PARA PRECISION INTERMEDIA
  # ============================================================

  detectar_diseno_pi <- reactive({
    if (is.null(rv$df_pi)) return(list(n_factores=0, factores=character(0),
      factor_principal=NA, factor_secundario=NA,
      tiene_replicas=FALSE, formula_txt="cq ~ 1"))
    df <- rv$df_pi
    candidatos <- c("dia", "analista", "operador", "equipo", "lote", "turno")
    factores   <- intersect(candidatos, names(df))
    factores   <- factores[sapply(factores, function(f) length(unique(df[[f]])) >= 2)]
    n_factores <- length(factores)

    # Verificar réplicas por celda (usando primer nivel como proxy)
    n_rep_celda <- 1
    if (n_factores >= 1) {
      primer_nivel <- unique(df$nivel)[1]
      d_test <- df %>% filter(nivel == primer_nivel)
      celdas <- d_test %>% group_by(across(all_of(factores))) %>%
        summarise(n = n(), .groups = "drop")
      n_rep_celda <- min(celdas$n)
    }
    tiene_replicas <- (n_rep_celda >= 2)

    # Fórmula del modelo completo (todos los factores con interacción si hay réplicas)
    fterms <- paste0("factor(", factores, ")")
    formula_txt <- if (n_factores == 0) {
      "cq ~ 1  (sin factores — solo repetibilidad)"
    } else if (n_factores == 1) {
      paste0("cq ~ ", fterms[1])
    } else if (tiene_replicas) {
      paste0("cq ~ ", paste(fterms, collapse = " * "))
    } else {
      paste0("cq ~ ", paste(fterms, collapse = " + "))
    }

    list(
      factores        = factores,
      n_factores      = n_factores,
      tiene_replicas  = tiene_replicas,
      n_rep_celda     = n_rep_celda,
      formula_txt     = formula_txt,
      factor_principal  = if (n_factores > 0) factores[1] else NA_character_,
      factor_secundario = if (n_factores > 1) factores[2] else NA_character_
    )
  })

  # ============================================================
  # FUNCIÓN CENTRAL: extrae TODOS los componentes de varianza
  # mediante el método EMS para modelos de efectos aleatorios
  # balanceados (ISO 5725-3 / GUM)
  # ============================================================
  calcular_componentes_anova <- function(d, factores, tiene_replicas) {
    media   <- mean(d$cq, na.rm = TRUE)
    n_obs   <- nrow(d)
    conc    <- unique(d$concentracion)[1]
    niv     <- unique(d$nivel)[1]

    # --- Sin factores: todo es repetibilidad ---
    if (length(factores) == 0) {
      s2_r <- var(d$cq, na.rm = TRUE)
      comps <- data.frame(fuente = "Repetibilidad (s_r)", varianza = s2_r,
                          sd = sqrt(s2_r), pct = 100, stringsAsFactors = FALSE)
      u_c  <- sqrt(s2_r)
      return(list(nivel = niv, concentracion = conc, media_cq = media, n_obs = n_obs,
                  n_rep = n_obs, n_cells = 1, modelo = "Sin factores",
                  formula = "cq ~ 1", s2_r = s2_r, s2_I = s2_r,
                  componentes = comps, u_c = u_c, U_exp = 2*u_c,
                  U_rel_pct = 2*u_c/abs(media)*100, aov_tabla = NULL))
    }

    # Conteo de niveles por factor y réplicas por celda
    cell_df  <- d %>% group_by(across(all_of(factores))) %>%
      summarise(n = n(), .groups = "drop")
    n_rep    <- min(cell_df$n)   # réplicas por celda
    n_cells  <- nrow(cell_df)
    n_lev    <- sapply(factores, function(f) length(unique(d[[f]])))
    names(n_lev) <- factores

    # Construir y ajustar el modelo ANOVA completo
    fterms      <- paste0("factor(", factores, ")")
    formula_str <- if (length(factores) == 1 || !tiene_replicas)
      paste0("cq ~ ", paste(fterms, collapse = " + "))
    else
      paste0("cq ~ ", paste(fterms, collapse = " * "))

    aov_fit <- tryCatch(aov(as.formula(formula_str), data = d), error = function(e) NULL)
    if (is.null(aov_fit)) return(NULL)

    sm    <- summary(aov_fit)[[1]]
    terms <- trimws(rownames(sm))
    ms    <- setNames(sm[["Mean Sq"]], terms)
    df_v  <- setNames(sm[["Df"]],      terms)
    ms_e  <- ms["Residuals"]
    s2_r  <- ms_e

    # Función auxiliar para recuperar un MS de la tabla
    get_ms <- function(k) if (k %in% names(ms)) ms[[k]] else ms_e

    # ─── 1 FACTOR ────────────────────────────────────────────
    if (length(factores) == 1) {
      f1   <- factores[1]
      n_a  <- n_lev[f1]
      key1 <- fterms[1]
      s2_A <- max(0, (get_ms(key1) - ms_e) / (n_obs / n_a))

      comps <- data.frame(
        fuente   = c("Repetibilidad (s_r)", f1),
        varianza = c(s2_r, s2_A),
        sd       = sqrt(c(s2_r, s2_A)),
        stringsAsFactors = FALSE
      )

    # ─── 2 FACTORES ──────────────────────────────────────────
    } else if (length(factores) == 2) {
      f1 <- factores[1]; f2 <- factores[2]
      n_a <- n_lev[f1];  n_b <- n_lev[f2]
      key1  <- fterms[1]; key2 <- fterms[2]
      key12 <- paste0(fterms[1], ":", fterms[2])

      if (tiene_replicas) {
        # EMS modelo aleatorio 2 factores con interacción:
        # σ²_AB = (MS_AB - MS_e) / n_rep
        # σ²_A  = (MS_A  - MS_AB) / (n_rep * n_b)
        # σ²_B  = (MS_B  - MS_AB) / (n_rep * n_a)
        ms_ab <- get_ms(key12)
        ms_a  <- get_ms(key1);  ms_b <- get_ms(key2)
        s2_AB <- max(0, (ms_ab - ms_e) / n_rep)
        s2_A  <- max(0, (ms_a  - ms_ab) / (n_rep * n_b))
        s2_B  <- max(0, (ms_b  - ms_ab) / (n_rep * n_a))
        comps <- data.frame(
          fuente   = c("Repetibilidad (s_r)", f1, f2, paste0(f1," × ",f2)),
          varianza = c(s2_r, s2_A, s2_B, s2_AB),
          sd       = sqrt(c(s2_r, s2_A, s2_B, s2_AB)),
          stringsAsFactors = FALSE
        )
      } else {
        # Modelo aditivo: sin interacción
        ms_a <- get_ms(key1);  ms_b <- get_ms(key2)
        s2_A <- max(0, (ms_a - ms_e) / n_b)
        s2_B <- max(0, (ms_b - ms_e) / n_a)
        comps <- data.frame(
          fuente   = c("Repetibilidad (s_r)", f1, f2),
          varianza = c(s2_r, s2_A, s2_B),
          sd       = sqrt(c(s2_r, s2_A, s2_B)),
          stringsAsFactors = FALSE
        )
      }

    # ─── 3+ FACTORES (usa los primeros 3) ────────────────────
    } else {
      f1 <- factores[1]; f2 <- factores[2]; f3 <- factores[3]
      n_a <- n_lev[f1];  n_b <- n_lev[f2];  n_c <- n_lev[f3]
      key1   <- fterms[1]; key2 <- fterms[2]; key3 <- fterms[3]
      key12  <- paste0(fterms[1],":",fterms[2])
      key13  <- paste0(fterms[1],":",fterms[3])
      key23  <- paste0(fterms[2],":",fterms[3])
      key123 <- paste0(fterms[1],":",fterms[2],":",fterms[3])

      ms_a  <- get_ms(key1);  ms_b  <- get_ms(key2);  ms_c   <- get_ms(key3)
      ms_ab <- get_ms(key12); ms_ac <- get_ms(key13); ms_bc  <- get_ms(key23)
      ms_abc<- get_ms(key123)

      if (tiene_replicas) {
        # EMS modelo aleatorio 3 factores — fórmulas estándar (Cornfield-Tukey):
        # σ²_ABC = (MS_ABC - MS_e) / n_rep
        # σ²_AB  = (MS_AB  - MS_ABC) / (n_rep * n_c)
        # σ²_AC  = (MS_AC  - MS_ABC) / (n_rep * n_b)
        # σ²_BC  = (MS_BC  - MS_ABC) / (n_rep * n_a)
        # σ²_A   = (MS_A   - MS_AB - MS_AC + MS_ABC) / (n_rep * n_b * n_c)
        # σ²_B   = (MS_B   - MS_AB - MS_BC + MS_ABC) / (n_rep * n_a * n_c)
        # σ²_C   = (MS_C   - MS_AC - MS_BC + MS_ABC) / (n_rep * n_a * n_b)
        s2_ABC <- max(0, (ms_abc - ms_e)  / n_rep)
        s2_AB  <- max(0, (ms_ab  - ms_abc)/ (n_rep * n_c))
        s2_AC  <- max(0, (ms_ac  - ms_abc)/ (n_rep * n_b))
        s2_BC  <- max(0, (ms_bc  - ms_abc)/ (n_rep * n_a))
        s2_A   <- max(0, (ms_a - ms_ab - ms_ac + ms_abc) / (n_rep * n_b * n_c))
        s2_B   <- max(0, (ms_b - ms_ab - ms_bc + ms_abc) / (n_rep * n_a * n_c))
        s2_C   <- max(0, (ms_c - ms_ac - ms_bc + ms_abc) / (n_rep * n_a * n_b))

        comps <- data.frame(
          fuente   = c("Repetibilidad (s_r)",
                       f1, f2, f3,
                       paste0(f1," × ",f2), paste0(f1," × ",f3), paste0(f2," × ",f3),
                       paste0(f1," × ",f2," × ",f3)),
          varianza = c(s2_r, s2_A, s2_B, s2_C, s2_AB, s2_AC, s2_BC, s2_ABC),
          sd       = sqrt(c(s2_r, s2_A, s2_B, s2_C, s2_AB, s2_AC, s2_BC, s2_ABC)),
          stringsAsFactors = FALSE
        )
      } else {
        # Sin réplicas: modelo aditivo de 3 factores
        s2_A <- max(0, (ms_a - ms_e) / (n_b * n_c))
        s2_B <- max(0, (ms_b - ms_e) / (n_a * n_c))
        s2_C <- max(0, (ms_c - ms_e) / (n_a * n_b))
        comps <- data.frame(
          fuente   = c("Repetibilidad (s_r)", f1, f2, f3),
          varianza = c(s2_r, s2_A, s2_B, s2_C),
          sd       = sqrt(c(s2_r, s2_A, s2_B, s2_C)),
          stringsAsFactors = FALSE
        )
      }
    }

    # --- Porcentaje de contribución a la varianza total ---
    s2_I  <- sum(comps$varianza)
    comps$pct <- ifelse(s2_I > 0, round(comps$varianza / s2_I * 100, 1), 0)

    u_c   <- sqrt(s2_I)
    U_exp <- 2 * u_c
    U_rel <- if (abs(media) > 0) U_exp / abs(media) * 100 else NA

    list(
      nivel = niv, concentracion = conc, media_cq = media,
      n_obs = n_obs, n_rep = n_rep, n_cells = n_cells,
      n_lev = n_lev,
      ms_raw = ms, df_raw = df_v,
      modelo  = sub("cq ~ ", "", formula_str),
      formula = formula_str,
      s2_r = s2_r, s2_I = s2_I,
      componentes = comps,
      u_c = u_c, U_exp = U_exp, U_rel_pct = U_rel,
      aov_tabla = sm
    )
  }

  analisis_pi <- reactive({
    if (is.null(rv$df_pi)) return(NULL)
    df  <- rv$df_pi
    dis <- detectar_diseno_pi()
    niveles <- sort(unique(df$nivel))
    res <- lapply(niveles, function(niv) {
      d <- df %>% filter(nivel == niv)
      calcular_componentes_anova(d, dis$factores, dis$tiene_replicas)
    })
    res[!sapply(res, is.null)]
  })

  # ============================================================
  # PROCEDIMIENTO PASO A PASO
  # ============================================================

  output$ui_procedimiento_pi <- renderUI({
    if (is.null(analisis_pi())) return(p("No hay datos de Precisión Intermedia cargados."))
    req(input$pi_nivel_sel)
    res <- analisis_pi()
    dis <- detectar_diseno_pi()

    r <- Filter(function(x) x$nivel == input$pi_nivel_sel, res)
    if (length(r) == 0) return(p("Selecciona un nivel para ver el procedimiento."))
    r <- r[[1]]

    # ── estilos internos ──────────────────────────────────────
    paso_style  <- "background:white; border:1px solid #e0e0e0; border-radius:8px;
                    margin-bottom:18px; overflow:hidden;"
    cab_style   <- function(color) paste0("background:", color, "; color:white; padding:10px 16px;
                                           font-size:14px; font-weight:bold;")
    body_style  <- "padding:14px 18px; font-size:13px; line-height:1.7;"
    ec_gen   <- "background:#EDE7F6; border-left:4px solid #7b1fa2; border-radius:4px;
                 padding:8px 14px; font-family:monospace; font-size:12.5px;
                 color:#4a148c; margin:6px 0;"
    ec_nom   <- "background:#E3F2FD; border-left:4px solid #1565C0; border-radius:4px;
                 padding:8px 14px; font-family:monospace; font-size:12.5px;
                 color:#0D47A1; margin:6px 0;"
    ec_num   <- "background:#FFF8E1; border-left:4px solid #F57F17; border-radius:4px;
                 padding:8px 14px; font-family:monospace; font-size:12.5px;
                 color:#E65100; margin:6px 0;"
    ec_res   <- "background:#E8F5E9; border-left:4px solid #2e7d32; border-radius:4px;
                 padding:8px 14px; font-family:monospace; font-size:13px;
                 font-weight:bold; color:#1b5e20; margin:6px 0;"
    ec_warn  <- "background:#FFEBEE; border-left:4px solid #c62828; border-radius:4px;
                 padding:8px 12px; font-size:12px; color:#b71c1c; margin:4px 0;"
    lbl_gen  <- tags$span(style="font-size:11px;color:#7b1fa2;font-weight:bold;
                                  text-transform:uppercase;letter-spacing:.5px;",
                          "Fórmula genérica (EMS):")
    lbl_nom  <- tags$span(style="font-size:11px;color:#1565C0;font-weight:bold;
                                  text-transform:uppercase;letter-spacing:.5px;",
                          "Con nombres de los factores:")
    lbl_num  <- tags$span(style="font-size:11px;color:#E65100;font-weight:bold;
                                  text-transform:uppercase;letter-spacing:.5px;",
                          "Sustituyendo valores del ANOVA:")
    lbl_res  <- tags$span(style="font-size:11px;color:#2e7d32;font-weight:bold;
                                  text-transform:uppercase;letter-spacing:.5px;",
                          "Resultado:")

    fmt <- function(x) formatC(round(x, 5), format="f", digits=5)

    candidatos_todos <- c("dia","analista","operador","equipo","lote","turno")
    df_pi <- rv$df_pi %>% filter(nivel == r$nivel)

    # ─── extraer MS del ANOVA ─────────────────────────────────
    ms   <- r$ms_raw
    dfs  <- r$df_raw
    ms_e <- ms["Residuals"]
    fts  <- dis$factores
    n_f  <- dis$n_factores
    n_r  <- r$n_rep
    nl   <- r$n_lev
    get_ms <- function(k) if (k %in% names(ms)) ms[[k]] else ms_e
    fk <- if (n_f > 0) paste0("factor(", fts, ")") else character(0)

    # ─── función para bloque de un componente ─────────────────
    bloque_comp <- function(sigma_nombre, s2_val, generica, con_nombres, con_numeros,
                            numerador_val, denominador_val, truncado) {
      s_val    <- sqrt(s2_val)
      tagList(
        div(style="border:1px solid #e0e0e0; border-radius:6px; padding:12px 14px; margin:8px 0; background:#fafafa;",
          p(style="font-weight:bold; color:#37474f; font-size:13px; margin:0 0 8px 0;",
            "🔹 ", sigma_nombre),
          lbl_gen,  div(style=ec_gen,  generica),
          lbl_nom,  div(style=ec_nom,  con_nombres),
          lbl_num,  div(style=ec_num,  con_numeros),
          if (truncado) div(style=ec_warn,
            "⚠ El numerador resultó negativo (", round(numerador_val, 5),
            "). Esto indica que el efecto NO supera el error de muestreo. ",
            "La estimación se trunca a 0 → este factor no aporta variabilidad detectable."
          ),
          lbl_res,  div(style=ec_res,
            sigma_nombre, " = ", fmt(s2_val),
            "   →   s = √", fmt(s2_val), " = ", fmt(s_val), " Cq")
        )
      )
    }

    # ═══════════════════════════════════════════════════════
    # PASO 1 — FACTORES DETECTADOS
    # ═══════════════════════════════════════════════════════
    paso1 <- div(style=paso_style,
      div(style=cab_style("#1565C0"), "PASO 1 — Factores detectados y modelo elegido"),
      div(style=body_style,
        p(style="margin-bottom:10px;",
          "Se revisaron todos los candidatos estándar de variabilidad. ",
          "Para incluir un factor debe: ", strong("(a)"), " estar como columna en los datos, ",
          "y ", strong("(b)"), " tener ≥ 2 niveles distintos."),
        tags$table(style="width:100%; border-collapse:collapse; font-size:12.5px;",
          tags$thead(tags$tr(
            tags$th(style="background:#1565C0;color:white;padding:6px 10px;text-align:left;", "Candidato"),
            tags$th(style="background:#1565C0;color:white;padding:6px 10px;text-align:left;", "¿En datos?"),
            tags$th(style="background:#1565C0;color:white;padding:6px 10px;text-align:left;", "Niveles"),
            tags$th(style="background:#1565C0;color:white;padding:6px 10px;text-align:left;", "Decisión"),
            tags$th(style="background:#1565C0;color:white;padding:6px 10px;text-align:left;", "Razón")
          )),
          tags$tbody(
            lapply(candidatos_todos, function(cand) {
              en_datos <- cand %in% names(rv$df_pi)
              n_niv    <- if (en_datos) length(unique(rv$df_pi[[cand]])) else 0
              incluido <- cand %in% fts
              bg_row   <- if (incluido) "#E8F5E9" else "#FAFAFA"
              icono    <- if (incluido) "✅ INCLUIDO" else "⛔ EXCLUIDO"
              razon    <- if (!en_datos) "Columna no encontrada en los datos"
                         else if (n_niv < 2) paste0("Solo ", n_niv, " nivel — necesita ≥2")
                         else "Tiene ≥2 niveles distintos"
              tags$tr(style=paste0("background:", bg_row, ";"),
                tags$td(style="padding:5px 10px; font-weight:bold;", cand),
                tags$td(style="padding:5px 10px;", if(en_datos) "✔ Sí" else "✘ No"),
                tags$td(style="padding:5px 10px;", if(n_niv>0) n_niv else "—"),
                tags$td(style=paste0("padding:5px 10px; font-weight:bold; color:",
                          if(incluido)"#2e7d32" else "#546e7a", ";"), icono),
                tags$td(style="padding:5px 10px; color:#546e7a;", razon)
              )
            })
          )
        ),
        br(),
        div(style="background:#E3F2FD; border-radius:6px; padding:10px 14px; margin-top:4px;",
          strong("Réplicas por celda: "), r$n_rep,
          if (r$n_rep >= 2)
            tags$span(style="color:#2e7d32; font-weight:bold;",
              " → Con réplicas: se puede estimar la interacción entre factores.")
          else
            tags$span(style="color:#c62828; font-weight:bold;",
              " → Sin réplicas por celda: modelo aditivo (sin interacciones)."),
          br(), br(),
          strong("Modelo ajustado: "),
          tags$code(style="background:#f3e5f5;padding:3px 8px;border-radius:3px;color:#4a148c;",
                    r$formula)
        )
      )
    )

    # ═══════════════════════════════════════════════════════
    # PASO 2 — TABLA ANOVA
    # ═══════════════════════════════════════════════════════
    aov_df <- as.data.frame(r$aov_tabla)
    aov_df[["Fuente"]] <- rownames(r$aov_tabla)
    paso2 <- div(style=paso_style,
      div(style=cab_style("#37474F"), "PASO 2 — Tabla ANOVA del modelo"),
      div(style=body_style,
        p("El ANOVA descompone la variabilidad total en partes atribuibles a cada fuente. ",
          "Las ", strong("Medias Cuadráticas (MS)"), " son las que se usarán en el ",
          "siguiente paso para estimar cada componente de varianza."),
        tags$table(style="width:100%; border-collapse:collapse; font-size:12.5px;",
          tags$thead(tags$tr(
            tags$th(style="background:#37474F;color:white;padding:6px 10px;text-align:left;", "Fuente"),
            tags$th(style="background:#37474F;color:white;padding:6px 10px;text-align:right;", "Gl"),
            tags$th(style="background:#37474F;color:white;padding:6px 10px;text-align:right;", "SC"),
            tags$th(style="background:#37474F;color:white;padding:6px 10px;text-align:right;", "MC (MS)"),
            tags$th(style="background:#37474F;color:white;padding:6px 10px;text-align:right;", "F"),
            tags$th(style="background:#37474F;color:white;padding:6px 10px;text-align:right;", "p-valor")
          )),
          tags$tbody(
            lapply(seq_len(nrow(aov_df)), function(i) {
              fuente <- aov_df[["Fuente"]][i]
              es_res <- fuente == "Residuals"
              bg     <- if(es_res) "#ECEFF1" else if(i%%2==0) "#F5F5F5" else "white"
              fc     <- if(es_res) "#546e7a" else "#1a1a2e"
              p_val  <- aov_df[["Pr(>F)"]][i]
              p_txt  <- if(is.na(p_val)) "—" else
                        if(p_val < 0.001) "< 0.001 ***" else
                        if(p_val < 0.01)  sprintf("%.4f **", p_val) else
                        if(p_val < 0.05)  sprintf("%.4f *", p_val)  else
                        sprintf("%.4f", p_val)
              tags$tr(style=paste0("background:",bg,"; color:",fc,";"),
                tags$td(style="padding:5px 10px; font-family:monospace; font-weight:bold;",
                        gsub("factor\\(|\\)", "", fuente)),
                tags$td(style="padding:5px 10px; text-align:right;",
                        aov_df[["Df"]][i]),
                tags$td(style="padding:5px 10px; text-align:right;",
                        round(aov_df[["Sum Sq"]][i], 5)),
                tags$td(style="padding:5px 10px; text-align:right; font-weight:bold; color:#7b1fa2;",
                        round(aov_df[["Mean Sq"]][i], 5)),
                tags$td(style="padding:5px 10px; text-align:right;",
                        if(is.na(aov_df[["F value"]][i])) "—" else round(aov_df[["F value"]][i],3)),
                tags$td(style="padding:5px 10px; text-align:right;", p_txt)
              )
            })
          )
        ),
        div(style="font-size:11px; color:#546e7a; margin-top:8px;",
            "*** p<0.001 | ** p<0.01 | * p<0.05 | MS_Residuos = error puro (repetibilidad)")
      )
    )

    # ═══════════════════════════════════════════════════════
    # PASO 3 — COMPONENTES DE VARIANZA (EMS)
    # ═══════════════════════════════════════════════════════
    comps_items <- list()

    # ── s²_r (repetibilidad) ──────────────────────────────
    comps_items[[1]] <- bloque_comp(
      sigma_nombre  = "σ²_r  (Repetibilidad — error residual puro)",
      s2_val        = r$s2_r,
      generica      = "σ²_r = MS_Residuos",
      con_nombres   = "σ²_r = MS_Residuos",
      con_numeros   = paste0("σ²_r = ", fmt(ms_e)),
      numerador_val = ms_e, denominador_val = 1, truncado = FALSE
    )

    if (n_f == 1) {
      f1 <- fts[1]; n_a <- nl[f1]
      ms_a <- get_ms(fk[1])
      n_por_grupo <- r$n_obs / n_a
      crudo <- (ms_a - ms_e) / n_por_grupo
      comps_items[[2]] <- bloque_comp(
        sigma_nombre  = paste0("σ²_", f1, "  (efecto entre niveles de '", f1, "')"),
        s2_val        = r$componentes$varianza[2],
        generica      = "σ²_A = (MS_A − MS_e) / n",
        con_nombres   = paste0("σ²_", f1, " = (MS_", f1, " − MS_Residuos) / (N_obs / n_", f1, ")"),
        con_numeros   = paste0("σ²_", f1, " = (", fmt(ms_a), " − ", fmt(ms_e), ") / ",
                               "(", r$n_obs, " / ", n_a, ")  =  ", fmt(ms_a - ms_e),
                               " / ", fmt(n_por_grupo), "  =  ", fmt(crudo)),
        numerador_val = ms_a - ms_e, denominador_val = n_por_grupo, truncado = crudo < 0
      )

    } else if (n_f == 2) {
      f1 <- fts[1]; f2 <- fts[2]
      n_a <- nl[f1]; n_b <- nl[f2]
      ms_a  <- get_ms(fk[1]); ms_b <- get_ms(fk[2])
      ms_ab <- get_ms(paste0(fk[1],":",fk[2]))

      if (dis$tiene_replicas) {
        c_AB <- ms_ab - ms_e;  v_AB <- c_AB / n_r
        c_A  <- ms_a  - ms_ab; v_A  <- c_A  / (n_r * n_b)
        c_B  <- ms_b  - ms_ab; v_B  <- c_B  / (n_r * n_a)
        # AB
        comps_items[[2]] <- bloque_comp(
          paste0("σ²_", f1, "×", f2, "  (interacción ", f1, " × ", f2, ")"),
          r$componentes$varianza[4],
          "σ²_AB = (MS_AB − MS_e) / n_rep",
          paste0("σ²_", f1, "×", f2, " = (MS_", f1, ":", f2, " − MS_Residuos) / n_rep"),
          paste0("σ²_", f1, "×", f2, " = (", fmt(ms_ab), " − ", fmt(ms_e), ") / ", n_r,
                 "  =  ", fmt(c_AB), " / ", n_r, "  =  ", fmt(v_AB)),
          c_AB, n_r, v_AB < 0)
        # A
        comps_items[[3]] <- bloque_comp(
          paste0("σ²_", f1, "  (efecto principal '", f1, "')"),
          r$componentes$varianza[2],
          "σ²_A = (MS_A − MS_AB) / (n_rep × n_B)",
          paste0("σ²_", f1, " = (MS_", f1, " − MS_", f1, ":", f2, ") / (n_rep × n_", f2, ")"),
          paste0("σ²_", f1, " = (", fmt(ms_a), " − ", fmt(ms_ab), ") / (", n_r, " × ", n_b,
                 ")  =  ", fmt(c_A), " / ", n_r*n_b, "  =  ", fmt(v_A)),
          c_A, n_r*n_b, v_A < 0)
        # B
        comps_items[[4]] <- bloque_comp(
          paste0("σ²_", f2, "  (efecto principal '", f2, "')"),
          r$componentes$varianza[3],
          "σ²_B = (MS_B − MS_AB) / (n_rep × n_A)",
          paste0("σ²_", f2, " = (MS_", f2, " − MS_", f1, ":", f2, ") / (n_rep × n_", f1, ")"),
          paste0("σ²_", f2, " = (", fmt(ms_b), " − ", fmt(ms_ab), ") / (", n_r, " × ", n_a,
                 ")  =  ", fmt(c_B), " / ", n_r*n_a, "  =  ", fmt(v_B)),
          c_B, n_r*n_a, v_B < 0)
      } else {
        c_A <- ms_a - ms_e; v_A <- c_A / n_b
        c_B <- ms_b - ms_e; v_B <- c_B / n_a
        comps_items[[2]] <- bloque_comp(
          paste0("σ²_", f1), r$componentes$varianza[2],
          "σ²_A = (MS_A − MS_e) / n_B",
          paste0("σ²_", f1, " = (MS_", f1, " − MS_Residuos) / n_", f2),
          paste0("σ²_", f1, " = (", fmt(ms_a), " − ", fmt(ms_e), ") / ", n_b,
                 "  =  ", fmt(c_A), " / ", n_b, "  =  ", fmt(v_A)),
          c_A, n_b, v_A < 0)
        comps_items[[3]] <- bloque_comp(
          paste0("σ²_", f2), r$componentes$varianza[3],
          "σ²_B = (MS_B − MS_e) / n_A",
          paste0("σ²_", f2, " = (MS_", f2, " − MS_Residuos) / n_", f1),
          paste0("σ²_", f2, " = (", fmt(ms_b), " − ", fmt(ms_e), ") / ", n_a,
                 "  =  ", fmt(c_B), " / ", n_a, "  =  ", fmt(v_B)),
          c_B, n_a, v_B < 0)
      }

    } else if (n_f >= 3) {
      f1 <- fts[1]; f2 <- fts[2]; f3 <- fts[3]
      n_a <- nl[f1]; n_b <- nl[f2]; n_c <- nl[f3]
      ms_a   <- get_ms(fk[1]); ms_b  <- get_ms(fk[2]); ms_c   <- get_ms(fk[3])
      ms_ab  <- get_ms(paste0(fk[1],":",fk[2]))
      ms_ac  <- get_ms(paste0(fk[1],":",fk[3]))
      ms_bc  <- get_ms(paste0(fk[2],":",fk[3]))
      ms_abc <- get_ms(paste0(fk[1],":",fk[2],":",fk[3]))

      if (dis$tiene_replicas) {
        c_ABC <- ms_abc - ms_e
        c_AB  <- ms_ab  - ms_abc; c_AC <- ms_ac - ms_abc; c_BC <- ms_bc - ms_abc
        c_A   <- ms_a - ms_ab - ms_ac + ms_abc
        c_B   <- ms_b - ms_ab - ms_bc + ms_abc
        c_C   <- ms_c - ms_ac - ms_bc + ms_abc

        comps_items[[2]] <- bloque_comp(
          paste0("σ²_", f1, "×", f2, "×", f3, "  (interacción triple)"),
          r$componentes$varianza[8],
          "σ²_ABC = (MS_ABC − MS_e) / n_rep",
          paste0("σ²_", f1,"×",f2,"×",f3," = (MS_",f1,":",f2,":",f3," − MS_Residuos) / n_rep"),
          paste0("σ²_",f1,"×",f2,"×",f3," = (",fmt(ms_abc)," − ",fmt(ms_e),") / ",n_r,
                 "  =  ",fmt(c_ABC)," / ",n_r,"  =  ",fmt(c_ABC/n_r)),
          c_ABC, n_r, c_ABC < 0)

        comps_items[[3]] <- bloque_comp(
          paste0("σ²_", f1, "×", f2, "  (interacción ", f1, " × ", f2, ")"),
          r$componentes$varianza[5],
          "σ²_AB = (MS_AB − MS_ABC) / (n_rep × n_C)",
          paste0("σ²_",f1,"×",f2," = (MS_",f1,":",f2," − MS_",f1,":",f2,":",f3,") / (n_rep × n_",f3,")"),
          paste0("σ²_",f1,"×",f2," = (",fmt(ms_ab)," − ",fmt(ms_abc),") / (",n_r," × ",n_c,
                 ")  =  ",fmt(c_AB)," / ",n_r*n_c,"  =  ",fmt(c_AB/(n_r*n_c))),
          c_AB, n_r*n_c, c_AB < 0)

        comps_items[[4]] <- bloque_comp(
          paste0("σ²_", f1, "×", f3, "  (interacción ", f1, " × ", f3, ")"),
          r$componentes$varianza[6],
          "σ²_AC = (MS_AC − MS_ABC) / (n_rep × n_B)",
          paste0("σ²_",f1,"×",f3," = (MS_",f1,":",f3," − MS_",f1,":",f2,":",f3,") / (n_rep × n_",f2,")"),
          paste0("σ²_",f1,"×",f3," = (",fmt(ms_ac)," − ",fmt(ms_abc),") / (",n_r," × ",n_b,
                 ")  =  ",fmt(c_AC)," / ",n_r*n_b,"  =  ",fmt(c_AC/(n_r*n_b))),
          c_AC, n_r*n_b, c_AC < 0)

        comps_items[[5]] <- bloque_comp(
          paste0("σ²_", f2, "×", f3, "  (interacción ", f2, " × ", f3, ")"),
          r$componentes$varianza[7],
          "σ²_BC = (MS_BC − MS_ABC) / (n_rep × n_A)",
          paste0("σ²_",f2,"×",f3," = (MS_",f2,":",f3," − MS_",f1,":",f2,":",f3,") / (n_rep × n_",f1,")"),
          paste0("σ²_",f2,"×",f3," = (",fmt(ms_bc)," − ",fmt(ms_abc),") / (",n_r," × ",n_a,
                 ")  =  ",fmt(c_BC)," / ",n_r*n_a,"  =  ",fmt(c_BC/(n_r*n_a))),
          c_BC, n_r*n_a, c_BC < 0)

        comps_items[[6]] <- bloque_comp(
          paste0("σ²_", f1, "  (efecto principal '", f1, "')"),
          r$componentes$varianza[2],
          "σ²_A = (MS_A − MS_AB − MS_AC + MS_ABC) / (n_rep × n_B × n_C)",
          paste0("σ²_",f1," = (MS_",f1," − MS_",f1,":",f2," − MS_",f1,":",f3," + MS_",f1,":",f2,":",f3,
                 ") / (n_rep × n_",f2," × n_",f3,")"),
          paste0("σ²_",f1," = (",fmt(ms_a)," − ",fmt(ms_ab)," − ",fmt(ms_ac)," + ",fmt(ms_abc),
                 ") / (",n_r," × ",n_b," × ",n_c,")  =  ",fmt(c_A)," / ",n_r*n_b*n_c,
                 "  =  ",fmt(c_A/(n_r*n_b*n_c))),
          c_A, n_r*n_b*n_c, c_A < 0)

        comps_items[[7]] <- bloque_comp(
          paste0("σ²_", f2, "  (efecto principal '", f2, "')"),
          r$componentes$varianza[3],
          "σ²_B = (MS_B − MS_AB − MS_BC + MS_ABC) / (n_rep × n_A × n_C)",
          paste0("σ²_",f2," = (MS_",f2," − MS_",f1,":",f2," − MS_",f2,":",f3," + MS_",f1,":",f2,":",f3,
                 ") / (n_rep × n_",f1," × n_",f3,")"),
          paste0("σ²_",f2," = (",fmt(ms_b)," − ",fmt(ms_ab)," − ",fmt(ms_bc)," + ",fmt(ms_abc),
                 ") / (",n_r," × ",n_a," × ",n_c,")  =  ",fmt(c_B)," / ",n_r*n_a*n_c,
                 "  =  ",fmt(c_B/(n_r*n_a*n_c))),
          c_B, n_r*n_a*n_c, c_B < 0)

        comps_items[[8]] <- bloque_comp(
          paste0("σ²_", f3, "  (efecto principal '", f3, "')"),
          r$componentes$varianza[4],
          "σ²_C = (MS_C − MS_AC − MS_BC + MS_ABC) / (n_rep × n_A × n_B)",
          paste0("σ²_",f3," = (MS_",f3," − MS_",f1,":",f3," − MS_",f2,":",f3," + MS_",f1,":",f2,":",f3,
                 ") / (n_rep × n_",f1," × n_",f2,")"),
          paste0("σ²_",f3," = (",fmt(ms_c)," − ",fmt(ms_ac)," − ",fmt(ms_bc)," + ",fmt(ms_abc),
                 ") / (",n_r," × ",n_a," × ",n_b,")  =  ",fmt(c_C)," / ",n_r*n_a*n_b,
                 "  =  ",fmt(c_C/(n_r*n_a*n_b))),
          c_C, n_r*n_a*n_b, c_C < 0)
      }
    }

    paso3 <- div(style=paso_style,
      div(style=cab_style("#6a1b9a"), "PASO 3 — Estimación de componentes de varianza (EMS)"),
      div(style=body_style,
        p("Se usa el método de las ", strong("Medias Cuadráticas Esperadas (EMS)"),
          " para modelos de efectos aleatorios balanceados (ISO 5725-3). ",
          "Cada componente σ² representa la variabilidad atribuible exclusivamente a esa fuente."),
        div(style="background:#f3e5f5;border-radius:4px;padding:8px 12px;margin-bottom:10px;font-size:12px;color:#4a148c;",
          "🎨 ", strong("Guía de colores: "),
          tags$span(style="background:#EDE7F6;padding:2px 6px;border-radius:3px;", "Fórmula genérica"),
          " → ",
          tags$span(style="background:#E3F2FD;padding:2px 6px;border-radius:3px;", "Con nombres"),
          " → ",
          tags$span(style="background:#FFF8E1;padding:2px 6px;border-radius:3px;", "Con números"),
          " → ",
          tags$span(style="background:#E8F5E9;padding:2px 6px;border-radius:3px;", "Resultado")
        ),
        do.call(tagList, comps_items)
      )
    )

    # ═══════════════════════════════════════════════════════
    # PASO 4 — PROPAGACIÓN GUM
    # ═══════════════════════════════════════════════════════
    comp_df  <- r$componentes
    sigmas   <- paste0("σ²_", gsub("Repetibilidad \\(s_r\\)", "r", comp_df$fuente))
    suma_gen <- paste(sigmas, collapse = " + ")
    suma_nom <- paste0("u²_c = σ²_r + ",
                       paste(paste0("σ²_", comp_df$fuente[-1]), collapse = " + "))
    suma_num <- paste(paste0(fmt(comp_df$varianza), collapse = " + "))
    total_s2 <- sum(comp_df$varianza)

    paso4 <- div(style=paso_style,
      div(style=cab_style("#1b5e20"), "PASO 4 — Propagación de incertidumbre (Ley GUM)"),
      div(style=body_style,
        p("La ley de propagación cuadrática (GUM) suma los componentes ",
          "en cuadratura, asumiendo fuentes ", strong("independientes"), ":"),
        lbl_gen, div(style=ec_gen,
          "u²_c = σ²_r + σ²_F1 + σ²_F2 + σ²_F1×F2 + ...  (todos los componentes)"),
        lbl_nom, div(style=ec_nom,
          HTML(paste0("u²_c = ", paste(paste0("σ²_", comp_df$fuente), collapse = " + ")))),
        lbl_num, div(style=ec_num,
          HTML(paste0("u²_c = ", paste(fmt(comp_df$varianza), collapse = " + "), "<br>",
                      "u²_c = ", fmt(total_s2)))),
        lbl_res, div(style=ec_res,
          paste0("u_c = √", fmt(total_s2), " = ", fmt(r$u_c), " Cq"))
      )
    )

    # ═══════════════════════════════════════════════════════
    # PASO 5 — INCERTIDUMBRE EXPANDIDA
    # ═══════════════════════════════════════════════════════
    paso5 <- div(style=paso_style,
      div(style=cab_style("#b71c1c"), "PASO 5 — Incertidumbre expandida"),
      div(style=body_style,
        p("El factor de cobertura ", strong("k = 2"), " corresponde a un nivel de confianza ",
          "de ~95% (distribución t de Student para grados de libertad efectivos grandes)."),
        lbl_gen, div(style=ec_gen,  "U = k × u_c  (con k = 2, ~95% confianza)"),
        lbl_num, div(style=ec_num,
          paste0("U = 2 × ", fmt(r$u_c), " = ", fmt(r$U_exp), " Cq")),
        br(),
        lbl_gen, div(style=ec_gen,  "U_rel = (U / |media_Cq|) × 100"),
        lbl_num, div(style=ec_num,
          paste0("U_rel = (", fmt(r$U_exp), " / ", fmt(abs(r$media_cq)), ") × 100 = ",
                 round(r$U_rel_pct, 3), " %")),
        br(),
        div(style="background:#FFEBEE; border:1px solid #ef9a9a; border-radius:8px;
                   padding:14px 16px; margin-top:10px; text-align:center;",
          div(style="font-size:11px;color:#b71c1c;text-transform:uppercase;
                     letter-spacing:.5px;font-weight:bold;", "Resultado final — Nivel ",
              r$nivel, " (Conc. = ", format(r$concentracion, scientific=TRUE, digits=1), ")"),
          div(style="font-size:26px;font-weight:bold;color:#b71c1c;margin:6px 0;",
              "U = ± ", round(r$U_exp, 4), " Cq  (",
              round(r$U_rel_pct, 2), "%)"),
          div(style="font-size:13px;color:#546e7a;",
              "Media Cq = ", round(r$media_cq, 3), " ± ", round(r$U_exp, 4),
              " Cq  (k=2, ~95%)")
        )
      )
    )

    # ═══════════════════════════════════════════════════════
    # Encabezado del nivel
    # ═══════════════════════════════════════════════════════
    encabezado <- div(
      style="background:linear-gradient(135deg,#0D47A1,#1565C0);color:white;
             border-radius:8px;padding:14px 20px;margin-bottom:18px;",
      h4(style="margin:0; font-size:15px;",
         "📋 Procedimiento completo — Nivel ", r$nivel,
         " | Concentración: ", format(r$concentracion, scientific=TRUE, digits=1)),
      div(style="font-size:12px; opacity:0.85; margin-top:4px;",
          "Modelo: ", r$formula, " | N obs = ", r$n_obs,
          " | Réplicas/celda = ", r$n_rep)
    )

    tagList(encabezado, paso1, paso2, paso3, paso4, paso5)
  })

  output$ui_anova_titulo_pi <- renderUI({
    if (is.null(rv$df_pi)) return(NULL)
    dis <- detectar_diseno_pi()
    n   <- dis$n_factores
    tipo <- if (n == 0) "Sin factores — solo repetibilidad"
            else if (n == 1) paste0("ANOVA 1 factor: ", dis$factores[1])
            else if (dis$tiene_replicas) paste0("ANOVA factorial cruzado con interacciones: ",
                                                 paste(dis$factores, collapse = " × "))
            else paste0("ANOVA aditivo (sin réplicas por celda): ",
                        paste(dis$factores, collapse = " + "))
    div(style="background:#FFF8E1; border-left:4px solid #FFC107; padding:14px; border-radius:4px; font-size:13px; margin-bottom:12px;",
      strong("Modelo ajustado: "), tags$code(tipo), tags$br(), tags$br(),
      strong("Base estadística: "), "Método de Medias Cuadráticas Esperadas (EMS) para modelos de efectos aleatorios balanceados (ISO 5725-3 / GUM).", tags$br(),
      "Cada componente σ²_k se estima a partir de las MS del ANOVA y se propaga por la ley cuadrática: ",
      tags$code("s²_I = σ²_r + σ²_F1 + σ²_F2 + σ²_F1×F2 + ...")
    )
  })

  output$tabla_anova_pi <- renderDT({
    if (is.null(analisis_pi()))
      return(datatable(data.frame(Mensaje="No hay datos de Precisión Intermedia cargados."),
                       options=list(dom="t"), rownames=FALSE))
    res <- analisis_pi()
    # Tabla de resumen GUM por nivel
    df_out <- do.call(rbind, lapply(res, function(r) {
      data.frame(
        Nivel         = r$nivel,
        Concentracion = r$concentracion,
        Modelo        = r$modelo,
        `N obs`       = r$n_obs,
        `N rep/celda` = r$n_rep,
        `s_r`         = round(sqrt(r$s2_r), 4),
        `s_I (total)` = round(r$u_c, 4),
        `CV rep (%)`  = round(sqrt(r$s2_r)/abs(r$media_cq)*100, 3),
        `CV int (%)`  = round(r$u_c/abs(r$media_cq)*100, 3),
        check.names   = FALSE,
        stringsAsFactors = FALSE
      )
    }))
    datatable(df_out, options = list(dom = 't', scrollX = TRUE), rownames = FALSE) %>%
      formatRound(columns = 6:9, digits = 4)
  })

  output$tabla_ftest_pi <- renderDT({
    if (is.null(analisis_pi()))
      return(datatable(data.frame(Mensaje="No hay datos de Precisión Intermedia cargados."),
                       options=list(dom="t"), rownames=FALSE))
    res <- analisis_pi()
    # Tabla detallada: un fila por nivel × fuente de varianza
    df_out <- do.call(rbind, lapply(res, function(r) {
      df_comp <- r$componentes
      data.frame(
        Nivel         = r$nivel,
        Concentracion = r$concentracion,
        `Fuente`      = df_comp$fuente,
        `Varianza σ²` = round(df_comp$varianza, 6),
        `SD (s)`      = round(df_comp$sd, 4),
        `Contrib (%)`  = df_comp$pct,
        check.names    = FALSE,
        stringsAsFactors = FALSE
      )
    }))
    datatable(df_out, options = list(dom = 't', scrollX = TRUE, pageLength = 30),
              rownames = FALSE) %>%
      formatRound(columns = c("Varianza σ²", "SD (s)"), digits = 5)
  })

  observe({
    if (is.null(rv$df_pi)) return(NULL)
    niveles <- sort(unique(rv$df_pi$nivel))
    updateSelectInput(session, "pi_nivel_sel", choices = niveles, selected = niveles[1])
  })

  output$plot_pi_raw <- renderPlot({
    if (is.null(rv$df_pi)) {
      plot.new(); text(0.5, 0.5, "No hay datos de Precisión Intermedia cargados.", cex=1.2, col="#546e7a")
      return(invisible(NULL))
    }
    req(input$pi_nivel_sel)
    dis  <- detectar_diseno_pi()
    d    <- rv$df_pi %>% filter(nivel == input$pi_nivel_sel)
    conc <- unique(d$concentracion)[1]
    fp   <- if (!is.na(dis$factor_principal)) dis$factor_principal else "dia"
    fc   <- if (!is.na(dis$factor_secundario)) dis$factor_secundario else fp

    ggplot(d, aes_string(x = fp, y = "cq", color = fc, group = fc)) +
      geom_point(size = 3.5, alpha = 0.85) +
      geom_line(alpha = 0.4) +
      stat_summary(aes(group = 1), fun = mean, geom = "line",
                   linetype = "dashed", color = "#546e7a", linewidth = 1.1) +
      labs(title = paste0("Nivel ", input$pi_nivel_sel,
                          " (conc. ", format(conc, scientific=TRUE, digits=1), ")"),
           subtitle = paste0("Línea gris = media global | color = ", fc),
           x = fp, y = "Cq", color = fc) +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold"))
  })

  output$plot_componentes_varianza <- renderPlot({
    if (is.null(analisis_pi())) {
      plot.new(); text(0.5, 0.5, "No hay datos de Precisión Intermedia cargados.", cex=1.2, col="#546e7a")
      return(invisible(NULL))
    }
    res <- analisis_pi()
    df_long <- do.call(rbind, lapply(res, function(r) {
      etiq <- paste0(r$nivel, "\n(", format(r$concentracion, scientific=TRUE, digits=1), ")")
      data.frame(etiq = etiq, fuente = r$componentes$fuente,
                 sd = r$componentes$sd, stringsAsFactors = FALSE)
    }))
    fuentes_unicas <- unique(df_long$fuente)
    paleta <- setNames(
      colorRampPalette(c("#1976D2","#f57c00","#2e7d32","#7b1fa2",
                         "#c62828","#00838F","#6d4c41","#546e7a"))(length(fuentes_unicas)),
      fuentes_unicas)
    ggplot(df_long, aes(x = etiq, y = sd, fill = fuente)) +
      geom_col(position = "stack", alpha = 0.88, width = 0.65) +
      scale_fill_manual(values = paleta) +
      labs(title = "Componentes de variabilidad (SD) por nivel y fuente",
           subtitle = "Barras apiladas = contribución de cada fuente a la incertidumbre total",
           x = NULL, y = "SD (ciclos Cq)", fill = "Fuente") +
      theme_minimal(base_size = 12) +
      theme(legend.position = "right", plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(color = "#546e7a", size = 10))
  })

  output$ui_gum_summary_u <- renderUI({
    if (is.null(analisis_pi())) return(p("Sin datos PI."))
    u_med <- mean(sapply(analisis_pi(), function(r) r$u_c), na.rm = TRUE)
    div(class = "gum-box",
        div(class = "gum-lab", "u_c media (Cq)"),
        div(class = "gum-val", round(u_med, 4)),
        div(style="font-size:11px; color:#546e7a;", "Incertidumbre combinada estándar")
    )
  })

  output$ui_gum_summary_U <- renderUI({
    if (is.null(analisis_pi())) return(p("Sin datos PI."))
    U_med <- mean(sapply(analisis_pi(), function(r) r$U_exp), na.rm = TRUE)
    div(class = "gum-box",
        div(class = "gum-lab", "U media (k=2)"),
        div(class = "gum-val", style="color:#7b1fa2;", round(U_med, 4)),
        div(style="font-size:11px; color:#546e7a;", "Incertidumbre expandida 95%")
    )
  })

  output$tabla_gum <- renderDT({
    if (is.null(analisis_pi()))
      return(datatable(data.frame(Mensaje="No hay datos de Precisión Intermedia cargados."),
                       options=list(dom="t"), rownames=FALSE))
    res <- analisis_pi()
    df_out <- do.call(rbind, lapply(res, function(r) {
      data.frame(
        Nivel            = r$nivel,
        Concentracion    = r$concentracion,
        `Media Cq`       = round(r$media_cq, 3),
        `s_r`            = round(sqrt(r$s2_r), 4),
        `s_I (total)`    = round(r$u_c, 4),
        `u_c`            = round(r$u_c, 4),
        `U (k=2)`        = round(r$U_exp, 4),
        `U relativa (%)` = round(r$U_rel_pct, 3),
        `N fuentes`      = nrow(r$componentes),
        check.names = FALSE, stringsAsFactors = FALSE
      )
    }))
    datatable(df_out, options = list(dom = 't', scrollX = TRUE), rownames = FALSE) %>%
      formatRound(columns = 3:8, digits = 4)
  })

  output$plot_gum_barras <- renderPlot({
    if (is.null(analisis_pi())) {
      plot.new(); text(0.5, 0.5, "No hay datos de Precisión Intermedia cargados.", cex=1.2, col="#546e7a")
      return(invisible(NULL))
    }
    res <- analisis_pi()
    df_sum <- data.frame(
      etiq  = sapply(res, function(r) paste0(r$nivel,"\n(",format(r$concentracion,scientific=TRUE,digits=1),")")),
      conc  = sapply(res, function(r) r$concentracion),
      u_c   = sapply(res, function(r) r$u_c),
      U_exp = sapply(res, function(r) r$U_exp),
      U_rel = sapply(res, function(r) r$U_rel_pct),
      stringsAsFactors = FALSE
    )
    p1 <- ggplot(df_sum, aes(x = reorder(etiq, conc))) +
      geom_col(aes(y = U_exp), fill = "#7b1fa2", alpha = 0.85, width = 0.6) +
      geom_errorbar(aes(ymin = u_c, ymax = U_exp), width = 0.25,
                    color = "#4a148c", linewidth = 1) +
      geom_text(aes(y = U_exp, label = round(U_exp, 3)),
                vjust = -0.5, fontface = "bold", size = 3.8) +
      labs(title = "Incertidumbre expandida U (k=2)", x = NULL, y = "U (ciclos Cq)") +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold", color = "#4a148c"))
    p2 <- ggplot(df_sum, aes(x = reorder(etiq, conc))) +
      geom_col(aes(y = U_rel), fill = "#388e3c", alpha = 0.85, width = 0.6) +
      geom_text(aes(y = U_rel, label = paste0(round(U_rel, 2), "%")),
                vjust = -0.5, fontface = "bold", size = 3.8) +
      labs(title = "Incertidumbre relativa U/media (%)", x = NULL, y = "U relativa (%)") +
      theme_minimal(base_size = 12) +
      theme(plot.title = element_text(face = "bold", color = "#1b5e20"))
    grid.arrange(p1, p2, ncol = 2)
  })

  # ============================================================
  # POOLING ENTRE NIVELES — ISO 5725-3
  # Ponderación por grados de libertad de cada término ANOVA
  # ============================================================

  calcular_pooling_niveles <- reactive({
    if (is.null(analisis_pi())) return(NULL)
    res <- analisis_pi()
    dis <- detectar_diseno_pi()
    if (length(res) == 0) return(NULL)

    # Recolectar SS y Df de cada término en cada nivel
    todos_terminos <- unique(unlist(lapply(res, function(r) names(r$ms_raw))))

    pooled_ms <- sapply(todos_terminos, function(term) {
      # Suma ponderada: SS_pooled = sum(MS_i * Df_i) / sum(Df_i)
      ss_total <- 0; df_total <- 0
      for (r in res) {
        if (term %in% names(r$ms_raw)) {
          ms_val <- r$ms_raw[[term]]
          df_val <- r$df_raw[[term]]
          if (!is.na(ms_val) && !is.na(df_val) && df_val > 0) {
            ss_total <- ss_total + ms_val * df_val
            df_total <- df_total + df_val
          }
        }
      }
      if (df_total > 0) ss_total / df_total else NA_real_
    })
    pooled_df <- sapply(todos_terminos, function(term) {
      sum(sapply(res, function(r) {
        if (term %in% names(r$df_raw)) max(r$df_raw[[term]], 0) else 0
      }))
    })

    # n_rep representativo (media ponderada por n_obs)
    n_obs_tot <- sum(sapply(res, function(r) r$n_obs))
    n_rep_pond <- sum(sapply(res, function(r) r$n_rep * r$n_obs)) / n_obs_tot
    n_rep_pond <- round(n_rep_pond)

    n_niveles <- length(res)
    fts <- dis$factores
    fk  <- paste0("factor(", fts, ")")

    get_pms <- function(k) if (k %in% names(pooled_ms) && !is.na(pooled_ms[[k]])) pooled_ms[[k]] else pooled_ms[["Residuals"]]
    ms_e_p   <- pooled_ms[["Residuals"]]
    n_f      <- dis$n_factores

    # Estimación EMS con MS pooled
    comps_pool <- list()
    comps_pool[[1]] <- list(fuente="Repetibilidad (s_r)", s2=ms_e_p,
                             formula_gen="σ²_r = MS_Residuos_pooled",
                             formula_num=paste0("σ²_r = ", round(ms_e_p,6)))

    if (n_f == 1) {
      ms_a <- get_pms(fk[1])
      n_a  <- mean(sapply(res, function(r) r$n_lev[fts[1]]))
      n_por_grupo <- n_obs_tot / (n_niveles * n_a)
      s2_A <- max(0, (ms_a - ms_e_p) / n_por_grupo)
      comps_pool[[2]] <- list(fuente=fts[1], s2=s2_A,
        formula_gen=paste0("σ²_",fts[1]," = (MS_",fts[1],"_pooled − MS_e_pooled) / n"),
        formula_num=paste0("σ²_",fts[1]," = (",round(ms_a,6)," − ",round(ms_e_p,6),") / ",round(n_por_grupo,1)))
    } else if (n_f == 2) {
      f1 <- fts[1]; f2 <- fts[2]
      n_a <- mean(sapply(res, function(r) r$n_lev[f1]))
      n_b <- mean(sapply(res, function(r) r$n_lev[f2]))
      ms_a <- get_pms(fk[1]); ms_b <- get_pms(fk[2])
      ms_ab <- get_pms(paste0(fk[1],":",fk[2]))
      if (dis$tiene_replicas) {
        s2_AB <- max(0,(ms_ab - ms_e_p)/n_rep_pond)
        s2_A  <- max(0,(ms_a - ms_ab)/(n_rep_pond*n_b))
        s2_B  <- max(0,(ms_b - ms_ab)/(n_rep_pond*n_a))
        comps_pool[[2]] <- list(fuente=paste0(f1," × ",f2), s2=s2_AB,
          formula_gen="σ²_AB = (MS_AB_p − MS_e_p) / n_rep",
          formula_num=paste0("σ²_",f1,"×",f2," = (",round(ms_ab,6)," − ",round(ms_e_p,6),") / ",n_rep_pond))
        comps_pool[[3]] <- list(fuente=f1, s2=s2_A,
          formula_gen="σ²_A = (MS_A_p − MS_AB_p) / (n_rep × n_B)",
          formula_num=paste0("σ²_",f1," = (",round(ms_a,6)," − ",round(ms_ab,6),") / (",n_rep_pond," × ",round(n_b),")"))
        comps_pool[[4]] <- list(fuente=f2, s2=s2_B,
          formula_gen="σ²_B = (MS_B_p − MS_AB_p) / (n_rep × n_A)",
          formula_num=paste0("σ²_",f2," = (",round(ms_b,6)," − ",round(ms_ab,6),") / (",n_rep_pond," × ",round(n_a),")"))
      } else {
        s2_A <- max(0,(ms_a-ms_e_p)/n_b); s2_B <- max(0,(ms_b-ms_e_p)/n_a)
        comps_pool[[2]] <- list(fuente=f1, s2=s2_A,
          formula_gen="σ²_A = (MS_A_p − MS_e_p) / n_B",
          formula_num=paste0("σ²_",f1," = (",round(ms_a,6)," − ",round(ms_e_p,6),") / ",round(n_b)))
        comps_pool[[3]] <- list(fuente=f2, s2=s2_B,
          formula_gen="σ²_B = (MS_B_p − MS_e_p) / n_A",
          formula_num=paste0("σ²_",f2," = (",round(ms_b,6)," − ",round(ms_e_p,6),") / ",round(n_a)))
      }
    } else if (n_f >= 3) {
      f1 <- fts[1]; f2 <- fts[2]; f3 <- fts[3]
      n_a <- mean(sapply(res, function(r) r$n_lev[f1]))
      n_b <- mean(sapply(res, function(r) r$n_lev[f2]))
      n_c <- mean(sapply(res, function(r) r$n_lev[f3]))
      ms_a  <- get_pms(fk[1]); ms_b <- get_pms(fk[2]); ms_c <- get_pms(fk[3])
      ms_ab <- get_pms(paste0(fk[1],":",fk[2]))
      ms_ac <- get_pms(paste0(fk[1],":",fk[3]))
      ms_bc <- get_pms(paste0(fk[2],":",fk[3]))
      ms_abc<- get_pms(paste0(fk[1],":",fk[2],":",fk[3]))
      if (dis$tiene_replicas) {
        s2_ABC<-max(0,(ms_abc-ms_e_p)/n_rep_pond)
        s2_AB <-max(0,(ms_ab-ms_abc)/(n_rep_pond*n_c))
        s2_AC <-max(0,(ms_ac-ms_abc)/(n_rep_pond*n_b))
        s2_BC <-max(0,(ms_bc-ms_abc)/(n_rep_pond*n_a))
        s2_A  <-max(0,(ms_a-ms_ab-ms_ac+ms_abc)/(n_rep_pond*n_b*n_c))
        s2_B  <-max(0,(ms_b-ms_ab-ms_bc+ms_abc)/(n_rep_pond*n_a*n_c))
        s2_C  <-max(0,(ms_c-ms_ac-ms_bc+ms_abc)/(n_rep_pond*n_a*n_b))
        comps_pool[[2]]<-list(fuente=paste0(f1,"×",f2,"×",f3),s2=s2_ABC,
          formula_gen="σ²_ABC = (MS_ABC_p − MS_e_p) / n_rep",
          formula_num=paste0("= (",round(ms_abc,6)," − ",round(ms_e_p,6),") / ",n_rep_pond))
        comps_pool[[3]]<-list(fuente=paste0(f1,"×",f2),s2=s2_AB,
          formula_gen="σ²_AB = (MS_AB_p − MS_ABC_p) / (n_rep × n_C)",
          formula_num=paste0("= (",round(ms_ab,6)," − ",round(ms_abc,6),") / (",n_rep_pond,"×",round(n_c),")"))
        comps_pool[[4]]<-list(fuente=paste0(f1,"×",f3),s2=s2_AC,
          formula_gen="σ²_AC = (MS_AC_p − MS_ABC_p) / (n_rep × n_B)",
          formula_num=paste0("= (",round(ms_ac,6)," − ",round(ms_abc,6),") / (",n_rep_pond,"×",round(n_b),")"))
        comps_pool[[5]]<-list(fuente=paste0(f2,"×",f3),s2=s2_BC,
          formula_gen="σ²_BC = (MS_BC_p − MS_ABC_p) / (n_rep × n_A)",
          formula_num=paste0("= (",round(ms_bc,6)," − ",round(ms_abc,6),") / (",n_rep_pond,"×",round(n_a),")"))
        comps_pool[[6]]<-list(fuente=f1,s2=s2_A,
          formula_gen="σ²_A = (MS_A_p − MS_AB_p − MS_AC_p + MS_ABC_p) / (n_rep×n_B×n_C)",
          formula_num=paste0("= (",round(ms_a,6)," − ",round(ms_ab,6)," − ",round(ms_ac,6)," + ",round(ms_abc,6),") / (",n_rep_pond,"×",round(n_b),"×",round(n_c),")"))
        comps_pool[[7]]<-list(fuente=f2,s2=s2_B,
          formula_gen="σ²_B = (MS_B_p − MS_AB_p − MS_BC_p + MS_ABC_p) / (n_rep×n_A×n_C)",
          formula_num=paste0("= (",round(ms_b,6)," − ",round(ms_ab,6)," − ",round(ms_bc,6)," + ",round(ms_abc,6),") / (",n_rep_pond,"×",round(n_a),"×",round(n_c),")"))
        comps_pool[[8]]<-list(fuente=f3,s2=s2_C,
          formula_gen="σ²_C = (MS_C_p − MS_AC_p − MS_BC_p + MS_ABC_p) / (n_rep×n_A×n_B)",
          formula_num=paste0("= (",round(ms_c,6)," − ",round(ms_ac,6)," − ",round(ms_bc,6)," + ",round(ms_abc,6),") / (",n_rep_pond,"×",round(n_a),"×",round(n_b),")"))
      }
    }

    s2_I_pool <- sum(sapply(comps_pool, function(c) c$s2))
    u_c_pool  <- sqrt(s2_I_pool)
    U_pool    <- 2 * u_c_pool

    # Información de pooling por término
    pooling_info <- lapply(todos_terminos, function(term) {
      ss_vals <- sapply(res, function(r) {
        if (term %in% names(r$ms_raw) && term %in% names(r$df_raw))
          r$ms_raw[[term]] * r$df_raw[[term]] else NA
      })
      df_vals <- sapply(res, function(r) {
        if (term %in% names(r$df_raw)) r$df_raw[[term]] else NA
      })
      nivel_names <- sapply(res, function(r) r$nivel)
      list(term=term, ss_vals=ss_vals, df_vals=df_vals, niveles=nivel_names,
           ms_pooled=pooled_ms[[term]], df_pooled=pooled_df[[term]])
    })

    list(
      n_niveles    = n_niveles,
      niveles_inc  = sapply(res, function(r) r$nivel),
      n_rep_pond   = n_rep_pond,
      pooled_ms    = pooled_ms,
      pooled_df    = pooled_df,
      comps_pool   = comps_pool,
      s2_I_pool    = s2_I_pool,
      u_c_pool     = u_c_pool,
      U_pool       = U_pool,
      pooling_info = pooling_info
    )
  })

  output$ui_pooling_niveles <- renderUI({
    if (is.null(calcular_pooling_niveles())) return(p("Sin datos PI."))
    p <- calcular_pooling_niveles()
    res <- analisis_pi()
    fmt <- function(x) formatC(round(x, 5), format="f", digits=5)

    ec_gen <- "background:#EDE7F6;border-left:4px solid #7b1fa2;border-radius:4px;
               padding:7px 12px;font-family:monospace;font-size:12px;color:#4a148c;margin:5px 0;"
    ec_num <- "background:#FFF8E1;border-left:4px solid #F57F17;border-radius:4px;
               padding:7px 12px;font-family:monospace;font-size:12px;color:#E65100;margin:5px 0;"
    ec_res <- "background:#E8F5E9;border-left:4px solid #2e7d32;border-radius:4px;
               padding:7px 12px;font-family:monospace;font-size:13px;font-weight:bold;color:#1b5e20;margin:5px 0;"
    paso_style <- "border:1px solid #e0e0e0;border-radius:8px;margin-bottom:16px;overflow:hidden;"
    cab <- function(color, txt)
      div(style=paste0("background:",color,";color:white;padding:9px 16px;font-size:13px;font-weight:bold;"), txt)

    # ── CONCEPTUAL ─────────────────────────────────────────────
    bloque_concepto <- div(style=paso_style,
      cab("#37474F", "¿Qué son los niveles y por qué hay que combinarlos?"),
      div(style="padding:14px 18px;font-size:13px;line-height:1.7;",
        p("En la validación de precisión intermedia se evalúan ", strong(p$n_niveles, " niveles de concentración: "),
          paste(p$niveles_inc, collapse=", "), "."),
        p("Cada nivel produce su propio ANOVA → su propia estimación de σ²_r, σ²_factor, etc. ",
          "Esto es útil para ver si la variabilidad ", strong("cambia con la concentración"), " (heteroscedasticidad)."),
        p("Sin embargo, el método necesita un único valor representativo de precisión para ",
          "ser declarado como parámetro de validación. Para obtenerlo se usa el ",
          strong("pooling"), " (combinación ponderada) de las sumas de cuadrados entre niveles."),
        div(style="background:#E3F2FD;border-radius:6px;padding:10px 14px;margin-top:6px;font-size:12.5px;",
          strong("Regla del pooling (ISO 5725-3): "),
          "cada término del ANOVA aporta su SS (suma de cuadrados) al total. ",
          "La MS pooled se calcula como la SS total dividida entre los gl totales de ese término:"
        ),
        div(style=ec_gen, "MS_T_pooled = Σ(MS_T_nivel_i × gl_T_nivel_i)  /  Σ(gl_T_nivel_i)"),
        p(style="color:#546e7a;font-size:12px;margin-top:6px;",
          "Esto equivale a calcular la varianza a partir de TODOS los datos de TODOS los niveles juntos, ",
          "dando más peso a los niveles con más grados de libertad (más réplicas o más grupos).")
      )
    )

    # ── PASO A: TABLA DE SS Y Df POR NIVEL ─────────────────────
    terminos_display <- p$pooling_info
    filas_pool <- do.call(tagList, lapply(terminos_display, function(ti) {
      term_label <- gsub("factor\\(|\\)","", ti$term)
      # fila por nivel + fila de pooled
      filas_niv <- lapply(seq_along(ti$niveles), function(j) {
        ss_j <- if (!is.na(ti$ss_vals[j])) round(ti$ss_vals[j], 5) else "—"
        df_j <- if (!is.na(ti$df_vals[j])) ti$df_vals[j] else "—"
        ms_j <- if (!is.na(ti$ss_vals[j]) && !is.na(ti$df_vals[j]) && ti$df_vals[j]>0)
          round(ti$ss_vals[j]/ti$df_vals[j],5) else "—"
        tags$tr(style="background:#fafafa;",
          tags$td(style="padding:4px 10px;color:#546e7a;font-size:12px;", ti$niveles[j]),
          tags$td(style="padding:4px 10px;font-family:monospace;font-size:12px;", ss_j),
          tags$td(style="padding:4px 10px;font-family:monospace;font-size:12px;", df_j),
          tags$td(style="padding:4px 10px;font-family:monospace;font-size:12px;", ms_j)
        )
      })
      # Fila pooled resaltada
      fila_pool <- tags$tr(style="background:#FFF3E0;font-weight:bold;",
        tags$td(style="padding:5px 10px;color:#E65100;", "POOLED"),
        tags$td(style="padding:5px 10px;font-family:monospace;color:#E65100;",
                round(sum(ti$ss_vals, na.rm=TRUE),5)),
        tags$td(style="padding:5px 10px;font-family:monospace;color:#E65100;",
                ti$df_pooled),
        tags$td(style="padding:5px 10px;font-family:monospace;color:#7b1fa2;font-size:13px;",
                round(ti$ms_pooled, 5))
      )
      tagList(
        tags$tr(style="background:#1565C0;",
          tags$th(colspan="4",
                  style="padding:6px 10px;color:white;font-size:12.5px;",
                  paste0("Término: ", term_label))
        ),
        do.call(tagList, filas_niv),
        fila_pool
      )
    }))

    bloque_pool_tabla <- div(style=paso_style,
      cab("#1565C0", "Paso A — Suma de cuadrados y grados de libertad por nivel y término"),
      div(style="padding:14px 18px;font-size:13px;",
        p("Para cada término del ANOVA se muestran las SS y gl de cada nivel, ",
          "y la MS pooled resultante (en naranja)."),
        div(style=ec_gen,
          "MS_T_pooled = (SS_T_N1 + SS_T_N2 + ... + SS_T_Nk) / (gl_T_N1 + gl_T_N2 + ... + gl_T_Nk)"),
        br(),
        tags$table(style="width:100%;border-collapse:collapse;font-size:12.5px;",
          tags$thead(tags$tr(style="background:#37474F;color:white;",
            tags$th(style="padding:6px 10px;text-align:left;", "Nivel"),
            tags$th(style="padding:6px 10px;text-align:left;", "SS"),
            tags$th(style="padding:6px 10px;text-align:left;", "gl"),
            tags$th(style="padding:6px 10px;text-align:left;", "MS = SS/gl")
          )),
          tags$tbody(filas_pool)
        )
      )
    )

    # ── PASO B: COMPONENTES EMS CON MS POOLED ──────────────────
    comps_df <- data.frame(
      Fuente    = sapply(p$comps_pool, function(c) c$fuente),
      `Fórmula genérica` = sapply(p$comps_pool, function(c) c$formula_gen),
      `Con números` = sapply(p$comps_pool, function(c) c$formula_num),
      `σ² pooled` = sapply(p$comps_pool, function(c) round(c$s2, 6)),
      `SD (s)` = sapply(p$comps_pool, function(c) round(sqrt(c$s2), 5)),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    comps_df[["Contrib (%)"]] <- round(comps_df[["σ² pooled"]] / max(p$s2_I_pool,1e-10) * 100, 1)

    filas_comps <- lapply(seq_len(nrow(comps_df)), function(i) {
      bg <- if(i == 1) "#E3F2FD" else if(i%%2==0) "#f5f5f5" else "white"
      tags$tr(style=paste0("background:",bg,";"),
        tags$td(style="padding:5px 10px;font-weight:bold;color:#1565C0;", comps_df[["Fuente"]][i]),
        tags$td(style="padding:5px 10px;font-family:monospace;font-size:11.5px;color:#7b1fa2;",
                comps_df[["Fórmula genérica"]][i]),
        tags$td(style="padding:5px 10px;font-family:monospace;font-size:11.5px;color:#E65100;",
                comps_df[["Con números"]][i]),
        tags$td(style="padding:5px 10px;font-family:monospace;font-weight:bold;",
                comps_df[["σ² pooled"]][i]),
        tags$td(style="padding:5px 10px;font-family:monospace;",
                comps_df[["SD (s)"]][i]),
        tags$td(style="padding:5px 10px;text-align:right;font-weight:bold;color:#2e7d32;",
                paste0(comps_df[["Contrib (%)"]][i], "%"))
      )
    })

    bloque_ems_pool <- div(style=paso_style,
      cab("#6a1b9a", "Paso B — Componentes de varianza con MS pooled (EMS)"),
      div(style="padding:14px 18px;font-size:13px;",
        p("Con las MS pooled del Paso A se aplican las mismas ecuaciones EMS que en el análisis por nivel. ",
          "Ahora los componentes representan la variabilidad del método en ", strong("todo su rango dinámico.")),
        tags$table(style="width:100%;border-collapse:collapse;font-size:12.5px;",
          tags$thead(tags$tr(style="background:#6a1b9a;color:white;",
            tags$th(style="padding:6px 10px;text-align:left;", "Fuente"),
            tags$th(style="padding:6px 10px;text-align:left;", "Fórmula EMS genérica"),
            tags$th(style="padding:6px 10px;text-align:left;", "Con números (MS pooled)"),
            tags$th(style="padding:6px 10px;text-align:left;", "σ² pooled"),
            tags$th(style="padding:6px 10px;text-align:left;", "SD (s)"),
            tags$th(style="padding:6px 10px;text-align:left;", "Contrib (%)")
          )),
          tags$tbody(do.call(tagList, filas_comps))
        )
      )
    )

    # ── PASO C: PROPAGACIÓN Y U FINAL ──────────────────────────
    suma_comps <- paste(
      sapply(p$comps_pool, function(c) fmt(c$s2)), collapse = " + ")
    bloque_final <- div(style=paso_style,
      cab("#b71c1c", "Paso C — Propagación GUM e Incertidumbre Global del Método"),
      div(style="padding:14px 18px;font-size:13px;line-height:1.8;",
        p("Con todos los componentes pooled se propaga la incertidumbre:"),
        div(style=ec_gen, "u²_c_global = σ²_r_pool + σ²_F1_pool + σ²_F2_pool + σ²_F1×F2_pool + ..."),
        div(style=ec_num, paste0("u²_c_global = ", suma_comps, " = ", fmt(p$s2_I_pool))),
        div(style=ec_num, paste0("u_c_global  = √", fmt(p$s2_I_pool), " = ", fmt(p$u_c_pool), " Cq")),
        br(),
        div(style=ec_gen, "U_global = 2 × u_c_global  (k=2, ~95%)"),
        div(style=ec_num, paste0("U_global = 2 × ", fmt(p$u_c_pool), " = ", fmt(p$U_pool), " Cq")),
        br(),
        div(style="background:#FFEBEE;border:2px solid #c62828;border-radius:10px;
                   padding:18px;text-align:center;margin-top:10px;",
          div(style="font-size:11px;color:#b71c1c;text-transform:uppercase;
                     letter-spacing:.5px;font-weight:bold;margin-bottom:6px;",
              "Incertidumbre global del método (todos los niveles, todos los factores)"),
          div(style="font-size:28px;font-weight:bold;color:#b71c1c;",
              "U = ± ", round(p$U_pool, 4), " Cq  (k=2, ~95%)"),
          div(style="font-size=13px;color:#546e7a;margin-top:6px;",
              "Basado en ", p$n_niveles, " niveles · ",
              length(p$comps_pool), " fuentes de variabilidad · ",
              "Pooling ISO 5725-3")
        ),
        br(),
        div(style="background:#E8F5E9;border-radius:6px;padding:12px 16px;font-size:12.5px;",
          strong("¿Cómo se interpreta?"), br(),
          "Un resultado de Cq obtenido con este método tiene una incertidumbre de ± ",
          round(p$U_pool, 4), " ciclos con ~95% de confianza, ",
          "considerando toda la variabilidad de repetibilidad, ", 
          paste(detectar_diseno_pi()$factores, collapse=", "), " e interacciones entre ellos."
        )
      )
    )

    # Comparación entre niveles
    comp_niveles <- do.call(rbind, lapply(res, function(r) {
      data.frame(Nivel=r$nivel, Concentracion=r$concentracion,
                 `u_c nivel`=round(r$u_c,4), `U nivel`=round(r$U_exp,4),
                 check.names=FALSE, stringsAsFactors=FALSE)
    }))
    comp_niveles[["U_global"]] <- round(p$U_pool, 4)
    comp_niveles[["Diferencia %"]] <- round(abs(comp_niveles[["u_c nivel"]] - p$u_c_pool)/p$u_c_pool*100,1)

    filas_comp <- lapply(seq_len(nrow(comp_niveles)), function(i) {
      dif <- comp_niveles[["Diferencia %"]][i]
      bg  <- if(dif > 20) "#FFF3E0" else "white"
      tags$tr(style=paste0("background:",bg,";"),
        tags$td(style="padding:5px 10px;font-weight:bold;", comp_niveles$Nivel[i]),
        tags$td(style="padding:5px 10px;font-family:monospace;",
                format(comp_niveles$Concentracion[i], scientific=TRUE, digits=2)),
        tags$td(style="padding:5px 10px;font-family:monospace;", comp_niveles[["u_c nivel"]][i]),
        tags$td(style="padding:5px 10px;font-family:monospace;", comp_niveles[["U nivel"]][i]),
        tags$td(style="padding:5px 10px;font-family:monospace;font-weight:bold;color:#7b1fa2;",
                round(p$U_pool,4)),
        tags$td(style=paste0("padding:5px 10px;font-weight:bold;color:",
                             if(dif>20)"#c62828" else "#2e7d32",";"),
                paste0(dif,"%"))
      )
    })

    bloque_comp <- div(style=paso_style,
      cab("#37474F", "Resumen — Comparación entre niveles y valor global"),
      div(style="padding:14px 18px;font-size:13px;",
        p("Valores en naranja indican niveles cuya u_c difiere >20% del valor global, ",
          "señal de posible heteroscedasticidad en el rango dinámico."),
        tags$table(style="width:100%;border-collapse:collapse;font-size:12.5px;",
          tags$thead(tags$tr(style="background:#37474F;color:white;",
            tags$th(style="padding:6px 10px;text-align:left;","Nivel"),
            tags$th(style="padding:6px 10px;text-align:left;","Concentración"),
            tags$th(style="padding:6px 10px;text-align:left;","u_c (nivel)"),
            tags$th(style="padding:6px 10px;text-align:left;","U (nivel)"),
            tags$th(style="padding:6px 10px;text-align:left;","U global (pool)"),
            tags$th(style="padding:6px 10px;text-align:left;","Dif. vs global")
          )),
          tags$tbody(do.call(tagList, filas_comp))
        )
      )
    )

    tagList(bloque_concepto, bloque_pool_tabla, bloque_ems_pool, bloque_final, bloque_comp)
  })

  output$plot_budget <- renderPlot({
    if (is.null(analisis_pi())) {
      plot.new(); text(0.5, 0.5, "No hay datos de Precisión Intermedia cargados.", cex=1.2, col="#546e7a")
      return(invisible(NULL))
    }
    res <- analisis_pi()
    df_long <- do.call(rbind, lapply(res, function(r) {
      etiq <- paste0(r$nivel," (",format(r$concentracion,scientific=TRUE,digits=1),")")
      data.frame(etiq = etiq, fuente = r$componentes$fuente,
                 pct = r$componentes$pct, stringsAsFactors = FALSE)
    }))
    fuentes_unicas <- unique(df_long$fuente)
    paleta <- setNames(
      colorRampPalette(c("#1976D2","#f57c00","#2e7d32","#7b1fa2",
                         "#c62828","#00838F","#6d4c41","#546e7a"))(length(fuentes_unicas)),
      fuentes_unicas)
    ggplot(df_long, aes(x = reorder(etiq, -pct), y = pct, fill = fuente)) +
      geom_col(position = "stack", width = 0.65, alpha = 0.9) +
      geom_text(aes(label = ifelse(pct >= 3, paste0(round(pct,1),"%"), "")),
                position = position_stack(vjust = 0.5),
                color = "white", fontface = "bold", size = 3.5) +
      scale_fill_manual(values = paleta) +
      scale_y_continuous(labels = function(x) paste0(x,"%"), limits = c(0,105)) +
      labs(title = "Presupuesto de Incertidumbre — contribución relativa por fuente",
           subtitle = "100% = varianza total s²_I (suma EMS de todos los componentes)",
           x = NULL, y = "Contribución (%)", fill = "Fuente") +
      coord_flip() +
      theme_minimal(base_size = 12) +
      theme(legend.position = "right", plot.title = element_text(face = "bold"),
            plot.subtitle = element_text(color = "#546e7a", size = 10))
  })

  # ============================================================
  # PDF / HTML REPORT DOWNLOAD
  # ============================================================

  generar_html_informe <- function() {
    a  <- analisis()
    m  <- a$metricas
    r  <- a$repet
    l  <- a$linealidad
    rs <- if (!is.null(l)) l[[l$metodo_seleccionado]] else NULL
    pi_res <- tryCatch(analisis_pi(),         error = function(e) NULL)
    dis    <- tryCatch(detectar_diseno_pi(),  error = function(e) NULL)

    loq <- tryCatch(r %>% filter(cv < input$cv_max) %>% slice_min(concentracion, n = 1),
                    error = function(e) data.frame())
    ct  <- lod100_cutoff()

    ok_ef  <- m$pendiente >= input$pend_min & m$pendiente <= input$pend_max &
              m$r2 >= input$r2_min & m$eficiencia >= input$ef_min & m$eficiencia <= input$ef_max
    ok_lin <- !is.null(rs) && isTRUE(rs$cumple_lof) && isTRUE(rs$cumple_normalidad)
    ok_rep <- max(r$cv, na.rm = TRUE) < input$cv_max
    lod    <- if (!is.null(a$lod_res)) a$lod_res
              else list(lod_50 = NA, lod_95 = NA, lod_100 = NA)
    ct     <- tryCatch(lod100_cutoff(), error = function(e) list(cutoff = NA))
    aprobado <- all(c(ok_ef, ok_lin, ok_rep))

    badge <- function(ok) {
      bg  <- if (ok) "#2e7d32" else "#c62828"
      txt <- if (ok) "APROBADO" else "NO APROBADO"
      sprintf('<span style="background:%s;color:white;padding:3px 10px;border-radius:10px;font-size:12px;font-weight:bold;">%s</span>', bg, txt)
    }

    tabla_html <- function(df, id = "") {
      if (is.null(df) || nrow(df) == 0) return("<p><em>Sin datos</em></p>")
      cols  <- paste(sprintf("<th>%s</th>", names(df)), collapse = "")
      filas <- apply(df, 1, function(row) {
        celdas <- paste(sprintf("<td>%s</td>", row), collapse = "")
        paste0("<tr>", celdas, "</tr>")
      })
      paste0('<table id="', id, '">', "<thead><tr>", cols, "</tr></thead><tbody>",
             paste(filas, collapse = ""), "</tbody></table>")
    }

    # --- Bloque diseño PI ---
    diseno_html <- if (!is.null(dis)) {
      sprintf(
        '<div class="diseno-box">
          <strong>Factores detectados:</strong> %s &nbsp;|&nbsp;
          <strong>N factores:</strong> %d &nbsp;|&nbsp;
          <strong>Tipo:</strong> %s<br>
          <strong>Formula del modelo:</strong> <code>%s</code>
        </div>',
        if (dis$n_factores == 0) "Ninguno" else paste(dis$factores, collapse = ", "),
        dis$n_factores,
        if (dis$n_factores == 0) "Sin factores"
        else if (dis$n_factores == 1) paste0("ANOVA 1 factor (", dis$factor_principal, ")")
        else if (dis$tiene_replicas) paste0("Factorial: ", paste(dis$factores, collapse=" x "))
        else paste0("Aditivo: ", paste(dis$factores, collapse=" + ")),
        dis$formula_txt
      )
    } else ""

    # --- Tabla GUM ---
    pi_tabla_html <- if (!is.null(pi_res) && length(pi_res) > 0) {
      df_show <- do.call(rbind, lapply(pi_res, function(r) {
        r$componentes$s2_pct <- r$componentes$pct
        data.frame(
          Nivel = r$nivel, Concentracion = r$concentracion,
          Modelo = r$modelo, `Media Cq` = round(r$media_cq, 3),
          Fuente = r$componentes$fuente,
          `SD (s)` = round(r$componentes$sd, 4),
          `Contrib (%)` = r$componentes$pct,
          `u_c` = round(r$u_c, 4), `U(k=2)` = round(r$U_exp, 4),
          `U rel (%)` = round(r$U_rel_pct, 3),
          check.names = FALSE, stringsAsFactors = FALSE
        )
      }))
      tabla_html(df_show)
    } else "<p><em>Datos de precision intermedia no disponibles</em></p>"

    metodo_sel <- if (!is.null(l)) toupper(l$metodo_seleccionado) else "N/A"
    lof_p_txt  <- if (!is.null(rs)) sprintf("%.4f", rs$lof_p)    else "N/A"
    shap_p_txt <- if (!is.null(rs)) sprintf("%.4f", rs$shapiro_p) else "N/A"
    loq_txt    <- if (nrow(loq) > 0) as.character(loq$concentracion[1]) else "N/A"

    paste0('<!DOCTYPE html><html lang="es"><head><meta charset="UTF-8">
<title>Informe Validacion qPCR</title>
<style>
  body { font-family: Georgia, serif; margin: 0; padding: 0; color: #1a1a2e; font-size: 13px; }
  .cover { background: linear-gradient(135deg,#0D47A1,#1565C0); color: white; padding: 50px 60px; page-break-after: always; }
  .cover h1 { font-size: 30px; margin: 0 0 8px 0; }
  .cover .sub { font-size: 16px; opacity: 0.85; margin: 6px 0; }
  .cover .meta { margin-top: 30px; font-size: 13px; opacity: 0.75; border-top: 1px solid rgba(255,255,255,0.3); padding-top: 16px; }
  .section { padding: 24px 40px; border-bottom: 1px solid #e0e0e0; page-break-inside: avoid; }
  .section h2 { color: #0D47A1; font-size: 17px; border-left: 5px solid #1976D2; padding-left: 12px; margin-top: 0; }
  .section h3 { color: #1565C0; font-size: 14px; margin-top: 16px; }
  .grid3 { display: grid; grid-template-columns: repeat(3,1fr); gap: 10px; }
  .grid4 { display: grid; grid-template-columns: repeat(4,1fr); gap: 10px; }
  .kpi { background: #f3f8ff; border: 1px solid #BBDEFB; border-radius: 8px; padding: 14px; text-align: center; }
  .kpi-val { font-size: 24px; font-weight: bold; color: #1565C0; }
  .kpi-lab { font-size: 10px; color: #546e7a; text-transform: uppercase; letter-spacing: .5px; }
  .verdict { border-radius: 8px; padding: 20px; text-align: center; margin: 10px 0; }
  .verdict-ok   { background:#e8f5e9; border: 2px solid #2e7d32; }
  .verdict-fail { background:#ffebee; border: 2px solid #c62828; }
  .verdict h2 { font-size: 20px; margin: 0; }
  table { width: 100%; border-collapse: collapse; margin: 10px 0; font-size: 12px; }
  th { background: #1565C0; color: white; padding: 7px 10px; text-align: left; }
  td { padding: 6px 10px; border-bottom: 1px solid #e0e0e0; }
  tr:nth-child(even) td { background: #f8f9ff; }
  .panel-row { display: grid; grid-template-columns: 1fr 1fr 1fr; gap: 12px; }
  .panel-card { background: white; border: 1px solid #e0e0e0; border-radius: 6px; padding: 14px; border-left: 5px solid #1976D2; }
  .formula { background:#f3e5f5; border-left:4px solid #7b1fa2; border-radius:4px; padding:10px 14px; font-family:monospace; font-size:12px; color:#4a148c; margin:10px 0; }
  .diseno-box { background:#EDE7F6; border-left:5px solid #6a1b9a; border-radius:6px; padding:12px 16px; margin:10px 0; font-size:12px; }
  .diseno-box code { background:#f3e5f5; padding:2px 6px; border-radius:3px; color:#4a148c; }
  .gum-box { background: #e8f5e9; border: 1px solid #a5d6a7; border-radius: 8px; padding: 14px; text-align: center; }
  .gum-val { font-size: 22px; font-weight: bold; color: #1b5e20; }
  .gum-lab { font-size: 10px; color: #388e3c; text-transform: uppercase; }
  .footer { text-align: center; padding: 20px; color: #546e7a; font-size: 11px; border-top: 2px solid #e0e0e0; margin-top: 20px; }
  @media print {
    .section { page-break-inside: avoid; }
    .cover  { page-break-after: always; }
    body    { font-size: 12px; }
  }
</style></head><body>

<div class="cover">
  <h1>Informe de Validación de Método qPCR</h1>
  <div class="sub">Deteccion / Cuantificacion de ', htmltools::htmlEscape(input$patogeno), '</div>
  <div class="sub">Gen objetivo: <strong>', htmltools::htmlEscape(input$gen), '</strong></div>
  <div class="meta">
    <strong>Contexto:</strong> Ejemplo demostrativo — validación bajo ISO/IEC 17025<br>
    <strong>Autora de la aplicación:</strong> Diana Brito Hoyos<br>
    <strong>Fecha:</strong> ', format(Sys.Date(), "%d de %B de %Y"), '<br>
    <strong>Método de regresión lineal:</strong> ', metodo_sel, '
  </div>
</div>

<div class="section">
  <h2>Criterios de Aceptación del Método</h2>
  <div class="grid4">
    <div class="kpi"><div class="kpi-lab">Eficiencia</div><div class="kpi-val">', input$ef_min, '-', input$ef_max, '%</div></div>
    <div class="kpi"><div class="kpi-lab">R² mínimo</div><div class="kpi-val">&ge;', input$r2_min, '</div></div>
    <div class="kpi"><div class="kpi-lab">CV máximo</div><div class="kpi-val">&lt; ', input$cv_max, '%</div></div>
    <div class="kpi"><div class="kpi-lab">Pendiente</div><div class="kpi-val">', input$pend_min, ' a ', input$pend_max, '</div></div>
  </div>
</div>

<div class="section">
  <h2>Panel de Eficiencia</h2>
  <div class="grid4">
    <div class="kpi"><div class="kpi-lab">Pendiente</div><div class="kpi-val">', round(m$pendiente, 4), '</div></div>
    <div class="kpi"><div class="kpi-lab">R²</div><div class="kpi-val">', round(m$r2, 4), '</div></div>
    <div class="kpi"><div class="kpi-lab">Eficiencia</div><div class="kpi-val">', round(m$eficiencia, 1), '%</div></div>
    <div class="kpi"><div class="kpi-lab">Intercepto</div><div class="kpi-val">', round(m$intercepto, 3), '</div></div>
  </div>
  <p><strong>Estado: </strong>', badge(ok_ef), '</p>
  <h3>Linealidad (Metodo ', metodo_sel, ')</h3>
  <p>Test Shapiro-Wilk: p = ', shap_p_txt, ' | Test LoF: p = ', lof_p_txt, '</p>
</div>

<div class="section">
  <h2>Panel de Repetibilidad &amp; LOQ</h2>
  <p><strong>Estado: </strong>', badge(ok_rep), ' | CV maximo observado: ', round(max(r$cv, na.rm=TRUE), 2), '%</p>
  <p><strong>LOQ establecido:</strong> ', loq_txt, '</p>',
  tabla_html(r %>% transmute(
    Nivel = nivel, Concentracion = concentracion, n,
    `Media Cq` = round(media_cq, 3), DE = round(sd_cq, 4), `CV (%)` = round(cv, 2),
    Clasificacion = ifelse(cv < input$cv_max, "Aceptable", "Cuestionable"))),
  '</div>

<div class="section">
  <h2>Precisión Intermedia e Incertidumbre Combinada (GUM)</h2>',
  diseno_html,
  '<div class="formula">
    u_rep = s_r | u_grupo = s_D | u_c = sqrt(s_r^2 + s_D^2) = s_I | U = 2*u_c (~95%)
    Segun GUM
  </div>',
  pi_tabla_html,
  '</div>

<div class="section">
  <h2>Panel de Límite de Detección (LOD)</h2>
  <p>
    <strong>LOD 50%:</strong> ', if(!is.na(lod$lod_50))  round(lod$lod_50, 5)  else "N/A", ' |
    <strong>LOD 95%:</strong> ', if(!is.na(lod$lod_95))  round(lod$lod_95, 5)  else "N/A", ' |
    <strong>LOD 100%:</strong> ', if(!is.na(lod$lod_100)) round(lod$lod_100, 4) else "N/A", '
  </p>
  <p><strong>Cut-off Cq:</strong> ', if(!is.na(ct$cutoff)) round(ct$cutoff, 2) else "N/A", '
     (muestras con Cq por debajo se clasifican como POSITIVAS)</p>
</div>

<div class="section">
  <h2>Conclusiones Finales</h2>
  <div class="verdict ', if(aprobado) "verdict-ok" else "verdict-fail", '">
    <h2 style="color:', if(aprobado) "#1b5e20" else "#b71c1c", ';">',
    if(aprobado) "VALIDACIÓN COMPLETA &mdash; El método cumple todos los criterios"
    else "VALIDACIÓN REQUIERE REVISIÓN &mdash; Ver paneles no aprobados", '
    </h2>
  </div>
  <div class="panel-row">',
  paste(c(
    sprintf('<div class="panel-card"><strong>Eficiencia</strong> %s<br><small>R2=%.4f | Ef=%.1f%% | Pend=%.3f</small></div>',
            badge(ok_ef), m$r2, m$eficiencia, m$pendiente),
    sprintf('<div class="panel-card"><strong>Linealidad</strong> %s<br><small>Metodo: %s | LoF p=%s | Shapiro p=%s</small></div>',
            badge(ok_lin), metodo_sel, lof_p_txt, shap_p_txt),
    sprintf('<div class="panel-card"><strong>Repetibilidad</strong> %s<br><small>CV max=%.2f%% (criterio &lt; %.0f%%)</small></div>',
            badge(ok_rep), max(r$cv, na.rm=TRUE), input$cv_max)
  ), collapse=""), '
  </div>
</div>

<div class="footer">
  Informe generado automáticamente · Ejemplo demostrativo<br>
  <strong>Autora de la aplicación: Diana Brito Hoyos</strong><br>
  Método: qPCR para detección de ', htmltools::htmlEscape(input$patogeno),
  ' | Gen: ', htmltools::htmlEscape(input$gen), '<br>
  ', format(Sys.time(), "%d/%m/%Y %H:%M"), '
</div>

</body></html>')
  }

  output$descargar_html <- downloadHandler(
    filename = function() paste0("informe_validacion_qpcr_", Sys.Date(), ".html"),
    content  = function(file) {
      req(analisis())
      html <- generar_html_informe()
      con  <- file(file, open = "w", encoding = "UTF-8")
      on.exit(close(con), add = TRUE)
      writeLines(html, con = con)
    }
  )


  # ============================================================
  # DESCARGA DE GRÁFICOS EN PNG
  # ============================================================

  # Helper: elige el mejor dispositivo PNG disponible (Cairo > base)
  .open_png <- function(file, w, h, dpi) {
    tipo <- tryCatch({
      png(file, width = w * dpi, height = h * dpi, res = dpi, type = "cairo")
      "cairo"
    }, error = function(e) {
      png(file, width = w * dpi, height = h * dpi, res = dpi)
      "base"
    })
    invisible(tipo)
  }

  # Helper: guarda un ggplot como PNG con renderizado fiel al app
  save_gg <- function(file, build_plot, w = 10, h = 6, dpi = 150) {
    tryCatch({
      .open_png(file, w, h, dpi)
      print(build_plot())
      dev.off()
    }, error = function(e) {
      try(dev.off(), silent = TRUE)
      .open_png(file, w, h, dpi)
      plot.new()
      text(0.5, 0.5, paste("Error al renderizar:", conditionMessage(e)), cex = 1)
      dev.off()
    })
  }

  # Helper: guarda grid.arrange como PNG con renderizado fiel al app
  save_grid <- function(file, draw_fn, w = 14, h = 9, dpi = 150) {
    tryCatch({
      .open_png(file, w, h, dpi)
      draw_fn()
      dev.off()
    }, error = function(e) {
      try(dev.off(), silent = TRUE)
      .open_png(file, w, h, dpi)
      plot.new()
      text(0.5, 0.5, paste("Error al renderizar:", conditionMessage(e)), cex = 1)
      dev.off()
    })
  }

  # ── Curva estándar ──────────────────────────────────────────
  output$dl_curva_png <- downloadHandler(
    filename = function() paste0("curva_estandar_", Sys.Date(), ".png"),
    content  = function(file) {
      req(analisis(), rv$df_ef)
      m  <- analisis()$metricas
      df <- rv$df_ef
      save_gg(file, function() {
        ggplot(df, aes(x = log10(concentracion), y = cq)) +
          geom_point(size = 3.5, color = COLOR_PRINCIPAL, alpha = 0.75) +
          geom_smooth(method = "lm", se = TRUE,
                      color = COLOR_PRINCIPAL, fill = COLOR_PRINCIPAL, alpha = 0.12) +
          annotate("label",
                   x = min(log10(df$concentracion)) + 0.1,
                   y = max(df$cq) - 0.3,
                   label = sprintf("y = %.3fx + %.3f\nR\u00b2 = %.4f\nEficiencia = %.1f%%",
                                   m$pendiente, m$intercepto, m$r2, m$eficiencia),
                   hjust = 0, vjust = 1, size = 4.2, fontface = "bold",
                   fill = "white", color = "#1a1a1a", label.size = 0.3) +
          scale_x_continuous(labels = function(x) paste0("10^", x)) +
          labs(title = paste("Curva Est\u00e1ndar \u2013", input$patogeno),
               subtitle = paste("Gen objetivo:", input$gen),
               x = "log\u2081\u2080(Concentraci\u00f3n)", y = "Cq") +
          theme_minimal(base_size = 13) +
          theme(plot.title    = element_text(face = "bold", size = 15, color = "#0D47A1"),
                plot.subtitle = element_text(color = "#546e7a", size = 11),
                panel.grid.minor = element_blank())
      })
    }
  )

  # ── Diagnóstico de residuos ─────────────────────────────────
  output$dl_residuos_png <- downloadHandler(
    filename = function() paste0("residuos_", Sys.Date(), ".png"),
    content  = function(file) {
      req(analisis()$linealidad)
      l  <- analisis()$linealidad
      rs <- l[[l$metodo_seleccionado]]
      d  <- l$datos
      save_grid(file, function() {
        dp <- data.frame(ajustados = rs$valores_ajustados, res = rs$residuos,
                         res_std = rs$residuos_std, nivel = d$nivel_factor) %>%
          mutate(orden = row_number())
        p1 <- ggplot(dp, aes(ajustados, res_std)) +
          geom_point(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
          geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
          geom_smooth(method = "loess", se = FALSE, color = "orange", linewidth = .8) +
          labs(title = "Residuos vs Ajustados", x = "Ajustados", y = "Residuos std.") +
          theme_minimal()
        p2 <- ggplot(dp, aes(sample = res_std)) +
          stat_qq(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
          stat_qq_line(color = "red", linetype = "dashed") +
          labs(title = "Q-Q Plot", x = "Cuantiles te\u00f3ricos", y = "Cuantiles muestrales") +
          theme_minimal()
        p3 <- ggplot(dp, aes(ajustados, sqrt(abs(res_std)))) +
          geom_point(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
          geom_smooth(method = "loess", se = FALSE, color = "orange", linewidth = .8) +
          labs(title = "Scale-Location", x = "Ajustados", y = "\u221a|Residuos std.|") +
          theme_minimal()
        p4 <- ggplot(dp, aes(res_std)) +
          geom_histogram(aes(y = after_stat(density)), bins = 12,
                         fill = COLOR_PRINCIPAL, alpha = .6, color = "white") +
          geom_density(color = "red", linewidth = 1) +
          labs(title = "Distribuci\u00f3n de Residuos", x = "Residuos std.", y = "Densidad") +
          theme_minimal()
        p5 <- ggplot(dp, aes(orden, res_std)) +
          geom_point(color = COLOR_PRINCIPAL, alpha = .7, size = 2) +
          geom_line(alpha = .3, color = COLOR_PRINCIPAL) +
          geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
          labs(title = "Residuos vs Orden", x = "Orden", y = "Residuos std.") +
          theme_minimal()
        p6 <- ggplot(dp, aes(nivel, res_std)) +
          geom_boxplot(fill = COLOR_PRINCIPAL, alpha = .6) +
          geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
          labs(title = "Residuos por Nivel", x = "Nivel", y = "Residuos std.") +
          theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
        grid.arrange(p1, p2, p3, p4, p5, p6, ncol = 2,
                     top = paste("Diagn\u00f3stico de Residuos \u2013",
                                 toupper(l$metodo_seleccionado)))
      }, w = 14, h = 10)
    }
  )

  # ── Dispersión Cq ───────────────────────────────────────────
  output$dl_cqraw_png <- downloadHandler(
    filename = function() paste0("dispersion_cq_", Sys.Date(), ".png"),
    content  = function(file) {
      req(rv$df_ef, analisis())
      df    <- rv$df_ef
      repet <- analisis()$repet
      loq_conc <- tryCatch(
        repet %>% filter(cv < input$cv_max) %>% slice_min(concentracion, n = 1) %>% pull(concentracion),
        error = function(e) NA_real_
      )
      loq_val <- if (length(loq_conc) > 0 && !is.na(loq_conc[1])) loq_conc[1] else -Inf
      df2 <- df %>%
        mutate(etiq     = paste0(nivel, "\n(", format(concentracion, scientific = TRUE, digits = 1), ")"),
               en_rango = concentracion >= loq_val)
      save_gg(file, function() {
        ggplot(df2, aes(x = reorder(etiq, concentracion), y = cq)) +
          geom_jitter(aes(color = en_rango), width = 0.15, size = 3, alpha = 0.8) +
          stat_summary(fun = mean, geom = "crossbar", width = 0.5,
                       color = "#1565C0", linewidth = 0.8) +
          stat_summary(fun.data = function(x) data.frame(y    = mean(x),
                                                         ymin = mean(x) - sd(x),
                                                         ymax = mean(x) + sd(x)),
                       geom = "errorbar", width = 0.3, color = "#1565C0", linewidth = 0.8) +
          scale_color_manual(values = c("TRUE" = "#2e7d32", "FALSE" = "#c62828"),
                             labels = c("TRUE" = "En rango LOQ", "FALSE" = "Bajo LOQ"), name = "") +
          labs(title = "Dispersi\u00f3n de Cq por Nivel",
               x = "Nivel / Concentraci\u00f3n", y = "Cq") +
          theme_minimal(base_size = 13) +
          theme(legend.position = "top", axis.text.x = element_text(size = 9))
      })
    }
  )

  # ── CV por nivel ────────────────────────────────────────────
  output$dl_cv_png <- downloadHandler(
    filename = function() paste0("cv_por_nivel_", Sys.Date(), ".png"),
    content  = function(file) {
      req(analisis())
      df <- analisis()$repet %>%
        mutate(etiq = paste0(nivel, "\n(", format(concentracion, scientific = TRUE, digits = 1), ")"))
      cv_crit <- input$cv_max
      save_gg(file, function() {
        ggplot(df, aes(x = reorder(etiq, concentracion), y = cv, fill = cv < cv_crit)) +
          geom_col(alpha = .85, width = .65) +
          geom_hline(yintercept = cv_crit, linetype = "dashed", color = "#c62828", linewidth = 1.1) +
          geom_text(aes(label = paste0(round(cv, 1), "%")), vjust = -0.4, fontface = "bold", size = 4) +
          scale_fill_manual(values = c("TRUE" = "#2e7d32", "FALSE" = "#c62828"),
                            labels = c("TRUE" = "Cumple", "FALSE" = "No cumple"), name = "") +
          labs(title = "CV por Nivel de Concentraci\u00f3n",
               subtitle = paste0("L\u00ednea roja: criterio CV < ", cv_crit, "%"),
               x = "Nivel / Concentraci\u00f3n", y = "CV (%)") +
          theme_minimal(base_size = 13) +
          theme(legend.position = "top", axis.text.x = element_text(size = 10))
      })
    }
  )

  # ── Curva LOD ───────────────────────────────────────────────
  output$dl_lod_png <- downloadHandler(
    filename = function() paste0("curva_lod_", Sys.Date(), ".png"),
    content  = function(file) {
      req(analisis())
      if (is.null(rv$df_lod)) {
        .open_png(file, 8, 5, 150)
        plot.new(); text(0.5, 0.5, "No hay datos LOD cargados.", cex = 1.4, col = "#546e7a")
        dev.off(); return(invisible(NULL))
      }
      lod  <- analisis()$lod_res
      prop <- rv$df_lod %>%
        group_by(concentracion) %>%
        summarise(n = n(), n_det = sum(resultado == "POSITIVO", na.rm = TRUE),
                  prop = n_det / n, .groups = "drop")
      save_gg(file, function() {
        p <- ggplot(prop, aes(x = concentracion, y = prop)) +
          geom_point(size = 4.5, color = COLOR_PRINCIPAL, alpha = .8) +
          geom_hline(yintercept = c(.5, .95), linetype = "dashed", alpha = .5,
                     color = c("orange", "red")) +
          scale_x_log10(labels = scales::trans_format("log10", scales::math_format(10^.x))) +
          scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, .2), limits = c(0, 1.05)) +
          labs(title = "Curva de Probabilidad de Detecci\u00f3n",
               x = "Concentraci\u00f3n (escala log\u2081\u2080)", y = "Proporci\u00f3n detectada") +
          theme_minimal(base_size = 13) +
          theme(plot.title = element_text(face = "bold", color = "#0D47A1"))
        if (!is.null(lod$modelo)) {
          cs <- 10^seq(log10(min(prop$concentracion[prop$concentracion > 0])),
                       log10(max(prop$concentracion)), length.out = 300)
          pd <- data.frame(concentracion = cs, log_conc = log10(cs))
          pd$prob <- predict(lod$modelo, newdata = pd, type = "response")
          p <- p + geom_line(data = pd, aes(x = concentracion, y = prob),
                             color = COLOR_PRINCIPAL, linewidth = 1.3) +
            geom_vline(xintercept = lod$lod_50, linetype = "dotted", color = "orange", linewidth = 1) +
            geom_vline(xintercept = lod$lod_95, linetype = "dotted", color = "red",    linewidth = 1)
        }
        p
      })
    }
  )

  # ── Componentes de varianza ─────────────────────────────────
  output$dl_compvar_png <- downloadHandler(
    filename = function() paste0("componentes_varianza_", Sys.Date(), ".png"),
    content  = function(file) {
      req(analisis_pi())
      res <- analisis_pi()
      df_long <- do.call(rbind, lapply(res, function(r) {
        etiq <- paste0(r$nivel, "\n(", format(r$concentracion, scientific = TRUE, digits = 1), ")")
        data.frame(etiq = etiq, fuente = r$componentes$fuente,
                   sd = r$componentes$sd, stringsAsFactors = FALSE)
      }))
      fu <- unique(df_long$fuente)
      pal <- setNames(colorRampPalette(c("#1976D2","#f57c00","#2e7d32",
                                         "#7b1fa2","#c62828","#00838F"))(length(fu)), fu)
      save_gg(file, function() {
        ggplot(df_long, aes(x = etiq, y = sd, fill = fuente)) +
          geom_col(position = "stack", alpha = 0.88, width = 0.65) +
          scale_fill_manual(values = pal) +
          labs(title = "Componentes de variabilidad (SD) por nivel",
               x = NULL, y = "SD (ciclos Cq)", fill = "Fuente") +
          theme_minimal(base_size = 12) +
          theme(legend.position = "right", plot.title = element_text(face = "bold"))
      })
    }
  )

  # ── Cq por factor (PI raw) ──────────────────────────────────
  output$dl_piraw_png <- downloadHandler(
    filename = function() paste0("cq_factor_nivel_", Sys.Date(), ".png"),
    content  = function(file) {
      req(rv$df_pi, input$pi_nivel_sel)
      dis  <- detectar_diseno_pi()
      d    <- rv$df_pi %>% filter(nivel == input$pi_nivel_sel)
      conc <- unique(d$concentracion)[1]
      fp   <- if (!is.na(dis$factor_principal))   dis$factor_principal   else "dia"
      fc   <- if (!is.na(dis$factor_secundario)) dis$factor_secundario else fp
      save_gg(file, function() {
        ggplot(d, aes_string(x = fp, y = "cq", color = fc, group = fc)) +
          geom_point(size = 3.5, alpha = 0.85) +
          geom_line(alpha = 0.4) +
          stat_summary(aes(group = 1), fun = mean, geom = "line",
                       linetype = "dashed", color = "#546e7a", linewidth = 1.1) +
          labs(title = paste0("Nivel ", input$pi_nivel_sel,
                              " (conc. ", format(conc, scientific = TRUE, digits = 1), ")"),
               subtitle = paste0("L\u00ednea gris = media global | color = ", fc),
               x = fp, y = "Cq", color = fc) +
          theme_minimal(base_size = 12) +
          theme(plot.title = element_text(face = "bold"))
      })
    }
  )

  # ── Incertidumbre GUM barras ────────────────────────────────
  output$dl_gumbarras_png <- downloadHandler(
    filename = function() paste0("incertidumbre_gum_", Sys.Date(), ".png"),
    content  = function(file) {
      req(analisis_pi())
      res <- analisis_pi()
      df_sum <- data.frame(
        etiq  = sapply(res, function(r) paste0(r$nivel, "\n(", format(r$concentracion, scientific=TRUE, digits=1), ")")),
        conc  = sapply(res, function(r) r$concentracion),
        u_c   = sapply(res, function(r) r$u_c),
        U_exp = sapply(res, function(r) r$U_exp),
        U_rel = sapply(res, function(r) r$U_rel_pct),
        stringsAsFactors = FALSE
      )
      save_grid(file, function() {
        p1 <- ggplot(df_sum, aes(x = reorder(etiq, conc))) +
          geom_col(aes(y = U_exp), fill = "#7b1fa2", alpha = 0.85, width = 0.6) +
          geom_errorbar(aes(ymin = u_c, ymax = U_exp), width = 0.25, color = "#4a148c", linewidth = 1) +
          geom_text(aes(y = U_exp, label = round(U_exp, 3)), vjust = -0.5, fontface = "bold", size = 3.8) +
          labs(title = "Incertidumbre expandida U (k=2)", x = NULL, y = "U (ciclos Cq)") +
          theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold", color = "#4a148c"))
        p2 <- ggplot(df_sum, aes(x = reorder(etiq, conc))) +
          geom_col(aes(y = U_rel), fill = "#388e3c", alpha = 0.85, width = 0.6) +
          geom_text(aes(y = U_rel, label = paste0(round(U_rel, 2), "%")), vjust = -0.5, fontface = "bold", size = 3.8) +
          labs(title = "Incertidumbre relativa U/media (%)", x = NULL, y = "U relativa (%)") +
          theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold", color = "#1b5e20"))
        grid.arrange(p1, p2, ncol = 2)
      }, w = 14, h = 6)
    }
  )

  # ── Presupuesto de incertidumbre ────────────────────────────
  output$dl_budget_png <- downloadHandler(
    filename = function() paste0("presupuesto_incertidumbre_", Sys.Date(), ".png"),
    content  = function(file) {
      req(analisis_pi())
      res <- analisis_pi()
      df_long <- do.call(rbind, lapply(res, function(r) {
        etiq <- paste0(r$nivel, " (", format(r$concentracion, scientific = TRUE, digits = 1), ")")
        data.frame(etiq = etiq, fuente = r$componentes$fuente,
                   pct = r$componentes$pct, stringsAsFactors = FALSE)
      }))
      fu <- unique(df_long$fuente)
      pal <- setNames(colorRampPalette(c("#1976D2","#f57c00","#2e7d32",
                                         "#7b1fa2","#c62828","#00838F"))(length(fu)), fu)
      save_gg(file, function() {
        ggplot(df_long, aes(x = reorder(etiq, -pct), y = pct, fill = fuente)) +
          geom_col(position = "stack", width = 0.65, alpha = 0.9) +
          geom_text(aes(label = ifelse(pct >= 3, paste0(round(pct, 1), "%"), "")),
                    position = position_stack(vjust = 0.5),
                    color = "white", fontface = "bold", size = 3.5) +
          scale_fill_manual(values = pal) +
          scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, 105)) +
          labs(title = "Presupuesto de Incertidumbre \u2014 contribuci\u00f3n relativa",
               subtitle = "100% = varianza total s\u00b2_I",
               x = NULL, y = "Contribuci\u00f3n (%)", fill = "Fuente") +
          coord_flip() + theme_minimal(base_size = 12) + theme(legend.position = "right")
      }, h = 7)
    }
  )


}

shinyApp(ui = ui, server = server)
