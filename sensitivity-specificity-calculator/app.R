# ============================================================
#  CALCULADORA DE PARÁMETROS DE DESEMPEÑO ANALÍTICO
#  Métodos Cualitativos de Diagnóstico Fitosanitario
#  Ejemplo demostrativo — validación de métodos bajo ISO/IEC 17025
#
#  Desarrollado por: Diana Marcela Brito Hoyos
#  Data Analyst — ejemplo con datos simulados
# ============================================================

library(shiny)
library(readxl)
library(dplyr)
library(stringr)
library(DT)
library(pagedown)   # para convertir HTML → PDF con Chrome headless
options(shiny.maxRequestSize = 30 * 1024^2)

# ============================================================
#  DATOS DE EJEMPLO: MOSCAS DE LAS FRUTAS (Tephritidae)
# ============================================================
ejemplo_moscas <- data.frame(
  Codigo = paste0("TEPH-", sprintf("%03d", 1:55)),
  Resultado_esperado = c(
    rep("Ceratitis capitata (Wiedemann, 1824)", 6),
    rep("Anastrepha striata Schiner, 1868", 5),
    rep("Anastrepha obliqua (Macquart, 1835)", 5),
    rep("Anastrepha fraterculus (Wiedemann, 1830)", 5),
    rep("Bactrocera dorsalis (Hendel, 1912)", 5),
    rep("Anastrepha ludens (Loew, 1873)", 4),
    rep("Anastrepha serpentina (Wiedemann, 1830)", 4),
    rep("Toxotrypana curvicauda Gerstaecker, 1860", 4),
    rep("Negativo para las Especies Citadas", 17)
  ),
  Resultado_obtenido = c(
    rep("Ceratitis capitata (Wiedemann, 1824)", 5),
    "Bactrocera dorsalis (Hendel, 1912)",
    rep("Anastrepha striata Schiner, 1868", 4),
    "Negativo para las Especies Citadas",
    rep("Anastrepha obliqua (Macquart, 1835)", 5),
    rep("Anastrepha fraterculus (Wiedemann, 1830)", 4),
    "Anastrepha striata Schiner, 1868",
    rep("Bactrocera dorsalis (Hendel, 1912)", 5),
    rep("Anastrepha ludens (Loew, 1873)", 3),
    "Negativo para las Especies Citadas",
    rep("Anastrepha serpentina (Wiedemann, 1830)", 4),
    rep("Toxotrypana curvicauda Gerstaecker, 1860", 4),
    rep("Negativo para las Especies Citadas", 17)
  ),
  stringsAsFactors = FALSE
)

# ============================================================
#  FUNCIONES DE CÁLCULO
# ============================================================
`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

wilson_ci <- function(x, n, z = 1.96) {
  if (is.na(n) || n == 0) return(list(p = NA_real_, lower = NA_real_, upper = NA_real_))
  n_t <- n + z^2
  p_t <- (x + z^2 / 2) / n_t
  err <- z * sqrt(p_t * (1 - p_t) / n_t)
  list(p = x / n, lower = p_t - err, upper = p_t + err)
}

clasificar_datos <- function(df) {
  es_neg <- function(x) str_detect(tolower(str_squish(as.character(x))), "negativo")
  norm_t <- function(x) str_squish(tolower(trimws(as.character(x))))
  df %>%
    mutate(
      esp_neg = es_neg(Resultado_esperado),
      obt_neg = es_neg(Resultado_obtenido),
      esp_n   = norm_t(Resultado_esperado),
      obt_n   = norm_t(Resultado_obtenido),
      Clasificacion = case_when(
        !esp_neg & !obt_neg & esp_n == obt_n   ~ "VP",
        esp_neg  & obt_neg                     ~ "VN",
        !esp_neg & (obt_neg | esp_n != obt_n)  ~ "FN",
        esp_neg  & !obt_neg                    ~ "FP",
        TRUE                                   ~ "Revisar"
      ),
      Grupo = ifelse(esp_neg, "Negativo para las Especies Citadas", Resultado_esperado)
    )
}

calcular_metricas <- function(VP, VN, FP, FN) {
  n <- VP + VN + FP + FN
  if (n == 0) return(NULL)
  Po <- (VP + VN) / n
  Pe <- ((VP + FP) * (VP + FN) + (VN + FN) * (FP + VN)) / n^2
  K  <- if (abs(1 - Pe) < 1e-10) NA_real_ else (Po - Pe) / (1 - Pe)
  list(
    VP = VP, VN = VN, FP = FP, FN = FN, n = n,
    Sen  = wilson_ci(VP, VP + FN),
    Esp  = wilson_ci(VN, VN + FP),
    Ex   = wilson_ci(VP + VN, n),
    TFN  = wilson_ci(FN, FN + VP),
    TFP  = wilson_ci(FP, FP + VN),
    Po   = Po, Pe = Pe, Kappa = K
  )
}

interp_kappa <- function(k, escala = NULL) {
  if (is.na(k) || is.nan(k)) return(list(txt = "No calculable", cls = "badge-na"))
  if (is.null(escala)) {
    # Escala predeterminada: Landis & Koch (1977)
    if (k < 0.00) return(list(txt = "Pobre — Insatisfactorio",               cls = "badge-mal"))
    if (k <= 0.20) return(list(txt = "Leve — Insatisfactorio",               cls = "badge-mal"))
    if (k <= 0.40) return(list(txt = "Aceptable — Insatisfactorio",          cls = "badge-mal"))
    if (k <= 0.60) return(list(txt = "Moderada — Cuestionable",              cls = "badge-med"))
    if (k <= 0.80) return(list(txt = "Considerable — Satisfactorio",         cls = "badge-bien"))
    return(list(txt = "Casi Perfecta — Satisfactorio",                        cls = "badge-bien"))
  }
  # Escala personalizada
  perf_cls <- c(Satisfactorio = "badge-bien", Cuestionable = "badge-med", Insatisfactorio = "badge-mal")
  for (banda in escala$bandas) {
    if (k <= banda$upper)
      return(list(txt = paste0(banda$label, " — ", banda$perf),
                  cls = unname(perf_cls[banda$perf])))
  }
  ultima <- tail(escala$bandas, 1)[[1]]
  list(txt = paste0(ultima$label, " — ", ultima$perf),
       cls = unname(perf_cls[ultima$perf]))
}

# ============================================================
#  FUNCIÓN: GENERAR REPORTE (HTML → PDF)
# ============================================================
generar_reporte_html <- function(m, rep_info = NULL, fecha = Sys.time(), escala = NULL) {

  pct  <- function(x) if (is.na(x)) "—" else sprintf("%.1f%%", x * 100)
  v4   <- function(x) if (is.na(x)) "—" else sprintf("%.4f", x)
  ci_f <- function(lo, hi) {
    if (is.na(lo) || is.na(hi)) return("—")
    sprintf("[%.1f%% — %.1f%%]", max(0, lo) * 100, min(1, hi) * 100)
  }

  # ---- Conclusiones automáticas ----
  conclusiones <- character(0)

  # Sensibilidad
  if (!is.na(m$Sen$p)) {
    if (m$Sen$p >= 0.95)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Sensibilidad Analítica (", pct(m$Sen$p), ")</b>: SATISFACTORIA. ",
        "El método detecta correctamente ≥95% de las muestras positivas, ",
        "minimizando el riesgo de organismos cuarentenarios no detectados.</li>"))
    else if (m$Sen$p >= 0.80)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Sensibilidad Analítica (", pct(m$Sen$p), ")</b>: ACEPTABLE, pero por debajo ",
        "del umbral recomendado de 95%. Se recomienda revisar el protocolo de identificación ",
        "para reducir falsos negativos.</li>"))
    else
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Sensibilidad Analítica (", pct(m$Sen$p), ")</b>: INSATISFACTORIA (&lt;80%). ",
        "Existe alto riesgo de no detectar organismos regulados. Se requiere acción urgente.</li>"))
  }

  # Especificidad
  if (!is.na(m$Esp$p)) {
    if (m$Esp$p >= 0.95)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Especificidad Analítica (", pct(m$Esp$p), ")</b>: SATISFACTORIA. ",
        "El método identifica correctamente ≥95% de las muestras negativas, ",
        "evitando cuarentenas y rechazos innecesarios.</li>"))
    else if (m$Esp$p >= 0.80)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Especificidad Analítica (", pct(m$Esp$p), ")</b>: ACEPTABLE. ",
        "Se presentan algunos falsos positivos que pueden generar restricciones innecesarias. ",
        "Revisar criterios de clasificación.</li>"))
    else
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Especificidad Analítica (", pct(m$Esp$p), ")</b>: INSATISFACTORIA. ",
        "Alta tasa de falsos positivos con impacto económico significativo en productores.</li>"))
  }

  # Exactitud
  if (!is.na(m$Ex$p)) {
    if (m$Ex$p >= 0.95)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Exactitud (", pct(m$Ex$p), ")</b>: EXCELENTE. ",
        "Más del 95% de las clasificaciones son correctas en términos globales.</li>"))
    else if (m$Ex$p >= 0.80)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Exactitud (", pct(m$Ex$p), ")</b>: ACEPTABLE. ",
        "Existe margen de mejora. Debe complementarse con la interpretación de Kappa.</li>"))
    else
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Exactitud (", pct(m$Ex$p), ")</b>: INSATISFACTORIA. ",
        "Menos del 80% de clasificaciones correctas. Se requiere revisión metodológica.</li>"))
  }

  # TFN
  if (!is.na(m$TFN$p)) {
    if (m$TFN$p == 0)
      conclusiones <- c(conclusiones,
        "<li><b>Tasa de Falsos Negativos (0.0%)</b>: ÓPTIMA. No se registraron falsos negativos.</li>")
    else if (m$TFN$p <= 0.05)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Tasa de Falsos Negativos (", pct(m$TFN$p), ")</b>: CONTROLADA (≤5%). ",
        "Nivel aceptable para diagnóstico fitosanitario.</li>"))
    else
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Tasa de Falsos Negativos (", pct(m$TFN$p), ")</b>: ELEVADA. ",
        "Riesgo significativo de diseminación de plagas cuarentenarias no detectadas. ",
        "Prioridad de mejora.</li>"))
  }

  # TFP
  if (!is.na(m$TFP$p)) {
    if (m$TFP$p == 0)
      conclusiones <- c(conclusiones,
        "<li><b>Tasa de Falsos Positivos (0.0%)</b>: ÓPTIMA. No se registraron falsos positivos.</li>")
    else if (m$TFP$p <= 0.10)
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Tasa de Falsos Positivos (", pct(m$TFP$p), ")</b>: CONTROLADA (≤10%). ",
        "Impacto económico bajo en términos de restricciones innecesarias.</li>"))
    else
      conclusiones <- c(conclusiones, paste0(
        "<li><b>Tasa de Falsos Positivos (", pct(m$TFP$p), ")</b>: ELEVADA. ",
        "Genera cuarentenas y rechazos de lotes innecesarios con pérdidas económicas. ",
        "Revisar criterios de clasificación.</li>"))
  }

  # Kappa — usa la escala activa (personalizada o Landis & Koch)
  if (!is.na(m$Kappa)) {
    ik <- interp_kappa(m$Kappa, escala)
    # Determinar si el desempeno es satisfactorio segun la escala activa
    es_sat  <- grepl("Satisfactorio",   ik$txt, ignore.case = TRUE) &
               !grepl("Insatisfactorio", ik$txt, ignore.case = TRUE)
    es_cues <- grepl("Cuestionable",    ik$txt, ignore.case = TRUE)
    texto_concl <- if (es_sat)
      paste0("El método demuestra un acuerdo satisfactorio ajustado por azar (",
             ik$txt, ").")
    else if (es_cues)
      paste0("El desempeño es cuestionable según la escala aplicada (",
             ik$txt, "). Se recomienda optimizar el protocolo.")
    else
      paste0("La concordancia es insatisfactoria según la escala aplicada (",
             ik$txt, "). Se requiere revisión integral del método.")
    conclusiones <- c(conclusiones, paste0(
      "<li><b>Kappa de Cohen (κ = ", v4(m$Kappa), ")</b>: ",
      texto_concl, "</li>"))
  }

  # Conclusión general — kappa se evalúa con la escala activa
  sen_ok  <- !is.na(m$Sen$p) && m$Sen$p >= 0.95
  esp_ok  <- !is.na(m$Esp$p) && m$Esp$p >= 0.95
  kap_ik  <- interp_kappa(m$Kappa, escala)
  kap_ok  <- !is.na(m$Kappa) && grepl("Satisfactorio", kap_ik$txt, ignore.case = TRUE) &&
               !grepl("Insatisfactorio", kap_ik$txt, ignore.case = TRUE)
  kap_med <- !is.na(m$Kappa) && grepl("Cuestionable|Considerable|Satisfactorio", kap_ik$txt,
               ignore.case = TRUE)
  veredicto <- if (sen_ok && esp_ok && kap_ok)
    "<span style='color:#1B5E20;font-weight:700;'>✅ El método CUMPLE los criterios de desempeño para diagnóstico fitosanitario .</span>"
  else if ((sen_ok || esp_ok) && kap_med)
    "<span style='color:#E65100;font-weight:700;'>⚠ El método presenta un desempeño PARCIALMENTE SATISFACTORIO. Se recomiendan acciones de mejora específicas.</span>"
  else
    "<span style='color:#C62828;font-weight:700;'>❌ El método NO CUMPLE los criterios mínimos. Se requiere revisión y mejora del protocolo antes de su uso diagnóstico oficial.</span>"

  # ---- Sección de repetibilidad ----
  rep_section <- ""
  if (!is.null(rep_info)) {
    rep_section <- paste0(
      "<h2 style='color:#1B5E20;border-bottom:2px solid #8BC34A;padding-bottom:6px;'>",
      "🔁 Repetibilidad</h2>",
      "<table style='width:100%;border-collapse:collapse;font-size:13px;'>",
      "<thead><tr>",
      "<th style='background:#2E7D32;color:white;padding:8px;text-align:left;'>Parámetro</th>",
      "<th style='background:#2E7D32;color:white;padding:8px;text-align:left;'>Valor</th>",
      "<th style='background:#2E7D32;color:white;padding:8px;text-align:left;'>Interpretación</th>",
      "</tr></thead><tbody>",
      "<tr><td style='padding:6px 8px;border-bottom:1px solid #ddd;'>Accordance</td>",
      "<td style='padding:6px 8px;border-bottom:1px solid #ddd;font-weight:700;'>",
      if (!is.null(rep_info$Acc) && !is.na(rep_info$Acc)) sprintf("%.4f", rep_info$Acc) else "—",
      "</td><td style='padding:6px 8px;border-bottom:1px solid #ddd;'>",
      if (!is.null(rep_info$Acc) && !is.na(rep_info$Acc))
        if (rep_info$Acc >= 0.95) "✅ Satisfactoria (≥0.95)"
        else if (rep_info$Acc >= 0.80) "⚠ Aceptable (0.80–0.94)"
        else "❌ Insatisfactoria (<0.80)"
      else "—",
      "</td></tr>",
      "<tr><td style='padding:6px 8px;border-bottom:1px solid #ddd;'>κ Kappa Repetibilidad</td>",
      "<td style='padding:6px 8px;border-bottom:1px solid #ddd;font-weight:700;'>",
      if (!is.null(rep_info$Kr) && !is.na(rep_info$Kr)) sprintf("%.4f", rep_info$Kr) else "—",
      "</td><td style='padding:6px 8px;border-bottom:1px solid #ddd;'>",
      if (!is.null(rep_info$Kr) && !is.na(rep_info$Kr)) interp_kappa(rep_info$Kr, escala)$txt else "—",
      "</td></tr>",
      "</tbody></table>"
    )
  }

  # ---- HTML final (optimizado para impresión A4 → PDF) ----
  paste0('<!DOCTYPE html>
<html lang="es">
<head>
<meta charset="UTF-8">
<title>Reporte de Desempeño Analítico</title>
<style>
  @page {
    size: A4;
    margin: 18mm 16mm 18mm 16mm;
    @bottom-center {
      content: "Reporte de Desempeño Analítico | Diana Marcela Brito Hoyos  |  Pag. " counter(page) " de " counter(pages);
      font-size: 9px; color: #aaa;
    }
  }
  * { box-sizing: border-box; }
  body { font-family: "Helvetica Neue", Arial, sans-serif; font-size: 12px;
         background: white; margin: 0; padding: 0; color: #333; }
  .container { width: 100%; padding: 0; }
  .banner { background: linear-gradient(135deg,#1B5E20 0%,#2E7D32 55%,#558B2F 100%) !important;
            -webkit-print-color-adjust: exact; print-color-adjust: exact;
            color: white; padding: 18px 24px; border-radius: 6px;
            margin-bottom: 22px; page-break-inside: avoid; }
  .banner h1 { margin: 0 0 4px; font-size: 18px; }
  .banner p  { margin: 2px 0; font-size: 11px; opacity: .9; }
  h2 { color: #1B5E20; border-bottom: 2px solid #8BC34A;
       padding-bottom: 5px; margin-top: 22px; font-size: 13.5px;
       page-break-after: avoid; -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  table { width: 100%; border-collapse: collapse; font-size: 11.5px; margin-top: 8px;
          page-break-inside: avoid; }
  thead th { background: #2E7D32 !important; color: white !important; padding: 7px 9px;
             text-align: left; -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  tbody td { padding: 6px 9px; border-bottom: 1px solid #E0E0E0; }
  tbody tr:nth-child(even) { background: #F9FBF9 !important;
    -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  .conclusiones { background: #F1F8E9 !important; border: 1px solid #A5D6A7;
                  border-radius: 6px; padding: 14px 18px; margin-top: 10px;
                  page-break-inside: avoid;
                  -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  .conclusiones ul { margin: 6px 0; padding-left: 16px; line-height: 1.8; }
  .conclusiones li { margin-bottom: 5px; }
  .veredicto { background: #FAFAFA !important; border: 1px solid #DDD;
               border-radius: 6px; padding: 12px 16px; margin-top: 14px;
               font-size: 13px; page-break-inside: avoid;
               -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  .cnt-grid { display: flex; gap: 10px; margin: 12px 0; flex-wrap: nowrap; }
  .cnt-item { flex: 1; text-align: center; padding: 12px 6px;
              border-radius: 6px; border: 2px solid; page-break-inside: avoid;
              -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  .cnt-verde { background: #E8F5E9 !important; border-color: #66BB6A !important; }
  .cnt-rojo  { background: #FFEBEE !important; border-color: #EF5350 !important; }
  .cnt-num   { font-size: 26px; font-weight: 700; }
  .cnt-lbl   { font-size: 10px; color: #555; margin-top: 3px; }
  .rep-table { width: 100%; border-collapse: collapse; font-size: 11px; margin-top: 8px; }
  .rep-table th { background: #558B2F !important; color: white !important; padding: 6px 8px;
                  text-align: left; -webkit-print-color-adjust: exact; print-color-adjust: exact; }
  .rep-table td { padding: 5px 8px; border-bottom: 1px solid #E0E0E0; }
  .note { font-size: 10px; color: #888; font-style: italic; margin-top: 5px; }
  .footer { margin-top: 24px; padding-top: 12px; border-top: 1px solid #DDD;
            font-size: 10px; color: #aaa; text-align: center; }
  .section-box { border: 1px solid #C8E6C9; border-radius: 6px; padding: 12px 16px;
                 margin-bottom: 14px; page-break-inside: avoid;
                 -webkit-print-color-adjust: exact; print-color-adjust: exact; }
</style>
</head>
<body>
<div class="container">

  <div class="banner">
    <h1>🌿 Reporte de Parámetros de Desempeño</h1>
    <p>Métodos Cualitativos de Diagnóstico Fitosanitario</p>
    <p>Laboratorio de Diagnóstico Analítico (ejemplo demostrativo)</p>
    <p style="margin-top:8px;opacity:.75;">Generado el: ', format(fecha, "%d de %B de %Y, %H:%M"), ' &nbsp;|&nbsp;
       Elaborado por: Diana Brito Hoyos</p>
  </div>

  <h2>🧮 Tabla de Contingencia</h2>
  <div class="cnt-grid">
    <div class="cnt-item cnt-verde">
      <div class="cnt-num" style="color:#2E7D32;">', m$VP, '</div>
      <div class="cnt-lbl">✅ Verdaderos Positivos (VP)</div>
    </div>
    <div class="cnt-item cnt-verde">
      <div class="cnt-num" style="color:#2E7D32;">', m$VN, '</div>
      <div class="cnt-lbl">✅ Verdaderos Negativos (VN)</div>
    </div>
    <div class="cnt-item cnt-rojo">
      <div class="cnt-num" style="color:#C62828;">', m$FP, '</div>
      <div class="cnt-lbl">❌ Falsos Positivos (FP)</div>
    </div>
    <div class="cnt-item cnt-rojo">
      <div class="cnt-num" style="color:#C62828;">', m$FN, '</div>
      <div class="cnt-lbl">❌ Falsos Negativos (FN)</div>
    </div>
  </div>
  <p style="font-size:12px;color:#555;">
    <b>Total:</b> ', m$n, ' muestras &nbsp;|&nbsp;
    <b>Correctas:</b> <span style="color:#1B5E20;font-weight:700;">', m$VP + m$VN, '</span> &nbsp;|&nbsp;
    <b>Errores:</b> <span style="color:#C62828;font-weight:700;">', m$FP + m$FN, '</span>
  </p>

  <h2>📈 Parámetros de Desempeño — IC al 95% (Método de Wilson)</h2>
  <table>
    <thead><tr>
      <th>Parámetro</th><th>Valor</th><th>IC 95%</th><th>Fórmula aplicada</th>
    </tr></thead>
    <tbody>
      <tr>
        <td><b>Sensibilidad Analítica</b></td>
        <td><b>', pct(m$Sen$p), '</b></td>
        <td>', ci_f(m$Sen$lower, m$Sen$upper), '</td>
        <td>VP / (VP+FN) = ', m$VP, ' / ', m$VP + m$FN, '</td>
      </tr>
      <tr>
        <td><b>Especificidad Analítica</b></td>
        <td><b>', pct(m$Esp$p), '</b></td>
        <td>', ci_f(m$Esp$lower, m$Esp$upper), '</td>
        <td>VN / (VN+FP) = ', m$VN, ' / ', m$VN + m$FP, '</td>
      </tr>
      <tr>
        <td><b>Exactitud (Veracidad)</b></td>
        <td><b>', pct(m$Ex$p), '</b></td>
        <td>', ci_f(m$Ex$lower, m$Ex$upper), '</td>
        <td>(VP+VN) / n = ', m$VP + m$VN, ' / ', m$n, '</td>
      </tr>
      <tr>
        <td><b>Tasa de Falsos Negativos</b></td>
        <td><b>', pct(m$TFN$p), '</b></td>
        <td>', ci_f(m$TFN$lower, m$TFN$upper), '</td>
        <td>FN / (FN+VP) = ', m$FN, ' / ', m$FN + m$VP, '</td>
      </tr>
      <tr>
        <td><b>Tasa de Falsos Positivos</b></td>
        <td><b>', pct(m$TFP$p), '</b></td>
        <td>', ci_f(m$TFP$lower, m$TFP$upper), '</td>
        <td>FP / (FP+VN) = ', m$FP, ' / ', m$FP + m$VN, '</td>
      </tr>
      <tr>
        <td><b>κ Kappa de Cohen</b></td>
        <td><b>', v4(m$Kappa), '</b></td>
        <td>—</td>
        <td>', interp_kappa(m$Kappa, escala)$txt, '</td>
      </tr>
    </tbody>
  </table>
  <p style="font-size:10.5px;color:#888;margin-top:6px;font-style:italic;">
    Nota técnica: IC calculados con el método de Wilson (Brown, Cai &amp; DasGupta, 2001; AOAC).
    ', if (is.null(escala)) "κ interpretado según Landis &amp; Koch (1977)." else "κ interpretado con escala personalizada.", '
  </p>

  ', rep_section, '

  <h2>📋 Conclusiones del Análisis</h2>
  <div class="conclusiones">
    <ul>', paste(conclusiones, collapse = "\n"), '</ul>
  </div>

  <div class="veredicto">
    <b>Veredicto General:</b><br>', veredicto, '
  </div>

  <div class="footer">
    Reporte generado automáticamente por la Calculadora de Parámetros de Desempeño Analítico<br>
    <b>Diana Marcela Brito Hoyos</b> | Data Analyst
  </div>

</div>
</body>
</html>')
}

# ============================================================
#  CSS IDENTIDAD VISUAL
# ============================================================
lab_css <- "
body { background:#f4f6f8; font-family:'Helvetica Neue',Helvetica,Arial,sans-serif; font-size:14px; }

/* Encabezado único */
.lab-banner {
  background:linear-gradient(135deg,#1B5E20 0%,#2E7D32 55%,#558B2F 100%);
  color:white; padding:18px 26px; border-radius:0 0 10px 10px;
  margin-bottom:20px; box-shadow:0 3px 10px rgba(0,0,0,.15);
  position:relative;
}
.lab-banner h2 { margin:0 0 3px; font-size:20px; font-weight:700; }
.lab-banner .lab-subtitle { margin:2px 0; font-size:12px; opacity:.85; }
.lab-banner .lab-author {
  position:absolute; top:50%; right:26px; transform:translateY(-50%);
  text-align:right; font-size:11.5px; opacity:.90; line-height:1.5;
}
@media (max-width:700px) {
  .lab-banner .lab-author { position:static; transform:none; text-align:left; margin-top:8px; }
}

/* Botón de reporte */
.btn-report {
  background:#0D47A1; color:white!important; border:none; border-radius:6px;
  padding:9px 0; font-weight:600; width:100%; margin-top:5px; display:block;
}
.btn-report:hover { background:#0A2F6B; }

/* Contenedores */
.panel-box {
  background:white; border-radius:10px; padding:18px 20px;
  margin-bottom:14px; box-shadow:0 2px 8px rgba(0,0,0,.07);
  border-left:4px solid #2E7D32;
}
.sec-title {
  font-size:14.5px; font-weight:700; color:#1B5E20;
  border-bottom:2px solid #8BC34A; padding-bottom:5px; margin-bottom:14px;
}
.metric-card {
  background:#FAFAFA; border-radius:8px; padding:13px 15px;
  margin-bottom:11px; border-top:3px solid #8BC34A;
  box-shadow:0 1px 4px rgba(0,0,0,.05);
}
.metric-card.error { border-top-color:#E53935; }
.metric-lbl { font-size:13px; font-weight:600; color:#333; margin-bottom:2px; }
.metric-val { font-size:25px; font-weight:700; color:#2E7D32; line-height:1.2; }
.metric-val.rojo { color:#C62828; }
.metric-sub { font-size:11.5px; color:#666; margin-top:2px; }
.formula-box {
  background:#F8FBF8; border:1px solid #C8E6C9; border-radius:5px;
  padding:5px 9px; font-size:11.5px; color:#444; margin:5px 0;
  font-family:'Courier New',monospace; word-break:break-all;
}
.expl-box {
  background:#F1F8E9; border-left:3px solid #8BC34A;
  padding:7px 11px; border-radius:0 5px 5px 0;
  font-size:11.5px; color:#444; margin-top:5px; line-height:1.5;
}
.expl-alert {
  background:#E8F5E9; border:1px solid #A5D6A7; border-radius:6px;
  padding:8px 13px; font-size:12px; color:#2E7D32; margin-bottom:10px;
}
.badge-kappa { display:inline-block; padding:3px 11px; border-radius:20px;
               font-size:11.5px; font-weight:600; }
.badge-bien  { background:#E8F5E9; color:#1B5E20; border:1px solid #A5D6A7; }
.badge-med   { background:#FFF8E1; color:#E65100; border:1px solid #FFE082; }
.badge-mal   { background:#FFEBEE; color:#C62828; border:1px solid #EF9A9A; }
.badge-na    { background:#F5F5F5; color:#777;    border:1px solid #DDD;    }
.cnt-box { text-align:center; padding:13px 8px; border-radius:8px; border:2px solid; margin:3px; }
.cnt-verde { background:#E8F5E9; border-color:#66BB6A; }
.cnt-rojo  { background:#FFEBEE; border-color:#EF5350; }
.cnt-num   { font-size:30px; font-weight:700; }
.cnt-lbl   { font-size:10.5px; color:#555; margin-top:2px; }
.btn-lab { background:#2E7D32; color:white!important; border:none; border-radius:6px;
            padding:9px 0; font-weight:600; width:100%; margin-top:5px; display:block; }
.btn-lab:hover { background:#1B5E20; }
.btn-ej  { background:#558B2F; color:white!important; border:none; border-radius:6px;
            padding:9px 0; font-weight:600; width:100%; margin-top:5px; display:block; }
.btn-ej:hover { background:#33691E; }
.nav-tabs>li.active>a { border-top:3px solid #2E7D32!important;
                         color:#2E7D32!important; font-weight:600; }
/* Escala kappa personalizada */
.btn-escala { background:#6A1B9A; color:white!important; border:none; border-radius:6px;
              padding:7px 0; font-weight:600; width:100%; margin-top:6px; display:block; }
.btn-escala:hover { background:#4A148C; }
.banda-box { border:1px solid #EEE; border-radius:5px; padding:6px 9px;
             margin-bottom:5px; background:#FAFAFA; }
.banda-hdr { font-size:10.5px; color:#888; margin-bottom:4px; font-weight:600; }
hr.lab { border-color:#C8E6C9; margin:12px 0; }
table.tabla-resumen { width:100%; border-collapse:collapse; font-size:12.5px; }
table.tabla-resumen th { background:#2E7D32; color:white; padding:7px 10px; text-align:left; }
table.tabla-resumen td { padding:6px 10px; border-bottom:1px solid #E0E0E0; }
table.tabla-resumen tr:nth-child(even) { background:#F9FBF9; }
"

# ============================================================
#  SHINY UI
# ============================================================
ui <- fluidPage(
  tags$head(tags$style(HTML(lab_css))),

  # ---- Encabezado único unificado ----
  div(class = "lab-banner",
    tags$h2("\U0001F33F Calculadora de Parámetros de Desempeño", style = "text-align:center;"),
    tags$p(class = "lab-subtitle",
      "Métodos Cualitativos de Diagnóstico Fitosanitario",
       style = "text-align:center;"),
    tags$br(),
    tags$p(class = "lab-subtitle",
      "Laboratorio de Diagnóstico Analítico (ejemplo demostrativo)"),
    tags$p(class = "lab-subtitle",
           "Laboratorio de Diagnóstico Fitosanitario (ejemplo)"),
    tags$p(class = "lab-subtitle",
           "Área de Investigación e Innovación Analítica"),
    div(class = "lab-author",
        tags$br(),
        tags$br(),
      tags$b("Diana Marcela Brito Hoyos"),
      tags$br(),
      "Data Analyst",
      tags$br(),
      "Ejemplo demostrativo"
    )
  ),

  fluidRow(

    # ===================== PANEL IZQUIERDO =====================
    column(4,
      div(class = "panel-box",
        tabsetPanel(id = "modo_entrada",

          # ---- Pestaña Manual ----
          tabPanel("✏ Manual",
            br(),
            div(class = "expl-alert",
              tags$b("Ingrese los conteos"), " de la tabla de contingencia."
            ),
            fluidRow(
              column(6, numericInput("inp_VP",
                tags$span("✅ Verdaderos Positivos (VP)", style = "font-size:12px;"),
                value = NULL, min = 0, step = 1)),
              column(6, numericInput("inp_VN",
                tags$span("✅ Verdaderos Negativos (VN)", style = "font-size:12px;"),
                value = NULL, min = 0, step = 1))
            ),
            fluidRow(
              column(6, numericInput("inp_FP",
                tags$span("❌ Falsos Positivos (FP)", style = "font-size:12px;"),
                value = NULL, min = 0, step = 1)),
              column(6, numericInput("inp_FN",
                tags$span("❌ Falsos Negativos (FN)", style = "font-size:12px;"),
                value = NULL, min = 0, step = 1))
            ),
            tags$hr(class = "lab"),
            div(class = "sec-title", "\U0001F501 Repetibilidad (Modo Manual)"),
            div(class = "expl-alert",
              "Ingrese los datos agregados del análisis de repetibilidad."
            ),
            numericInput("rep_total_m",
              tags$span("Total de muestras evaluadas", style = "font-size:12px;"),
              value = NULL, min = 1),
            numericInput("rep_ok_m",
              tags$span("Identificaciones correctas", style = "font-size:12px;"),
              value = NULL, min = 0),
            numericInput("rep_ncat_m",
              tags$span("Número de categorías (≥4 muestras c/u)", style = "font-size:12px;"),
              value = NULL, min = 1),
            br(),
            actionButton("btn_calc_manual", "\U0001F4CA Calcular", class = "btn-lab")
          ),

          # ---- Pestaña Excel ----
          tabPanel("\U0001F4C1 Excel",
            br(),
            div(class = "expl-alert",
              tags$b("Formato requerido:"), br(),
              "• Columnas: ", tags$b("Resultado_esperado"), " y ",
              tags$b("Resultado_obtenido"), br(),
              "• Las muestras negativas deben contener la palabra ",
              tags$b("'negativo'"), ".", br(),
              "• Columna opcional: ", tags$b("Codigo"), " (identificador de muestra)."
            ),
            fileInput("archivo_xl", "Cargar archivo Excel (.xlsx):",
              accept = c(".xlsx", ".xls"),
              buttonLabel = "Seleccionar",
              placeholder = "Sin archivo seleccionado"),
            numericInput("rep_min_xl",
              tags$span("Mín. muestras por categoría (repetibilidad):",
                        style = "font-size:12px;"),
              value = 4, min = 1),
            actionButton("btn_cargar_xl", "\U0001F4C2 Cargar y calcular",
                         class = "btn-lab"),
            tags$hr(class = "lab"),
            actionButton("btn_ejemplo",
              "\U0001F99F Cargar datos de ejemplo",
              class = "btn-ej")
          )
        )
      ),

      # ---- Panel escala Kappa personalizada ----
      div(class = "panel-box", style = "border-left-color:#6A1B9A;padding-bottom:10px;",
        div(class = "sec-title", style = "color:#6A1B9A;border-bottom-color:#CE93D8;",
          "📐 Escala de Interpretación κ Kappa"),
        radioButtons("tipo_escala", NULL,
          choices = c("Landis & Koch (1977) — Predeterminada" = "landis",
                      "Personalizada" = "custom"),
          selected = "landis"),
        conditionalPanel("input.tipo_escala == 'custom'",
          tags$p(style = "font-size:11px;color:#666;margin:0 0 8px;",
            "Edite los límites superiores y etiquetas de cada banda."),
          div(class = "banda-box",
            div(class = "banda-hdr", "Banda 1 — k < 0 (umbral fijo)"),
            fluidRow(
              column(7, textInput("kappa_lbl_1", "Concordancia", value = "Pobre", width = "100%")),
              column(5, selectInput("kappa_perf_1", "Desempeño",
                choices = c("Satisfactorio","Cuestionable","Insatisfactorio"),
                selected = "Insatisfactorio", width = "100%"))
            )
          ),
          div(class = "banda-box",
            div(class = "banda-hdr", "Banda 2 — k ≤ límite"),
            fluidRow(
              column(3, numericInput("kappa_thr_2", "≤", value = 0.20, min = 0, max = 1, step = 0.01, width = "100%")),
              column(5, textInput("kappa_lbl_2", "Concordancia", value = "Leve", width = "100%")),
              column(4, selectInput("kappa_perf_2", "Desempeño",
                choices = c("Satisfactorio","Cuestionable","Insatisfactorio"),
                selected = "Insatisfactorio", width = "100%"))
            )
          ),
          div(class = "banda-box",
            div(class = "banda-hdr", "Banda 3 — k ≤ límite"),
            fluidRow(
              column(3, numericInput("kappa_thr_3", "≤", value = 0.40, min = 0, max = 1, step = 0.01, width = "100%")),
              column(5, textInput("kappa_lbl_3", "Concordancia", value = "Aceptable", width = "100%")),
              column(4, selectInput("kappa_perf_3", "Desempeño",
                choices = c("Satisfactorio","Cuestionable","Insatisfactorio"),
                selected = "Insatisfactorio", width = "100%"))
            )
          ),
          div(class = "banda-box",
            div(class = "banda-hdr", "Banda 4 — k ≤ límite"),
            fluidRow(
              column(3, numericInput("kappa_thr_4", "≤", value = 0.60, min = 0, max = 1, step = 0.01, width = "100%")),
              column(5, textInput("kappa_lbl_4", "Concordancia", value = "Moderada", width = "100%")),
              column(4, selectInput("kappa_perf_4", "Desempeño",
                choices = c("Satisfactorio","Cuestionable","Insatisfactorio"),
                selected = "Cuestionable", width = "100%"))
            )
          ),
          div(class = "banda-box",
            div(class = "banda-hdr", "Banda 5 — k ≤ límite"),
            fluidRow(
              column(3, numericInput("kappa_thr_5", "≤", value = 0.80, min = 0, max = 1, step = 0.01, width = "100%")),
              column(5, textInput("kappa_lbl_5", "Concordancia", value = "Considerable", width = "100%")),
              column(4, selectInput("kappa_perf_5", "Desempeño",
                choices = c("Satisfactorio","Cuestionable","Insatisfactorio"),
                selected = "Satisfactorio", width = "100%"))
            )
          ),
          div(class = "banda-box",
            div(class = "banda-hdr", "Banda 6 — k ≤ 1.00 (umbral fijo)"),
            fluidRow(
              column(7, textInput("kappa_lbl_6", "Concordancia", value = "Casi Perfecta", width = "100%")),
              column(5, selectInput("kappa_perf_6", "Desempeño",
                choices = c("Satisfactorio","Cuestionable","Insatisfactorio"),
                selected = "Satisfactorio", width = "100%"))
            )
          ),
          actionButton("btn_aplicar_escala", "✓ Aplicar escala personalizada", class = "btn-escala")
        )
      ),

      # ---- Botón de reporte (siempre visible) ----
      uiOutput("ui_btn_reporte")
    ),

    # ===================== PANEL DERECHO: RESULTADOS =====================
    column(8,
      uiOutput("resultados_main")
    )
  )
)

# ============================================================
#  SHINY SERVER
# ============================================================
server <- function(input, output, session) {

  rv <- reactiveValues(
    m            = NULL,
    datos        = NULL,
    modo         = NULL,
    rep_cfg      = list(),
    rep_info     = NULL,    # lista con Acc y Kr para el reporte
    escala_kappa = NULL     # NULL = Landis & Koch; list(bandas=...) = personalizada
  )

  # ---- ESCALA KAPPA: volver a Landis & Koch ----
  observeEvent(input$tipo_escala, {
    if (input$tipo_escala == "landis") rv$escala_kappa <- NULL
  }, ignoreInit = TRUE)

  # ---- ESCALA KAPPA: aplicar personalizada ----
  observeEvent(input$btn_aplicar_escala, {
    thrs <- c(input$kappa_thr_2, input$kappa_thr_3, input$kappa_thr_4, input$kappa_thr_5)
    if (any(is.na(thrs)) || any(diff(thrs) <= 0) || thrs[1] <= 0 || thrs[4] >= 1) {
      showNotification(
        "⚠ Los límites deben ser valores distintos en orden creciente entre 0 y 1.",
        type = "warning"); return()
    }
    rv$escala_kappa <- list(bandas = list(
      list(upper = -1e-10,            label = input$kappa_lbl_1, perf = input$kappa_perf_1),
      list(upper = input$kappa_thr_2, label = input$kappa_lbl_2, perf = input$kappa_perf_2),
      list(upper = input$kappa_thr_3, label = input$kappa_lbl_3, perf = input$kappa_perf_3),
      list(upper = input$kappa_thr_4, label = input$kappa_lbl_4, perf = input$kappa_perf_4),
      list(upper = input$kappa_thr_5, label = input$kappa_lbl_5, perf = input$kappa_perf_5),
      list(upper = 1.00,              label = input$kappa_lbl_6, perf = input$kappa_perf_6)
    ))
    showNotification("✅ Escala personalizada aplicada.", type = "message", duration = 3)
  })

  # ---- MODO MANUAL ----
  observeEvent(input$btn_calc_manual, {
    get_int <- function(x) {
      v <- suppressWarnings(as.integer(x))
      if (is.null(v) || is.na(v) || v < 0) NA_integer_ else v
    }
    vp <- get_int(input$inp_VP); vn <- get_int(input$inp_VN)
    fp <- get_int(input$inp_FP); fn <- get_int(input$inp_FN)

    if (any(is.na(c(vp, vn, fp, fn)))) {
      showNotification("⚠ Ingrese valores enteros ≥0 en los cuatro campos.",
                       type = "warning"); return()
    }
    rv$m     <- calcular_metricas(vp, vn, fp, fn)
    rv$datos <- NULL
    rv$modo  <- "manual"
    rv$rep_cfg <- list(
      total = input$rep_total_m,
      ok    = input$rep_ok_m,
      ncat  = input$rep_ncat_m
    )

    # Calcular repetibilidad manual para reporte
    rt <- input$rep_total_m; rok <- input$rep_ok_m; rncat <- input$rep_ncat_m
    if (!is.null(rt) && !is.null(rok) && !is.na(rt) && !is.na(rok) && rt > 0) {
      k <- as.integer(rok); n <- as.integer(rt); nk <- n - k
      Acc <- if (n <= 1) NA_real_ else (k*(k-1) + nk*(nk-1)) / (n*(n-1))
      Kr  <- if (!is.null(rncat) && !is.na(rncat) && rncat > 0) {
               Pe_r <- 1 / rncat
               if (abs(1-Pe_r) < 1e-10) 1.0 else (k/n - Pe_r) / (1 - Pe_r)
             } else NA_real_
      rv$rep_info <- list(Acc = Acc, Kr = Kr)
    } else {
      rv$rep_info <- NULL
    }
  })

  # ---- MODO EXCEL ----
  leer_y_clasificar <- function(df) {
    nms   <- tolower(str_squish(names(df)))
    names(df) <- nms
    col_e <- names(df)[str_detect(nms, "esperado")][1]
    col_o <- names(df)[str_detect(nms, "obtenido")][1]
    if (is.na(col_e) || is.na(col_o)) {
      showNotification(
        "❌ No se encontraron columnas 'Resultado_esperado' y 'Resultado_obtenido'.",
        type = "error"); return(NULL)
    }
    df2 <- df %>%
      rename(Resultado_esperado = !!col_e, Resultado_obtenido = !!col_o) %>%
      filter(!is.na(Resultado_esperado), !is.na(Resultado_obtenido),
             trimws(Resultado_esperado) != "", trimws(Resultado_obtenido) != "")
    clasificar_datos(df2)
  }

  extraer_conteos <- function(datos) {
    t   <- table(datos$Clasificacion)
    get <- function(cls) ifelse(cls %in% names(t), as.integer(t[cls]), 0L)
    list(VP = get("VP"), VN = get("VN"), FP = get("FP"), FN = get("FN"))
  }

  calcular_rep_excel <- function(datos, min_m) {
    grupos <- datos %>%
      group_by(Grupo) %>%
      summarise(N = n(), Ok = sum(Clasificacion %in% c("VP","VN")), .groups = "drop") %>%
      filter(N >= min_m)
    if (nrow(grupos) == 0) return(NULL)
    k  <- sum(grupos$Ok); n <- sum(grupos$N); nk <- n - k; ng <- nrow(grupos)
    Acc <- if (n <= 1) NA_real_ else (k*(k-1) + nk*(nk-1)) / (n*(n-1))
    Pe_r <- 1 / ng
    Kr   <- if (abs(1 - Pe_r) < 1e-10) 1.0 else (k/n - Pe_r) / (1 - Pe_r)
    list(Acc = Acc, Kr = Kr)
  }

  observeEvent(input$btn_cargar_xl, {
    req(input$archivo_xl)
    tryCatch({
      df_raw <- read_excel(input$archivo_xl$datapath)
      datos  <- leer_y_clasificar(df_raw)
      if (is.null(datos)) return()
      cnt        <- extraer_conteos(datos)
      rv$m       <- calcular_metricas(cnt$VP, cnt$VN, cnt$FP, cnt$FN)
      rv$datos   <- datos
      rv$modo    <- "excel"
      rv$rep_cfg <- list(min_m = input$rep_min_xl)
      rv$rep_info <- calcular_rep_excel(datos, input$rep_min_xl %||% 4)
      showNotification(
        paste("✅ Archivo cargado:", nrow(datos), "muestras clasificadas."),
        type = "message", duration = 4)
    }, error = function(e) {
      showNotification(paste("❌ Error al leer:", e$message), type = "error")
    })
  })

  # ---- DATOS DE EJEMPLO ----
  observeEvent(input$btn_ejemplo, {
    datos  <- clasificar_datos(ejemplo_moscas)
    cnt    <- extraer_conteos(datos)
    rv$m       <- calcular_metricas(cnt$VP, cnt$VN, cnt$FP, cnt$FN)
    rv$datos   <- datos
    rv$modo    <- "excel"
    rv$rep_cfg <- list(min_m = 4)
    rv$rep_info <- calcular_rep_excel(datos, 4)
    updateTabsetPanel(session, "modo_entrada", selected = "\U0001F4C1 Excel")
    showNotification(
      "\U0001F99F Datos de ejemplo cargados: 55 muestras de Tephritidae.",
      type = "message", duration = 5)
  })

  # ---- TABLA REPETIBILIDAD (Excel) ----
  output$tabla_rep <- renderTable({
    req(rv$datos, rv$rep_cfg$min_m)
    min_m <- rv$rep_cfg$min_m %||% 4
    rv$datos %>%
      group_by(Categoria = Grupo) %>%
      summarise(
        N_Muestras        = n(),
        Aciertos          = sum(Clasificacion %in% c("VP", "VN")),
        Errores           = sum(Clasificacion %in% c("FP", "FN")),
        `Tasa de Acierto` = sprintf("%.1f%%", Aciertos / N_Muestras * 100),
        .groups = "drop"
      ) %>%
      filter(N_Muestras >= min_m)
  }, striped = TRUE, hover = TRUE, spacing = "s",
     align = "lcccc", width = "100%")

  # ---- TABLA DATOS CRUDOS (Excel) ----
  output$tabla_raw <- renderDT({
    req(rv$datos)

    # Seleccionar y renombrar solo las columnas presentes (Codigo es opcional)
    cols_map <- c(
      Codigo             = "Codigo",
      Resultado_esperado = "Resultado Esperado",
      Resultado_obtenido = "Resultado Obtenido",
      Clasificacion      = "Clasificacion"
    )
    cols_pres  <- intersect(names(cols_map), names(rv$datos))
    df_show    <- rv$datos[, cols_pres, drop = FALSE]
    names(df_show) <- cols_map[cols_pres]

    # Indice numerico de la columna Clasificacion (evita error por nombre)
    col_idx <- which(names(df_show) == "Clasificacion")

    datatable(
      df_show, rownames = FALSE,
      options = list(
        pageLength = 10, scrollX = TRUE,
        language = list(
          url = "//cdn.datatables.net/plug-ins/1.10.25/i18n/Spanish.json")
      ),
      class = "stripe hover compact"
    ) %>%
      formatStyle(col_idx,
        backgroundColor = styleEqual(
          c("VP","VN","FP","FN"), c("#E8F5E9","#E8F5E9","#FFEBEE","#FFEBEE")),
        color = styleEqual(
          c("VP","VN","FP","FN"), c("#1B5E20","#1B5E20","#C62828","#C62828")),
        fontWeight = "bold"
      )
  })

  # ---- BOTÓN DE REPORTE (aparece cuando hay resultados) ----
  output$ui_btn_reporte <- renderUI({
    req(rv$m)
    div(class = "panel-box", style = "border-left-color:#0D47A1;",
      div(class = "sec-title", style = "color:#0D47A1;border-bottom-color:#90CAF9;",
        "\U0001F4CB Reporte"),
      tags$p(style = "font-size:12px;color:#555;margin-bottom:8px;",
        "Descarga un reporte PDF con los resultados y conclusiones del análisis."),
      downloadButton("btn_descargar_reporte",
        "\U0001F4E5 Descargar Reporte PDF",
        class = "btn-report")
    )
  })

  # ---- DESCARGA DEL REPORTE EN PDF ----
  output$btn_descargar_reporte <- downloadHandler(
    filename = function() {
      paste0("Reporte_Desempeño_Analitico_", format(Sys.Date(), "%Y%m%d"), ".pdf")
    },
    content = function(file) {
      req(rv$m)

      # 1. Generar HTML en archivo temporal
      html_content <- generar_reporte_html(
        m        = rv$m,
        rep_info = rv$rep_info,
        fecha    = Sys.time(),
        escala   = rv$escala_kappa
      )
      tmp_html <- tempfile(fileext = ".html")
      writeLines(html_content, tmp_html, useBytes = TRUE)

      # 2. Convertir HTML → PDF con Chrome headless (pagedown)
      pagedown::chrome_print(
        input  = tmp_html,
        output = file,
        wait   = 5,
        options = list(
          printBackground = TRUE,
          paperWidth      = 8.27,   # A4 pulgadas
          paperHeight     = 11.69,
          marginTop       = 0.71,
          marginBottom    = 0.71,
          marginLeft      = 0.63,
          marginRight     = 0.63
        )
      )
      unlink(tmp_html)
    },
    contentType = "application/pdf"
  )

  # ============================================================
  #  PANEL PRINCIPAL DE RESULTADOS
  # ============================================================
  output$resultados_main <- renderUI({

    if (is.null(rv$m)) {
      return(div(class = "panel-box",
        style = "text-align:center;padding:70px 20px;color:#888;",
        tags$span("\U0001F33F", style = "font-size:52px;"),
        tags$br(), tags$br(),
        tags$h4("Ingrese los datos y presione Calcular",
                style = "color:#555; margin-bottom:8px;"),
        tags$p("Use el panel izquierdo para ingresar datos manualmente o cargar un archivo Excel.",
               style = "font-size:13px;")
      ))
    }

    m <- rv$m

    pct  <- function(x) if (is.na(x)) "—" else sprintf("%.1f%%", x * 100)
    v4   <- function(x) if (is.na(x)) "—" else sprintf("%.4f", x)
    ci_f <- function(lo, hi) {
      if (is.na(lo) || is.na(hi)) return("—")
      sprintf("[%.1f%% — %.1f%%]", max(0, lo) * 100, min(1, hi) * 100)
    }
    kbadge <- function(k) {
      ik <- interp_kappa(k, rv$escala_kappa)
      tags$span(class = paste("badge-kappa", ik$cls), ik$txt)
    }
    color_tasa <- function(p, umbral = 0.15) {
      if (is.na(p) || p == 0) "color:#2E7D32;"
      else if (p > umbral) "color:#C62828;" else "color:#E65100;"
    }

    # ---- Bloque de repetibilidad ----
    rep_ui <- NULL

    if (rv$modo == "excel" && !is.null(rv$datos)) {
      min_m <- rv$rep_cfg$min_m %||% 4
      grupos <- rv$datos %>%
        group_by(Grupo) %>%
        summarise(N = n(), Ok = sum(Clasificacion %in% c("VP","VN")), .groups = "drop") %>%
        filter(N >= min_m)

      if (nrow(grupos) == 0) {
        rep_ui <- div(class = "panel-box",
          div(class = "sec-title", "\U0001F501 Repetibilidad"),
          div(class = "expl-alert",
            paste("⚠ Ninguna categoría tiene ≥", min_m, "muestras.")))
      } else {
        tot_r <- sum(grupos$N); ok_r <- sum(grupos$Ok); ng <- nrow(grupos)
        k <- ok_r; n <- tot_r; nk <- n - k
        Acc <- if (n <= 1) NA_real_ else (k*(k-1) + nk*(nk-1)) / (n*(n-1))
        acc_col <- if (is.na(Acc)) "color:#888;"
                   else if (Acc >= 0.95) "color:#1B5E20;"
                   else if (Acc >= 0.80) "color:#E65100;" else "color:#C62828;"
        Pe_r <- 1 / ng
        Kr   <- if (abs(1-Pe_r) < 1e-10) 1.0 else (k/n - Pe_r) / (1-Pe_r)

        rep_ui <- div(class = "panel-box",
          div(class = "sec-title", "\U0001F501 Repetibilidad por Categoría"),
          div(class = "expl-alert",
            paste0("\U0001F4CC Se incluyen ", ng, " categoría(s) con ≥ ", min_m,
                   " muestras cada una.")
          ),
          tableOutput("tabla_rep"),
          tags$hr(class = "lab"),
          fluidRow(
            column(6, div(class = "metric-card",
              div(class = "metric-lbl", "Accordance"),
              div(class = "metric-val", style = acc_col,
                  if (is.na(Acc)) "—" else sprintf("%.4f", Acc)),
              div(class = "metric-sub",
                  sprintf("k = %d  |  n−k = %d  |  n = %d", k, nk, n)),
              div(class = "formula-box",
                "Acc = [k(k−1) + (n−k)(n−k−1)] / [n(n−1)]", tags$br(),
                sprintf("= [%d×%d + %d×%d] / [%d×%d]", k, k-1, nk, nk-1, n, n-1), tags$br(),
                sprintf("= [%d + %d] / %d = %.4f",
                        k*(k-1), nk*(nk-1), n*(n-1),
                        if (is.na(Acc)) 0 else Acc)
              ),
              div(class = "expl-box",
                tags$b("Qué mide:"), " Probabilidad de que dos mediciones al azar coincidan.", tags$br(),
                tags$b("Criterio:"), " ≥ 0.95 ✅ | 0.80−0.94 ⚠ | < 0.80 ❌")
            )),
            column(6, div(class = "metric-card",
              div(class = "metric-lbl", "κ Kappa de Cohen — Repetibilidad"),
              div(class = "metric-val", v4(Kr)),
              div(class = "metric-sub", kbadge(Kr)),
              div(class = "formula-box",
                sprintf("Po = %d/%d = %.4f", k, n, k/n), tags$br(),
                sprintf("Pe = 1/%d categorías = %.4f", ng, Pe_r), tags$br(),
                sprintf("κ = (%.4f − %.4f) / (1 − %.4f) = %.4f", k/n, Pe_r, Pe_r, Kr)
              ),
              div(class = "expl-box",
                tags$b("Qué mide:"), " Acuerdo ajustado por azar. Pe asume ",
                "probabilidad uniforme entre ", tags$b(ng), " categorías.", tags$br(),
                tags$b("Escala Landis & Koch (1977).")
              )
            ))
          )
        )
      }
    }

    if (rv$modo == "manual") {
      rt <- rv$rep_cfg$total; rok <- rv$rep_cfg$ok; rncat <- rv$rep_cfg$ncat
      if (!is.null(rt) && !is.null(rok) && !is.na(rt) && !is.na(rok) && rt > 0 && rok <= rt) {
        k <- as.integer(rok); n <- as.integer(rt); nk <- n - k
        Acc <- if (n <= 1) NA_real_ else (k*(k-1) + nk*(nk-1)) / (n*(n-1))
        acc_col <- if (is.na(Acc)) "color:#888;"
                   else if (Acc >= 0.95) "color:#1B5E20;"
                   else if (Acc >= 0.80) "color:#E65100;" else "color:#C62828;"

        req_ncat <- !is.null(rncat) && !is.na(rncat) && rncat > 0
        kappa_card_m <- if (req_ncat) {
          Pe_r <- 1 / rncat
          Kr   <- if (abs(1-Pe_r) < 1e-10) 1.0 else (k/n - Pe_r) / (1-Pe_r)
          div(class = "metric-card",
            div(class = "metric-lbl", "κ Kappa de Cohen — Repetibilidad"),
            div(class = "metric-val", v4(Kr)),
            div(class = "metric-sub", kbadge(Kr)),
            div(class = "formula-box",
              sprintf("Po = %d/%d = %.4f", k, n, k/n), tags$br(),
              sprintf("Pe = 1/%d = %.4f | κ = %.4f", as.integer(rncat), Pe_r, Kr)
            ),
            div(class = "expl-box", tags$b("Escala Landis & Koch (1977)."))
          )
        } else {
          div(class = "expl-alert", "⚠ Ingrese el número de categorías para calcular Kappa.")
        }

        rep_ui <- div(class = "panel-box",
          div(class = "sec-title", "\U0001F501 Repetibilidad"),
          fluidRow(
            column(6, div(class = "metric-card",
              div(class = "metric-lbl", "Accordance"),
              div(class = "metric-val", style = acc_col,
                  if (is.na(Acc)) "—" else sprintf("%.4f", Acc)),
              div(class = "metric-sub",
                  sprintf("k = %d  |  n−k = %d  |  n = %d", k, nk, n)),
              div(class = "formula-box",
                "Acc = [k(k−1) + (n−k)(n−k−1)] / [n(n−1)]", tags$br(),
                sprintf("= [%d×%d + %d×%d] / [%d×%d]", k, k-1, nk, nk-1, n, n-1), tags$br(),
                sprintf("= [%d + %d] / %d = %.4f",
                        k*(k-1), nk*(nk-1), n*(n-1),
                        if (is.na(Acc)) 0 else Acc)
              ),
              div(class = "expl-box",
                tags$b("Criterio:"), " ≥ 0.95 ✅ | 0.80−0.94 ⚠ | < 0.80 ❌")
            )),
            column(6, kappa_card_m)
          )
        )
      }
    }

    tagList(

      # ---- Tabla de contingencia ----
      div(class = "panel-box",
        div(class = "sec-title", "\U0001F9EE Tabla de Contingencia"),
        fluidRow(
          column(3, div(class = "cnt-box cnt-verde",
            div(class = "cnt-num", style = "color:#2E7D32;", m$VP),
            div(class = "cnt-lbl", "✅ Verdaderos Positivos (VP)"))),
          column(3, div(class = "cnt-box cnt-verde",
            div(class = "cnt-num", style = "color:#2E7D32;", m$VN),
            div(class = "cnt-lbl", "✅ Verdaderos Negativos (VN)"))),
          column(3, div(class = "cnt-box cnt-rojo",
            div(class = "cnt-num", style = "color:#C62828;", m$FP),
            div(class = "cnt-lbl", "❌ Falsos Positivos (FP)"))),
          column(3, div(class = "cnt-box cnt-rojo",
            div(class = "cnt-num", style = "color:#C62828;", m$FN),
            div(class = "cnt-lbl", "❌ Falsos Negativos (FN)")))
        ),
        tags$br(),
        tags$p(
          tags$b("Total:"), m$n, "muestras",
          tags$span(style="margin:0 8px;","|"),
          tags$b("Correctas:"), tags$span(style="color:#1B5E20;font-weight:700;", m$VP+m$VN),
          tags$span(style="margin:0 8px;","|"),
          tags$b("Errores:"), tags$span(style="color:#C62828;font-weight:700;", m$FP+m$FN),
          style = "font-size:13px;color:#555;margin:0;"
        )
      ),

      # ---- Parámetros de desempeño ----
      div(class = "panel-box",
        div(class = "sec-title",
          "\U0001F4C8 Parámetros de Desempeño — IC al 95% (Método de Wilson)"
        ),

        # Sensibilidad
        div(class = "metric-card",
          div(class = "metric-lbl", "\U0001F3AF Sensibilidad Analítica"),
          fluidRow(
            column(3,
              div(class = "metric-val", pct(m$Sen$p)),
              div(class = "metric-sub", "IC 95%:"),
              div(class = "metric-sub", tags$b(ci_f(m$Sen$lower, m$Sen$upper)))
            ),
            column(4,
              div(class = "formula-box",
                "SenA = VP / (VP + FN)", tags$br(),
                sprintf("= %d / (%d + %d) = %d / %d", m$VP, m$VP, m$FN, m$VP, m$VP+m$FN)),
              div(class = "formula-box",
                "n~ = VP+FN+z² | p~ = (VP+z²/2)/n~", tags$br(), "IC = p~ ± z√(p~(1−p~)/n~)")
            ),
            column(5,
              div(class = "expl-box",
                "\U0001F9EC ", tags$b("Qué mide:"), " Capacidad para detectar correctamente muestras de las especies objetivo.",
                tags$br(), "\U0001F6A8 ", tags$b("Relevancia:"), " Sensibilidad baja implica riesgo de no detectar organismos regulados.",
                tags$br(), "ℹ z = 1.96 para 95% de confianza.")
            )
          )
        ),

        # Especificidad
        div(class = "metric-card",
          div(class = "metric-lbl", "\U0001F6E1 Especificidad Analítica"),
          fluidRow(
            column(3,
              div(class = "metric-val", pct(m$Esp$p)),
              div(class = "metric-sub", "IC 95%:"),
              div(class = "metric-sub", tags$b(ci_f(m$Esp$lower, m$Esp$upper)))
            ),
            column(4,
              div(class = "formula-box",
                "EspA = VN / (VN + FP)", tags$br(),
                sprintf("= %d / (%d + %d) = %d / %d", m$VN, m$VN, m$FP, m$VN, m$VN+m$FP))
            ),
            column(5,
              div(class = "expl-box",
                "\U0001F9EC ", tags$b("Qué mide:"), " Capacidad para identificar muestras que NO pertenecen a las especies objetivo.",
                tags$br(), "\U0001F6A8 ", tags$b("Relevancia:"), " Especificidad baja genera falsos positivos: cuarentenas innecesarias.")
            )
          )
        ),

        # Exactitud
        div(class = "metric-card",
          div(class = "metric-lbl", "✔ Exactitud (Veracidad)"),
          fluidRow(
            column(3,
              div(class = "metric-val", pct(m$Ex$p)),
              div(class = "metric-sub", "IC 95%:"),
              div(class = "metric-sub", tags$b(ci_f(m$Ex$lower, m$Ex$upper)))
            ),
            column(4,
              div(class = "formula-box",
                "Ex = (VP+VN) / (VP+VN+FP+FN)", tags$br(),
                sprintf("= (%d+%d) / %d = %d / %d", m$VP, m$VN, m$n, m$VP+m$VN, m$n))
            ),
            column(5,
              div(class = "expl-box",
                "\U0001F9EC ", tags$b("Qué mide:"), " Proporción global de clasificaciones correctas.",
                tags$br(), "⚠ ", tags$b("Limitación:"), " No ajusta por azar; complementar con Kappa.")
            )
          )
        ),

        # TFN
        div(class = if (!is.na(m$TFN$p) && m$TFN$p > 0.15) "metric-card error" else "metric-card",
          div(class = "metric-lbl", "⚠ Tasa de Falsos Negativos (TFN)"),
          fluidRow(
            column(3,
              div(class = "metric-val", style = color_tasa(m$TFN$p), pct(m$TFN$p)),
              div(class = "metric-sub", "IC 95%:"),
              div(class = "metric-sub", tags$b(ci_f(m$TFN$lower, m$TFN$upper)))
            ),
            column(4,
              div(class = "formula-box",
                "TFN = FN / (FN + VP)", tags$br(),
                sprintf("= %d / (%d + %d) = %d / %d", m$FN, m$FN, m$VP, m$FN, m$FN+m$VP))
            ),
            column(5,
              div(class = "expl-box",
                "\U0001F9EC ", tags$b("Qué mide:"), " Muestras objetivo clasificadas erróneamente como negativas.",
                tags$br(), "\U0001F6A8 ", tags$b("Crítico:"), " FN implica riesgo de diseminación de plagas cuarentenarias.",
                tags$br(), "TFN = 1 − Sensibilidad.")
            )
          )
        ),

        # TFP
        div(class = if (!is.na(m$TFP$p) && m$TFP$p > 0.10) "metric-card error" else "metric-card",
          div(class = "metric-lbl", "⚠ Tasa de Falsos Positivos (TFP)"),
          fluidRow(
            column(3,
              div(class = "metric-val", style = color_tasa(m$TFP$p, 0.10), pct(m$TFP$p)),
              div(class = "metric-sub", "IC 95%:"),
              div(class = "metric-sub", tags$b(ci_f(m$TFP$lower, m$TFP$upper)))
            ),
            column(4,
              div(class = "formula-box",
                "TFP = FP / (FP + VN)", tags$br(),
                sprintf("= %d / (%d + %d) = %d / %d", m$FP, m$FP, m$VN, m$FP, m$FP+m$VN))
            ),
            column(5,
              div(class = "expl-box",
                "\U0001F9EC ", tags$b("Qué mide:"), " Muestras negativas clasificadas erróneamente como positivas.",
                tags$br(), "\U0001F6A8 ", tags$b("Consecuencias:"), " Cuarentenas innecesarias y pérdidas económicas.",
                tags$br(), "TFP = 1 − Especificidad.")
            )
          )
        ),

        # Kappa de Cohen
        div(class = "metric-card",
          div(class = "metric-lbl", "κ Coeficiente Kappa de Cohen"),
          fluidRow(
            column(3,
              div(class = "metric-val", v4(m$Kappa)),
              div(class = "metric-sub", kbadge(m$Kappa))
            ),
            column(4,
              div(class = "formula-box",
                sprintf("Po = (VP+VN)/n = %.4f", m$Po), tags$br(),
                "Pe = [(VP+FP)(VP+FN)+(VN+FN)(FP+VN)]/n²", tags$br(),
                sprintf("Pe = %.4f", m$Pe), tags$br(),
                "κ = (Po − Pe) / (1 − Pe)")
            ),
            column(5,
              div(class = "expl-box",
                "\U0001F9EC ", tags$b("Qué mide:"), " Acuerdo real entre resultados, descontando el azar. Más robusto que la Exactitud.",
                tags$br(), tags$br(),
                tags$b(if (is.null(rv$escala_kappa)) "\U0001F4D6 Escala Landis & Koch (1977):" else "\U0001F4D6 Escala personalizada:"), tags$br(),
                local({
                  # Construir tabla dinamicamente segun la escala activa
                  esc <- rv$escala_kappa
                  col_perf <- c(
                    Satisfactorio   = "color:#1B5E20;font-weight:600;",
                    Cuestionable    = "color:#F9A825;font-weight:600;",
                    Insatisfactorio = "color:#C62828;font-weight:600;"
                  )
                  bg_perf <- c(
                    Satisfactorio   = "background:#E8F5E9;",
                    Cuestionable    = "background:#FFFDE7;",
                    Insatisfactorio = "background:#FFEBEE;"
                  )
                  if (is.null(esc)) {
                    # Filas Landis & Koch predeterminadas
                    bandas_tbl <- list(
                      list(rango = "< 0.00",      lbl = "Pobre",        perf = "Insatisfactorio"),
                      list(rango = "0.00 – 0.20", lbl = "Leve",        perf = "Insatisfactorio"),
                      list(rango = "0.21 – 0.40", lbl = "Aceptable",   perf = "Insatisfactorio"),
                      list(rango = "0.41 – 0.60", lbl = "Moderada",    perf = "Cuestionable"),
                      list(rango = "0.61 – 0.80", lbl = "Considerable",perf = "Satisfactorio"),
                      list(rango = "0.81 – 1.00", lbl = "Casi Perfecta",perf = "Satisfactorio")
                    )
                  } else {
                    # Construir filas desde la escala personalizada
                    bs <- esc$bandas
                    bandas_tbl <- lapply(seq_along(bs), function(i) {
                      b <- bs[[i]]
                      rango <- if (i == 1) "< 0.00"
                               else if (i == length(bs)) sprintf("%.2f – 1.00", bs[[i-1]]$upper)
                               else sprintf("%.2f – %.2f", bs[[i-1]]$upper, b$upper)
                      list(rango = rango, lbl = b$label, perf = b$perf)
                    })
                  }
                  filas <- lapply(bandas_tbl, function(b) {
                    tags$tr(style = bg_perf[b$perf],
                      tags$td(style = "padding:2px 6px;", b$rango),
                      tags$td(style = "padding:2px 6px;", b$lbl),
                      tags$td(style = paste0("padding:2px 6px;", col_perf[b$perf]), b$perf)
                    )
                  })
                  tags$table(
                    style = "width:100%;border-collapse:collapse;font-size:11px;margin-top:4px;",
                    tags$thead(tags$tr(
                      tags$th(style="background:#2E7D32;color:white;padding:3px 6px;text-align:left;","Kappa"),
                      tags$th(style="background:#2E7D32;color:white;padding:3px 6px;text-align:left;","Concordancia"),
                      tags$th(style="background:#2E7D32;color:white;padding:3px 6px;text-align:left;","Desempeño")
                    )),
                    tags$tbody(filas)
                  )
                })
              )
            )
          )
        ),

        # Tabla resumen
        tags$hr(class = "lab"),
        tags$p(tags$b("Resumen de parámetros:"), style = "font-size:13px;color:#333;margin-bottom:8px;"),
        tags$table(class = "tabla-resumen",
          tags$thead(tags$tr(
            tags$th("Parámetro"), tags$th("Valor"), tags$th("IC 95%"), tags$th("Interpretación")
          )),
          tags$tbody(
            tags$tr(tags$td("Sensibilidad Analítica"),
              tags$td(tags$b(pct(m$Sen$p))),
              tags$td(ci_f(m$Sen$lower, m$Sen$upper)),
              tags$td(sprintf("%.0f%% de muestras positivas detectadas", m$Sen$p*100))),
            tags$tr(tags$td("Especificidad Analítica"),
              tags$td(tags$b(pct(m$Esp$p))),
              tags$td(ci_f(m$Esp$lower, m$Esp$upper)),
              tags$td(sprintf("%.0f%% de muestras negativas identificadas", m$Esp$p*100))),
            tags$tr(tags$td("Exactitud"),
              tags$td(tags$b(pct(m$Ex$p))),
              tags$td(ci_f(m$Ex$lower, m$Ex$upper)),
              tags$td(sprintf("%.0f%% de clasificaciones correctas", m$Ex$p*100))),
            tags$tr(tags$td("Tasa de Falsos Negativos"),
              tags$td(tags$b(pct(m$TFN$p))),
              tags$td(ci_f(m$TFN$lower, m$TFN$upper)),
              tags$td(sprintf("%.0f%% de errores en muestras positivas", m$TFN$p*100))),
            tags$tr(tags$td("Tasa de Falsos Positivos"),
              tags$td(tags$b(pct(m$TFP$p))),
              tags$td(ci_f(m$TFP$lower, m$TFP$upper)),
              tags$td(sprintf("%.0f%% de errores en muestras negativas", m$TFP$p*100))),
            tags$tr(tags$td("Kappa de Cohen"),
              tags$td(tags$b(v4(m$Kappa))),
              tags$td("—"),
              tags$td(interp_kappa(m$Kappa, rv$escala_kappa)$txt))
          )
        ),
        tags$p(style="font-size:10.5px;color:#888;margin-top:8px;font-style:italic;",
          "Nota técnica: IC calculados con el método de Wilson. ",
          if (is.null(rv$escala_kappa))
            "κ interpretado según Landis & Koch (1977)."
          else
            "κ interpretado con escala personalizada."
        )
      ),

      # Repetibilidad
      rep_ui,

      # Datos crudos (solo modo Excel)
      if (rv$modo == "excel" && !is.null(rv$datos)) {
        div(class = "panel-box",
          div(class = "sec-title", "\U0001F4C4 Datos del Panel de Validación"),
          tags$p(
            sprintf("Total: %d muestras — VP: %d | VN: %d | FP: %d | FN: %d",
                    nrow(rv$datos), m$VP, m$VN, m$FP, m$FN),
            style = "font-size:12px;color:#666;"
          ),
          DT::DTOutput("tabla_raw")
        )
      }
    )
  })
}

# ============================================================
#  LANZAR LA APP
# ============================================================
shinyApp(ui = ui, server = server)
