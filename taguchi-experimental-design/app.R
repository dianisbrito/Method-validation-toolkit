library(shiny)
library(shinydashboard)
library(DT)
library(corrplot)
library(ggplot2)
library(dplyr)
library(readxl)
library(gridExtra)

# Función para obtener el arreglo ortogonal apropiado
obtener_diseno_taguchi <- function(n_factores, niveles) {
  
  # Arreglos ortogonales de Taguchi más comunes
  # L4: 3 factores, 2 niveles cada uno
  L4 <- matrix(c(
    1, 1, 1,
    1, 2, 2,
    2, 1, 2,
    2, 2, 1
  ), ncol = 3, byrow = TRUE)
  
  # L8: 7 factores, 2 niveles cada uno
  L8 <- matrix(c(
    1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 2, 2, 2, 2,
    1, 2, 2, 1, 1, 2, 2,
    1, 2, 2, 2, 2, 1, 1,
    2, 1, 2, 1, 2, 1, 2,
    2, 1, 2, 2, 1, 2, 1,
    2, 2, 1, 1, 2, 2, 1,
    2, 2, 1, 2, 1, 1, 2
  ), ncol = 7, byrow = TRUE)
  
  # L9: 4 factores, 3 niveles cada uno
  L9 <- matrix(c(
    1, 1, 1, 1,
    1, 2, 2, 2,
    1, 3, 3, 3,
    2, 1, 2, 3,
    2, 2, 3, 1,
    2, 3, 1, 2,
    3, 1, 3, 2,
    3, 2, 1, 3,
    3, 3, 2, 1
  ), ncol = 4, byrow = TRUE)
  
  # L12: hasta 11 factores, 2 niveles
  L12 <- matrix(c(
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2,
    1, 1, 2, 2, 2, 1, 1, 1, 2, 2, 2,
    1, 2, 1, 2, 2, 1, 2, 2, 1, 1, 2,
    1, 2, 2, 1, 2, 2, 1, 2, 1, 2, 1,
    1, 2, 2, 2, 1, 2, 2, 1, 2, 1, 1,
    2, 1, 2, 2, 1, 1, 2, 2, 1, 2, 1,
    2, 1, 2, 1, 2, 2, 2, 1, 1, 1, 2,
    2, 1, 1, 2, 2, 2, 1, 2, 2, 1, 1,
    2, 2, 2, 1, 1, 1, 1, 2, 2, 1, 2,
    2, 2, 1, 2, 1, 2, 1, 1, 1, 2, 2,
    2, 2, 1, 1, 2, 1, 2, 1, 2, 2, 1
  ), ncol = 11, byrow = TRUE)
  
  # L16: 15 factores, 2 niveles cada uno
  L16 <- matrix(c(
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2,
    1, 1, 1, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 2,
    1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1,
    1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2,
    1, 2, 2, 1, 1, 2, 2, 2, 2, 1, 1, 2, 2, 1, 1,
    1, 2, 2, 2, 2, 1, 1, 1, 1, 2, 2, 2, 2, 1, 1,
    1, 2, 2, 2, 2, 1, 1, 2, 2, 1, 1, 1, 1, 2, 2,
    2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2, 1, 2,
    2, 1, 2, 1, 2, 1, 2, 2, 1, 2, 1, 2, 1, 2, 1,
    2, 1, 2, 2, 1, 2, 1, 1, 2, 1, 2, 2, 1, 2, 1,
    2, 1, 2, 2, 1, 2, 1, 2, 1, 2, 1, 1, 2, 1, 2,
    2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1,
    2, 2, 1, 1, 2, 2, 1, 2, 1, 1, 2, 2, 1, 1, 2,
    2, 2, 1, 2, 1, 1, 2, 1, 2, 2, 1, 2, 1, 1, 2,
    2, 2, 1, 2, 1, 1, 2, 2, 1, 1, 2, 1, 2, 2, 1
  ), ncol = 15, byrow = TRUE)
  
  # L16 para 4 niveles: 5 factores con 4 niveles cada uno
  L16_4niveles <- matrix(c(
    1, 1, 1, 1, 1,
    1, 2, 2, 2, 2,
    1, 3, 3, 3, 3,
    1, 4, 4, 4, 4,
    2, 1, 2, 3, 4,
    2, 2, 1, 4, 3,
    2, 3, 4, 1, 2,
    2, 4, 3, 2, 1,
    3, 1, 3, 4, 2,
    3, 2, 4, 3, 1,
    3, 3, 1, 2, 4,
    3, 4, 2, 1, 3,
    4, 1, 4, 2, 3,
    4, 2, 3, 1, 4,
    4, 3, 2, 4, 1,
    4, 4, 1, 3, 2
  ), ncol = 5, byrow = TRUE)
  
  # L18: 1 factor con 2 niveles + 7 factores con 3 niveles (DISEÑO MIXTO)
  L18 <- matrix(c(
    1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 2, 2, 2, 2, 2, 2,
    1, 1, 3, 3, 3, 3, 3, 3,
    1, 2, 1, 1, 2, 2, 3, 3,
    1, 2, 2, 2, 3, 3, 1, 1,
    1, 2, 3, 3, 1, 1, 2, 2,
    1, 3, 1, 2, 1, 3, 2, 3,
    1, 3, 2, 3, 2, 1, 3, 1,
    1, 3, 3, 1, 3, 2, 1, 2,
    2, 1, 1, 3, 3, 2, 2, 1,
    2, 1, 2, 1, 1, 3, 3, 2,
    2, 1, 3, 2, 2, 1, 1, 3,
    2, 2, 1, 2, 3, 1, 3, 2,
    2, 2, 2, 3, 1, 2, 1, 3,
    2, 2, 3, 1, 2, 3, 2, 1,
    2, 3, 1, 3, 2, 3, 1, 2,
    2, 3, 2, 1, 3, 1, 2, 3,
    2, 3, 3, 2, 1, 2, 3, 1
  ), ncol = 8, byrow = TRUE)
  
  # L27: 13 factores, 3 niveles cada uno
  L27 <- matrix(c(
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2,
    1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 3, 3, 3,
    1, 2, 2, 2, 1, 1, 1, 2, 2, 2, 3, 3, 3,
    1, 2, 2, 2, 2, 2, 2, 3, 3, 3, 1, 1, 1,
    1, 2, 2, 2, 3, 3, 3, 1, 1, 1, 2, 2, 2,
    1, 3, 3, 3, 1, 1, 1, 3, 3, 3, 2, 2, 2,
    1, 3, 3, 3, 2, 2, 2, 1, 1, 1, 3, 3, 3,
    1, 3, 3, 3, 3, 3, 3, 2, 2, 2, 1, 1, 1,
    2, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3,
    2, 1, 2, 3, 2, 3, 1, 2, 3, 1, 2, 3, 1,
    2, 1, 2, 3, 3, 1, 2, 3, 1, 2, 3, 1, 2,
    2, 2, 3, 1, 1, 2, 3, 2, 3, 1, 3, 1, 2,
    2, 2, 3, 1, 2, 3, 1, 3, 1, 2, 1, 2, 3,
    2, 2, 3, 1, 3, 1, 2, 1, 2, 3, 2, 3, 1,
    2, 3, 1, 2, 1, 2, 3, 3, 1, 2, 2, 3, 1,
    2, 3, 1, 2, 2, 3, 1, 1, 2, 3, 3, 1, 2,
    2, 3, 1, 2, 3, 1, 2, 2, 3, 1, 1, 2, 3,
    3, 1, 3, 2, 1, 3, 2, 1, 3, 2, 1, 3, 2,
    3, 1, 3, 2, 2, 1, 3, 2, 1, 3, 2, 1, 3,
    3, 1, 3, 2, 3, 2, 1, 3, 2, 1, 3, 2, 1,
    3, 2, 1, 3, 1, 3, 2, 2, 1, 3, 3, 2, 1,
    3, 2, 1, 3, 2, 1, 3, 3, 2, 1, 1, 3, 2,
    3, 2, 1, 3, 3, 2, 1, 1, 3, 2, 2, 1, 3,
    3, 3, 2, 1, 1, 3, 2, 3, 2, 1, 2, 1, 3,
    3, 3, 2, 1, 2, 1, 3, 1, 3, 2, 3, 2, 1,
    3, 3, 2, 1, 3, 2, 1, 2, 1, 3, 1, 3, 2
  ), ncol = 13, byrow = TRUE)
  
  # L32: 31 factores, 2 niveles cada uno (versión reducida a 10 factores)
  L32_2niveles <- matrix(c(
    1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 1, 1, 2, 2, 2, 2, 2,
    1, 1, 1, 2, 2, 1, 1, 2, 2, 2,
    1, 1, 1, 2, 2, 2, 2, 1, 1, 1,
    1, 1, 2, 1, 2, 1, 2, 1, 2, 2,
    1, 1, 2, 1, 2, 2, 1, 2, 1, 1,
    1, 1, 2, 2, 1, 1, 2, 2, 1, 1,
    1, 1, 2, 2, 1, 2, 1, 1, 2, 2,
    1, 2, 1, 1, 2, 1, 2, 2, 1, 2,
    1, 2, 1, 1, 2, 2, 1, 1, 2, 1,
    1, 2, 1, 2, 1, 1, 2, 1, 2, 1,
    1, 2, 1, 2, 1, 2, 1, 2, 1, 2,
    1, 2, 2, 1, 1, 1, 1, 2, 2, 1,
    1, 2, 2, 1, 1, 2, 2, 1, 1, 2,
    1, 2, 2, 2, 2, 1, 1, 1, 1, 2,
    1, 2, 2, 2, 2, 2, 2, 2, 2, 1,
    2, 1, 1, 1, 2, 1, 1, 2, 2, 1,
    2, 1, 1, 1, 2, 2, 2, 1, 1, 2,
    2, 1, 1, 2, 1, 1, 1, 1, 1, 2,
    2, 1, 1, 2, 1, 2, 2, 2, 2, 1,
    2, 1, 2, 1, 1, 1, 2, 2, 1, 1,
    2, 1, 2, 1, 1, 2, 1, 1, 2, 2,
    2, 1, 2, 2, 2, 1, 2, 1, 2, 2,
    2, 1, 2, 2, 2, 2, 1, 2, 1, 1,
    2, 2, 1, 1, 1, 1, 2, 1, 2, 1,
    2, 2, 1, 1, 1, 2, 1, 2, 1, 2,
    2, 2, 1, 2, 2, 1, 2, 2, 1, 2,
    2, 2, 1, 2, 2, 2, 1, 1, 2, 1,
    2, 2, 2, 1, 2, 1, 1, 1, 2, 2,
    2, 2, 2, 1, 2, 2, 2, 2, 1, 1,
    2, 2, 2, 2, 1, 1, 1, 2, 1, 1,
    2, 2, 2, 2, 1, 2, 2, 1, 2, 2
  ), ncol = 10, byrow = TRUE)
  
  # L36: 11 factores de 2 niveles + 12 factores de 3 niveles (DISEÑO MIXTO)
  # Versión simplificada: 3 de 2 niveles + 4 de 3 niveles
  L36 <- matrix(c(
    1, 1, 1, 1, 1, 1, 1,
    1, 1, 1, 2, 2, 2, 2,
    1, 1, 1, 3, 3, 3, 3,
    1, 2, 2, 1, 1, 2, 2,
    1, 2, 2, 2, 2, 3, 3,
    1, 2, 2, 3, 3, 1, 1,
    1, 3, 3, 1, 2, 1, 3,
    1, 3, 3, 2, 3, 2, 1,
    1, 3, 3, 3, 1, 3, 2,
    2, 1, 2, 1, 3, 2, 3,
    2, 1, 2, 2, 1, 3, 1,
    2, 1, 2, 3, 2, 1, 2,
    2, 2, 3, 1, 2, 3, 1,
    2, 2, 3, 2, 3, 1, 2,
    2, 2, 3, 3, 1, 2, 3,
    2, 3, 1, 1, 3, 3, 2,
    2, 3, 1, 2, 1, 1, 3,
    2, 3, 1, 3, 2, 2, 1,
    1, 1, 3, 1, 2, 2, 3,
    1, 1, 3, 2, 3, 3, 1,
    1, 1, 3, 3, 1, 1, 2,
    1, 2, 1, 1, 2, 3, 1,
    1, 2, 1, 2, 3, 1, 2,
    1, 2, 1, 3, 1, 2, 3,
    1, 3, 2, 1, 3, 1, 2,
    1, 3, 2, 2, 1, 2, 3,
    1, 3, 2, 3, 2, 3, 1,
    2, 1, 1, 1, 1, 3, 2,
    2, 1, 1, 2, 2, 1, 3,
    2, 1, 1, 3, 3, 2, 1,
    2, 2, 2, 1, 3, 1, 3,
    2, 2, 2, 2, 1, 2, 1,
    2, 2, 2, 3, 2, 3, 2,
    2, 3, 3, 1, 1, 2, 1,
    2, 3, 3, 2, 2, 3, 2,
    2, 3, 3, 3, 3, 1, 3
  ), ncol = 7, byrow = TRUE)
  
  # Seleccionar el diseño apropiado
  todos_dos_niveles <- all(niveles == 2)
  todos_tres_niveles <- all(niveles == 3)
  todos_cuatro_niveles <- all(niveles == 4)
  
  # Detectar diseños mixtos
  tiene_dos <- any(niveles == 2)
  tiene_tres <- any(niveles == 3)
  tiene_cuatro <- any(niveles == 4)
  
  # DISEÑOS UNIFORMES (todos los factores con mismo número de niveles)
  if (todos_dos_niveles) {
    if (n_factores <= 3) {
      diseno <- L4[, 1:n_factores, drop = FALSE]
    } else if (n_factores <= 7) {
      diseno <- L8[, 1:n_factores, drop = FALSE]
    } else if (n_factores <= 10) {
      diseno <- L32_2niveles[, 1:n_factores, drop = FALSE]
    } else if (n_factores <= 11) {
      diseno <- L12[, 1:n_factores, drop = FALSE]
    } else if (n_factores <= 15) {
      diseno <- L16[, 1:n_factores, drop = FALSE]
    } else {
      return(NULL)
    }
  } else if (todos_tres_niveles) {
    if (n_factores <= 4) {
      diseno <- L9[, 1:n_factores, drop = FALSE]
    } else if (n_factores <= 13) {
      diseno <- L27[, 1:n_factores, drop = FALSE]
    } else {
      return(NULL)
    }
  } else if (todos_cuatro_niveles) {
    if (n_factores <= 5) {
      diseno <- L16_4niveles[, 1:n_factores, drop = FALSE]
    } else {
      return(NULL)
    }
  
  # DISEÑOS MIXTOS
  } else if (tiene_dos && tiene_tres && !tiene_cuatro) {
    # Mezcla de 2 y 3 niveles
    n_niveles_2 <- sum(niveles == 2)
    n_niveles_3 <- sum(niveles == 3)
    
    # L18: 1 factor de 2 niveles + hasta 7 factores de 3 niveles
    if (n_niveles_2 == 1 && n_niveles_3 <= 7 && n_factores <= 8) {
      diseno <- L18[, 1:n_factores, drop = FALSE]
      # Reordenar columnas para que el factor de 2 niveles esté primero
      idx_2 <- which(niveles == 2)
      idx_3 <- which(niveles == 3)
      orden <- c(idx_2, idx_3)
      diseno <- diseno[, orden, drop = FALSE]
      
    # L36: hasta 3 de 2 niveles + hasta 4 de 3 niveles (versión simplificada)
    } else if (n_niveles_2 <= 3 && n_niveles_3 <= 4 && n_factores <= 7) {
      diseno <- L36[, 1:n_factores, drop = FALSE]
      # Ajustar niveles según configuración
      idx_2 <- which(niveles == 2)
      idx_3 <- which(niveles == 3)
      
      # Para factores de 2 niveles, convertir 3→2
      for (col in idx_2) {
        diseno[diseno[, col] == 3, col] <- 2
      }
      
    } else {
      return(NULL)
    }
    
  } else {
    # Otros diseños mixtos no implementados
    return(NULL)
  }
  
  return(diseno)
}

# UI
ui <- dashboardPage(
  skin = "green",
  
  dashboardHeader(
    title = "Diseño de Taguchi",
    titleWidth = 250,
    tags$li(class = "dropdown",
            tags$style(HTML("
              /* ESTILOS GENERALES */
              .main-header .logo {
                font-size: 22px;
                background-color: #00703C !important;
              }
              .main-header .navbar {
                background-color: #00944C !important;
              }
              
              /* SIDEBAR - PESTAÑAS EN VERDE */
              .skin-green .sidebar-menu > li.active > a,
              .skin-green .sidebar-menu > li:hover > a {
                background-color: #00944C !important;
                border-left-color: #6BAA3E !important;
                color: white !important;
              }
              
              .skin-green .sidebar-menu > li > .treeview-menu {
                background-color: #f4f9f4 !important;
              }
              
              .skin-green .sidebar-menu .treeview-menu > li.active > a,
              .skin-green .sidebar-menu .treeview-menu > li:hover > a {
                background-color: #6BAA3E !important;
                color: white !important;
              }
              
              .skin-green .main-sidebar {
                background-color: #00703C !important;
              }
              
              .skin-green .sidebar-menu > li > a {
                color: #E8F5E9 !important;
              }
              
              /* INFORMACIÓN DE USUARIO - MÁS PROMINENTE */
              .user-info {
                padding: 20px;
                background: linear-gradient(135deg, #00944C 0%, #00703C 100%);
                color: white;
                font-size: 14px;
                border-radius: 8px;
                margin: 10px;
                box-shadow: 0 4px 6px rgba(0, 0, 0, 0.2);
                border: 2px solid #6BAA3E;
              }
              
              .user-info strong {
                font-size: 18px;
                display: block;
                margin-bottom: 8px;
                color: #FFFFFF;
                text-shadow: 1px 1px 2px rgba(0, 0, 0, 0.3);
              }
              
              .user-info .user-title {
                font-size: 13px;
                color: #E8F5E9;
                margin: 3px 0;
              }
              
              .user-info .user-org {
                font-size: 12px;
                color: #C8E6C9;
                margin-top: 8px;
                padding-top: 8px;
                border-top: 1px solid rgba(255, 255, 255, 0.3);
              }
              
              /* OTROS ESTILOS */
              .skin-green .main-header .navbar .sidebar-toggle:hover {
                background-color: #00703C !important;
              }
              .content-wrapper {
                background-color: #f4f9f4 !important;
              }
              .box.box-solid.box-primary > .box-header {
                background-color: #00944C !important;
              }
              .box.box-solid.box-success > .box-header {
                background-color: #00703C !important;
              }
              .box.box-solid.box-warning > .box-header {
                background-color: #6BAA3E !important;
              }
              .box.box-solid.box-info > .box-header {
                background-color: #4CAF50 !important;
              }
              .btn-success {
                background-color: #00944C !important;
                border-color: #00703C !important;
              }
              .btn-success:hover {
                background-color: #00703C !important;
              }
            ")),
            tags$div(class = "user-info",
                     tags$strong("Diana Marcela Brito Hoyos"),
                     tags$div(class = "user-title", "Data Analyst"),
                     tags$div(class = "user-org", "Ejemplo demostrativo")
            )
    )
  ),
  
  dashboardSidebar(
    width = 250,
    sidebarMenu(
      id = "tabs",  # Agregar ID para mantener control
      menuItem("Configuración", tabName = "config", icon = icon("cog")),
      menuItem("Diseño Experimental", tabName = "diseno", icon = icon("table")),
      menuItem("Prueba de Ortogonalidad", tabName = "ortogonalidad", icon = icon("project-diagram")),
      menuItem("Análisis de Resultados", icon = icon("chart-line"),
               menuSubItem("Carga de Datos", tabName = "carga_datos", icon = icon("upload")),
               menuSubItem("Análisis S/N", tabName = "analisis_sn", icon = icon("calculator")),
               menuSubItem("Gráficos de Efectos", tabName = "graficos", icon = icon("chart-area")),
               menuSubItem("ANOVA", tabName = "anova", icon = icon("table")),
               menuSubItem("Conclusiones", tabName = "conclusiones", icon = icon("lightbulb"))
      ),
      menuItem("Información", tabName = "info", icon = icon("info-circle"))
    )
  ),
  
  dashboardBody(
    tabItems(
      # Pestaña de configuración
      tabItem(tabName = "config",
              fluidRow(
                box(
                  title = "Parámetros del Diseño", 
                  status = "primary", 
                  solidHeader = TRUE,
                  width = 12,
                  
                  sliderInput("n_factores", 
                              "Número de factores:", 
                              min = 2, max = 15, value = 3),
                  
                  hr(),
                  
                  uiOutput("configuracion_factores"),
                  
                  hr(),
                  
                  actionButton("generar", 
                               "Generar Diseño de Taguchi", 
                               icon = icon("play"),
                               class = "btn-success btn-lg")
                )
              )
      ),
      
      # Pestaña de diseño experimental
      tabItem(tabName = "diseno",
              fluidRow(
                box(
                  title = "Matriz de Diseño Experimental",
                  status = "success",
                  solidHeader = TRUE,
                  width = 12,
                  
                  uiOutput("info_diseno"),
                  
                  hr(),
                  
                  h4("Comparación con Diseño Factorial Completo:"),
                  uiOutput("comparacion_factorial"),
                  
                  hr(),
                  
                  DTOutput("tabla_diseno"),
                  
                  br(),
                  
                  downloadButton("descargar_diseno", "Descargar Diseño (.csv)")
                )
              )
      ),
      
      # Pestaña de prueba de ortogonalidad - MEJORADA
      tabItem(tabName = "ortogonalidad",
              fluidRow(
                box(
                  title = "¿Qué es la Ortogonalidad en Diseños de Taguchi?",
                  status = "info",
                  solidHeader = TRUE,
                  width = 12,
                  collapsible = TRUE,
                  
                  h4("Concepto de Ortogonalidad"),
                  p("Un diseño es ortogonal cuando los factores son independientes entre sí. 
                    Esto significa que el efecto de un factor puede ser estimado sin ser 
                    confundido por los efectos de otros factores."),
                  
                  h4("¿Cómo se construye una matriz ortogonal?"),
                  p("Una matriz ortogonal de Taguchi se construye siguiendo estos principios:"),
                  
                  tags$div(
                    style = "background-color: #E8F5E9; padding: 15px; border-left: 4px solid #00944C; margin: 15px 0;",
                    tags$ol(
                      tags$li(strong("Balance:"), " Cada nivel de cada factor aparece el mismo número de veces"),
                      tags$li(strong("Combinaciones balanceadas:"), " Cada par de niveles de dos factores diferentes aparece el mismo número de veces"),
                      tags$li(strong("Independencia estadística:"), " Las columnas de la matriz son ortogonales entre sí (correlación ≈ 0)")
                    )
                  ),
                  
                  h4("Ejemplo Visual:"),
                  p("En un diseño L4 con 3 factores (A, B, C) y 2 niveles cada uno:"),
                  tags$pre(
                    "Exp  A  B  C\n",
                    " 1   1  1  1\n",
                    " 2   1  2  2\n",
                    " 3   2  1  2\n",
                    " 4   2  2  1"
                  ),
                  tags$ul(
                    tags$li("Factor A: nivel 1 aparece 2 veces, nivel 2 aparece 2 veces ✓"),
                    tags$li("Combinación A=1,B=1: aparece 1 vez; A=1,B=2: aparece 1 vez ✓"),
                    tags$li("Correlación entre A y B ≈ 0 ✓")
                  )
                )
              ),
              
              fluidRow(
                box(
                  title = "Prueba de Balance de Combinaciones",
                  status = "warning",
                  solidHeader = TRUE,
                  width = 12,
                  
                  h4("Verificación de Balance"),
                  p("Esta prueba verifica que cada nivel de cada factor aparece el mismo número de veces,
                    y que las combinaciones de niveles entre pares de factores están balanceadas."),
                  
                  uiOutput("resultado_balance"),
                  
                  hr(),
                  
                  h4("Frecuencias de Niveles por Factor:"),
                  plotOutput("plot_frecuencias", height = "300px"),
                  
                  hr(),
                  
                  h4("Tabla de Balance de Combinaciones:"),
                  p("Muestra cuántas veces aparece cada combinación de niveles entre pares de factores.
                    En un diseño perfectamente balanceado, todas las frecuencias deberían ser iguales."),
                  DTOutput("tabla_balance_combinaciones")
                )
              ),
              
              fluidRow(
                box(
                  title = "Matriz de Correlación entre Factores",
                  status = "success",
                  solidHeader = TRUE,
                  width = 12,
                  
                  h4("Interpretación de la Matriz de Correlación:"),
                  tags$ul(
                    tags$li("Correlaciones de ", strong("1.0"), " en la diagonal: cada variable consigo misma"),
                    tags$li("Correlaciones ", strong("cercanas a 0"), " fuera de la diagonal: factores independientes"),
                    tags$li("Valores altos (> 0.3): puede indicar confusión entre factores")
                  ),
                  
                  uiOutput("resultado_ortogonalidad"),
                  
                  plotOutput("corrplot_grafico", height = "500px"),
                  
                  br(),
                  
                  downloadButton("descargar_correlacion", "Descargar Matriz de Correlación (.csv)")
                )
              )
      ),
      
      # Pestaña de carga de datos
      tabItem(tabName = "carga_datos",
              fluidRow(
                box(
                  title = "Cargar Resultados Experimentales",
                  status = "primary",
                  solidHeader = TRUE,
                  width = 12,
                  
                  h4("Instrucciones:"),
                  p("Cargue un archivo CSV o Excel con los resultados de sus experimentos. 
                    El archivo debe contener:"),
                  tags$ul(
                    tags$li("Columnas para cada factor (con los mismos nombres que en el diseño)"),
                    tags$li("Columna(s) con las mediciones (respuesta)"),
                    tags$li("Si tiene réplicas, incluya todas las mediciones")
                  ),
                  
                  hr(),
                  
                  div(
                    style = "background-color: #E8F5E9; border: 1px solid #A5D6A7; border-radius: 6px; padding: 15px; margin-bottom: 15px;",
                    h4(icon("flask"), " Datos de Ejemplo – qPCR (L9, 3 factores × 3 niveles)"),
                    p("Experimento de optimización de qPCR con los siguientes factores:"),
                    tags$ul(
                      tags$li(strong("Temperatura de anillamiento:"), " 55°C, 58°C, 61°C"),
                      tags$li(strong("Concentración de MgCl₂:"), " 1.5 mM, 2.0 mM, 2.5 mM"),
                      tags$li(strong("Concentración de Primers:"), " 0.2 µM, 0.4 µM, 0.6 µM")
                    ),
                    p("Variable respuesta: Eficiencia PCR (%), con 3 réplicas por combinación."),
                    actionButton("cargar_ejemplo",
                                "📥 Cargar Datos de Ejemplo",
                                class = "btn-warning btn-lg",
                                style = "color: #fff; background-color: #6BAA3E; border-color: #00703C;")
                  ),
                  
                  hr(),
                  
                  fileInput("archivo_datos",
                           "Seleccione el archivo:",
                           accept = c(".csv", ".xlsx", ".xls")),
                  
                  checkboxInput("tiene_encabezado",
                               "El archivo tiene encabezados",
                               value = TRUE),
                  
                  actionButton("cargar_datos",
                              "Cargar Datos",
                              class = "btn-success"),
                  
                  hr(),
                  
                  uiOutput("selector_columnas"),
                  
                  hr(),
                  
                  h4("Configuración de Niveles:"),
                  p("Verifique o ajuste los niveles para cada factor. Los valores deben coincidir 
                    con los usados en el diseño experimental."),
                  uiOutput("config_niveles_factores"),
                  
                  hr(),
                  
                  h4("Configuración del Análisis S/N:"),
                  radioButtons("tipo_sn",
                              "Tipo de característica de calidad:",
                              choices = list(
                                "Menor es mejor (minimizar)" = "menor",
                                "Mayor es mejor (maximizar)" = "mayor",
                                "Nominal es mejor (valor objetivo)" = "nominal"
                              ),
                              selected = "mayor"),
                  
                  numericInput("num_replicas",
                              "Número de réplicas por combinación:",
                              value = 1,
                              min = 1),
                  
                  actionButton("calcular_sn",
                              "Calcular Relación S/N",
                              class = "btn-success")
                )
              ),
              
              fluidRow(
                box(
                  title = "Vista Previa de Datos Cargados",
                  status = "info",
                  solidHeader = TRUE,
                  width = 12,
                  
                  DTOutput("tabla_datos_cargados")
                )
              )
      ),
      
      # Pestaña de análisis S/N
      tabItem(tabName = "analisis_sn",
              fluidRow(
                box(
                  title = "Relación Señal/Ruido Calculada",
                  status = "success",
                  solidHeader = TRUE,
                  width = 12,
                  
                  uiOutput("info_tipo_sn"),
                  
                  DTOutput("tabla_sn"),
                  
                  br(),
                  
                  downloadButton("descargar_sn", "Descargar Análisis S/N (.csv)")
                )
              ),
              
              fluidRow(
                box(
                  title = "Estadísticas por Factor y Nivel",
                  status = "info",
                  solidHeader = TRUE,
                  width = 12,
                  
                  DTOutput("tabla_efectos_principales")
                )
              )
      ),
      
      # Pestaña de gráficos - MEJORADA CON CURVAS SUAVIZADAS
      tabItem(tabName = "graficos",
              fluidRow(
                box(
                  title = "Gráficos de Efectos Principales con Interpolación",
                  status = "success",
                  solidHeader = TRUE,
                  width = 12,
                  
                  div(
                    style = "background-color: #E8F5E9; padding: 15px; border-left: 4px solid #00944C; margin: 15px 0;",
                    h4(style = "color: #00703C;", icon("lightbulb"), " Interpolación de Taguchi"),
                    p("Las curvas suavizadas permiten estimar valores intermedios entre los niveles probados."),
                    p("Esto es útil para:"),
                    tags$ul(
                      tags$li("Identificar puntos óptimos que no fueron evaluados directamente"),
                      tags$li("Entender la tendencia del comportamiento del factor"),
                      tags$li("Predecir la respuesta en niveles intermedios")
                    ),
                    p(strong("Nota:"), " Los puntos representan los valores medidos realmente, 
                      y la curva es una estimación suavizada.")
                  ),
                  
                  plotOutput("graficos_efectos", height = "600px"),
                  
                  br(),
                  
                  downloadButton("descargar_graficos", "Descargar Gráficos (.png)")
                )
              )
            
      ),
      
      # Pestaña de ANOVA
      tabItem(tabName = "anova",
              fluidRow(
                box(
                  title = "Análisis de Varianza (ANOVA)",
                  status = "warning",
                  solidHeader = TRUE,
                  width = 12,
                  
                  uiOutput("anova_info"),
                  
                  verbatimTextOutput("anova_output"),
                  
                  br(),
                  
                  h4("Interpretación del ANOVA:"),
                  uiOutput("anova_interpretacion")
                )
              )
      ),
      
      # Pestaña de conclusiones
      tabItem(tabName = "conclusiones",
              fluidRow(
                box(
                  title = "Condiciones Óptimas Identificadas",
                  status = "success",
                  solidHeader = TRUE,
                  width = 12,
                  
                  uiOutput("condiciones_optimas")
                )
              ),
              
              fluidRow(
                box(
                  title = "Resumen del Análisis",
                  status = "info",
                  solidHeader = TRUE,
                  width = 12,
                  
                  uiOutput("resumen_analisis")
                )
              ),
              
              fluidRow(
                box(
                  title = "Conclusiones y Recomendaciones",
                  status = "primary",
                  solidHeader = TRUE,
                  width = 12,
                  
                  uiOutput("conclusiones_texto"),
                  
                  br(),
                  
                  downloadButton("descargar_reporte", 
                               "Descargar Reporte Completo (.html)")
                )
              )
      ),
      
      # Pestaña de información
      tabItem(tabName = "info",
              fluidRow(
                box(
                  title = "Acerca de los Diseños de Taguchi",
                  status = "info",
                  solidHeader = TRUE,
                  width = 12,
                  
                  h4("¿Qué es un Diseño de Taguchi?"),
                  p("Los diseños de Taguchi son arreglos ortogonales que permiten estudiar 
                    múltiples factores con un número reducido de experimentos. Son especialmente 
                    útiles en la optimización de procesos y productos."),
                  
                  h4("Arreglos Ortogonales Disponibles:"),
                  tags$ul(
                    tags$li(strong("L4:"), " hasta 3 factores con 2 niveles cada uno (4 experimentos)"),
                    tags$li(strong("L8:"), " hasta 7 factores con 2 niveles cada uno (8 experimentos)"),
                    tags$li(strong("L9:"), " hasta 4 factores con 3 niveles cada uno (9 experimentos)"),
                    tags$li(strong("L12:"), " hasta 11 factores con 2 niveles (12 experimentos)"),
                    tags$li(strong("L16:"), " hasta 15 factores con 2 niveles cada uno (16 experimentos)"),
                    tags$li(strong("L16 (4 niveles):"), " hasta 5 factores con 4 niveles cada uno (16 experimentos)"),
                    tags$li(strong("L18 (MIXTO):"), span(style="color: #00703C;", " 1 factor de 2 niveles + hasta 7 factores de 3 niveles (18 experimentos)")),
                    tags$li(strong("L27:"), " hasta 13 factores con 3 niveles cada uno (27 experimentos)"),
                    tags$li(strong("L32:"), " hasta 10 factores con 2 niveles cada uno (32 experimentos)"),
                    tags$li(strong("L36 (MIXTO):"), span(style="color: #00703C;", " hasta 3 factores de 2 niveles + hasta 4 factores de 3 niveles (36 experimentos)"))
                  ),
                  
                  tags$div(
                    style = "background-color: #E8F5E9; padding: 15px; border-left: 4px solid #00944C; margin: 15px 0;",
                    h4(style = "color: #00703C;", "🌿 Diseños Mixtos:"),
                    p(strong("¡La aplicación soporta factores con diferente número de niveles!")),
                    p("Por ejemplo:"),
                    tags$ul(
                      tags$li("Factor 1 (Temperatura): 2 niveles (Alto, Bajo)"),
                      tags$li("Factor 2 (Concentración): 3 niveles (Baja, Media, Alta)"),
                      tags$li("Factor 3 (pH): 3 niveles (5.0, 6.0, 7.0)")
                    ),
                    p("La app automáticamente seleccionará L18 o L36 según la configuración.")
                  ),
                  
                  h4("Cómo usar esta aplicación:"),
                  tags$ol(
                    tags$li("Seleccione el número de factores a estudiar"),
                    tags$li("Para cada factor, defina:"),
                    tags$ul(
                      tags$li("Nombre del factor"),
                      tags$li("Número de niveles (2, 3 o 4)"),
                      tags$li("Valores específicos de cada nivel")
                    ),
                    tags$li("Haga clic en 'Generar Diseño de Taguchi'"),
                    tags$li("Revise la matriz experimental en la pestaña 'Diseño Experimental'"),
                    tags$li("Verifique la ortogonalidad en la pestaña 'Prueba de Ortogonalidad'"),
                    tags$li("Descargue el diseño en formato CSV si lo desea")
                  ),
                  
                  h4("Prueba de Ortogonalidad:"),
                  p("La pestaña 'Prueba de Ortogonalidad' incluye:"),
                  tags$ul(
                    tags$li(strong("Explicación conceptual:"), " Entendimiento de qué es y cómo se construye una matriz ortogonal"),
                    tags$li(strong("Prueba de balance:"), " Verifica que las combinaciones estén balanceadas"),
                    tags$li(strong("Gráfico de frecuencias:"), " Visualización del balance de niveles"),
                    tags$li(strong("Tabla de combinaciones:"), " Frecuencia de cada par de niveles entre factores"),
                    tags$li(strong("Corrplot:"), " Gráfico visual de la matriz de correlación")
                  ),
                  
                  h4("Interpolación en Gráficos de Efectos:"),
                  p("Los gráficos incluyen curvas suavizadas que permiten:"),
                  tags$ul(
                    tags$li("Estimar valores en puntos intermedios no evaluados"),
                    tags$li("Identificar tendencias de cada factor"),
                    tags$li("Predecir comportamiento en niveles intermedios"),
                    tags$li("Encontrar óptimos que pueden estar entre los niveles probados")
                  )
                )
              )
      )
    )
  )
)

# SERVER
server <- function(input, output, session) {
  
  # Operador nulo-coalescente para simplificar defaults
  
  # Valores reactivos
  diseno_reactivo <- reactiveValues(
    matriz = NULL,
    nombres_factores = NULL,
    niveles = NULL,
    valores_niveles = NULL
  )
  
  datos_experimentales <- reactiveValues(
    datos = NULL,
    columnas_factores = NULL,
    columna_respuesta = NULL,
    niveles_factores = NULL,
    num_replicas = 1
  )
  
  # ============================================================
  # SECCIÓN 1: GENERACIÓN DEL DISEÑO
  # ============================================================
  
  # UI dinámica para configuración de factores
  # Valores default simples; se restauran vía updateInput cuando el usuario
  # vuelve al tab (ver observeEvent(input$tabs) más abajo).
  output$configuracion_factores <- renderUI({
    n <- input$n_factores
    factor_inputs <- lapply(1:n, function(i) {
      tagList(
        h4(paste("Factor", i)),
        fluidRow(
          column(4,
                 textInput(paste0("nombre_factor_", i),
                           "Nombre del factor:",
                           value = paste0("Factor_", i))),
          column(4,
                 selectInput(paste0("niveles_factor_", i),
                             "Número de niveles:",
                             choices  = c(2, 3, 4),
                             selected = 2))
        ),
        uiOutput(paste0("valores_niveles_", i)),
        hr()
      )
    })
    do.call(tagList, factor_inputs)
  })
  
  # UI dinámica para valores de niveles de cada factor
  observe({
    n <- input$n_factores
    lapply(1:n, function(i) {
      output[[paste0("valores_niveles_", i)]] <- renderUI({
        n_niveles <- as.numeric(input[[paste0("niveles_factor_", i)]])
        if (is.null(n_niveles) || length(n_niveles) == 0 || is.na(n_niveles)) return(NULL)
        nivel_inputs <- lapply(1:n_niveles, function(j) {
          column(3,
                 textInput(paste0("valor_factor_", i, "_nivel_", j),
                           paste("Nivel", j, ":"),
                           value = as.character(j)))
        })
        fluidRow(nivel_inputs)
      })
    })
  })
  
  # Al volver a la pestaña de configuración, restaurar la última configuración
  # generada usando update*Input (no hay loops reactivos posibles con este patrón).
  observeEvent(input$tabs, {
    if (input$tabs != "config") return()
    if (is.null(diseno_reactivo$nombres_factores)) return()
    
    nombres <- diseno_reactivo$nombres_factores
    niveles <- diseno_reactivo$niveles
    valores <- diseno_reactivo$valores_niveles
    n       <- length(nombres)
    
    updateSliderInput(session, "n_factores", value = n)
    
    for (i in seq_len(n)) {
      updateTextInput(session,
                      paste0("nombre_factor_", i),
                      value = nombres[i])
      updateSelectInput(session,
                        paste0("niveles_factor_", i),
                        selected = as.character(niveles[i]))
      for (j in seq_len(niveles[i])) {
        updateTextInput(session,
                        paste0("valor_factor_", i, "_nivel_", j),
                        value = as.character(valores[[i]][j]))
      }
    }
  }, ignoreInit = TRUE)
  
  # Generar diseño
  observeEvent(input$generar, {
    n_factores <- input$n_factores
    
    # Recopilar nombres de factores
    nombres <- sapply(1:n_factores, function(i) {
      input[[paste0("nombre_factor_", i)]]
    })
    
    # Recopilar número de niveles
    niveles <- sapply(1:n_factores, function(i) {
      as.numeric(input[[paste0("niveles_factor_", i)]])
    })
    
    # Recopilar valores de niveles (soporta decimales y texto)
    valores_niveles <- lapply(1:n_factores, function(i) {
      n_niv <- niveles[i]
      vals <- sapply(1:n_niv, function(j) {
        input[[paste0("valor_factor_", i, "_nivel_", j)]]
      })
      vals
    })
    
    # Generar diseño
    matriz_numerica <- obtener_diseno_taguchi(n_factores, niveles)
    
    if (is.null(matriz_numerica)) {
      showNotification("No hay un diseño de Taguchi disponible para esta configuración de factores y niveles.",
                      type = "error", duration = 10)
      return()
    }
    
    # Convertir a data frame con nombres y valores reales
    df_diseno <- as.data.frame(matriz_numerica)
    colnames(df_diseno) <- nombres
    
    # Reemplazar números por valores reales
    for (i in 1:n_factores) {
      df_diseno[, i] <- valores_niveles[[i]][df_diseno[, i]]
    }
    
    # Agregar columna de experimento
    df_diseno <- cbind(Experimento = 1:nrow(df_diseno), df_diseno)
    
    # Guardar en reactive values
    diseno_reactivo$matriz <- df_diseno
    diseno_reactivo$nombres_factores <- nombres
    diseno_reactivo$niveles <- niveles
    diseno_reactivo$valores_niveles <- valores_niveles
    
    showNotification("Diseño de Taguchi generado exitosamente!", 
                    type = "message", duration = 3)
  })
  
  # Información del diseño
  output$info_diseno <- renderUI({
    req(diseno_reactivo$matriz)
    
    n_exp <- nrow(diseno_reactivo$matriz) - 1  # -1 por la columna Experimento
    n_fact <- length(diseno_reactivo$nombres_factores)
    
    tagList(
      div(class = "alert alert-success",
          icon("check-circle"), 
          strong(" Diseño generado correctamente"),
          p(sprintf("Se han generado %d experimentos para %d factores.",
                   n_exp + 1, n_fact))
      )
    )
  })
  
  # Comparación con diseño factorial completo
  output$comparacion_factorial <- renderUI({
    req(diseno_reactivo$matriz)
    req(diseno_reactivo$niveles)
    
    n_taguchi <- nrow(diseno_reactivo$matriz)
    n_factorial <- prod(diseno_reactivo$niveles)
    reduccion <- round((1 - n_taguchi/n_factorial) * 100, 1)
    
    div(
      class = "alert alert-warning",
      h4(icon("chart-bar"), " Eficiencia del Diseño de Taguchi"),
      tags$ul(
        tags$li(strong("Diseño Factorial Completo requeriría: "), 
               sprintf("%d experimentos", n_factorial)),
        tags$li(strong("Diseño de Taguchi requiere: "), 
               sprintf("%d experimentos", n_taguchi)),
        tags$li(strong("Reducción obtenida: "), 
               sprintf("%d experimentos ahorrados (%s%% menos)", 
                      n_factorial - n_taguchi, reduccion),
               style = "color: #00703C; font-size: 16px; font-weight: bold;")
      ),
      p(sprintf("El diseño de Taguchi reduce el número de experimentos de %d a %d, 
                manteniendo la capacidad de analizar los efectos principales de cada factor.",
               n_factorial, n_taguchi))
    )
  })
  
  # Tabla de diseño
  output$tabla_diseno <- renderDT({
    req(diseno_reactivo$matriz)
    
    datatable(diseno_reactivo$matriz,
             options = list(pageLength = 25, scrollX = TRUE),
             rownames = FALSE)
  })
  
  # Descargar diseño
  output$descargar_diseno <- downloadHandler(
    filename = function() {
      paste0("diseno_taguchi_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(diseno_reactivo$matriz, file, row.names = FALSE)
    }
  )
  
  # ============================================================
  # ORTOGONALIDAD - SECCIÓN MEJORADA
  # ============================================================
  
  # Matriz de correlación
  matriz_correlacion <- reactive({
    req(diseno_reactivo$matriz)
    
    df <- diseno_reactivo$matriz[, -1]  # Quitar columna Experimento
    
    # Convertir a numérico
    df_num <- data.frame(lapply(df, function(x) {
      as.numeric(as.factor(x))
    }))
    
    cor(df_num)
  })
  
  # NUEVA: Prueba de balance de combinaciones - CORREGIDA
  test_balance <- reactive({
    req(diseno_reactivo$matriz)
    
    df <- diseno_reactivo$matriz[, -1]  # Quitar columna Experimento
    df_num <- data.frame(lapply(df, function(x) {
      as.numeric(as.factor(x))
    }))
    
    n_factores <- ncol(df_num)
    nombres_factores <- names(df_num)
    
    # Verificar balance de niveles individuales
    balance_niveles <- lapply(nombres_factores, function(factor) {
      tabla <- table(df_num[[factor]])
      data.frame(
        Factor = factor,
        Nivel = as.character(names(tabla)),  # Convertir a character
        Frecuencia = as.vector(tabla),
        stringsAsFactors = FALSE
      )
    })
    balance_niveles_df <- do.call(rbind, balance_niveles)
    
    # Verificar balance de combinaciones entre pares de factores
    combinaciones_list <- list()
    
    if (n_factores >= 2) {
      for (i in 1:(n_factores - 1)) {
        for (j in (i + 1):n_factores) {
          tabla_combinada <- table(df_num[[i]], df_num[[j]])
          
          # Convertir a data frame con nombres estándar
          df_combinada <- as.data.frame(tabla_combinada, stringsAsFactors = FALSE)
          # Usar nombres genéricos que serán consistentes
          names(df_combinada) <- c("Factor1_Nivel", "Factor2_Nivel", "Frecuencia")
          df_combinada$Factor1 <- nombres_factores[i]
          df_combinada$Factor2 <- nombres_factores[j]
          df_combinada$Par <- paste(nombres_factores[i], "vs", nombres_factores[j])
          
          # Reordenar columnas
          df_combinada <- df_combinada[, c("Par", "Factor1", "Factor1_Nivel", "Factor2", "Factor2_Nivel", "Frecuencia")]
          
          combinaciones_list[[paste(i, j, sep = "_")]] <- df_combinada
        }
      }
    }
    
    combinaciones_df <- if (length(combinaciones_list) > 0) {
      do.call(rbind, combinaciones_list)
    } else {
      NULL
    }
    
    # Verificar si está balanceado
    niveles_balanceados <- all(tapply(balance_niveles_df$Frecuencia, 
                                      balance_niveles_df$Factor, 
                                      function(x) length(unique(x)) == 1))
    
    combinaciones_balanceadas <- if (!is.null(combinaciones_df)) {
      all(tapply(combinaciones_df$Frecuencia,
                combinaciones_df$Par,
                function(x) length(unique(x)) == 1))
    } else {
      TRUE
    }
    
    list(
      balance_niveles = balance_niveles_df,
      combinaciones = combinaciones_df,
      niveles_balanceados = niveles_balanceados,
      combinaciones_balanceadas = combinaciones_balanceadas
    )
  })
  
  # NUEVA: Resultado de la prueba de balance
  output$resultado_balance <- renderUI({
    req(test_balance())
    
    test <- test_balance()
    
    if (test$niveles_balanceados && test$combinaciones_balanceadas) {
      div(class = "alert alert-success",
          icon("check-circle"), 
          strong(" El diseño está perfectamente BALANCEADO"),
          p("Todos los niveles de cada factor aparecen el mismo número de veces, 
            y todas las combinaciones entre pares de factores están balanceadas."),
          p(strong("Esto garantiza que el diseño es ortogonal y que los efectos de cada factor 
            pueden ser estimados de forma independiente."))
      )
    } else if (test$niveles_balanceados && !test$combinaciones_balanceadas) {
      div(class = "alert alert-warning",
          icon("exclamation-triangle"), 
          strong(" Los niveles están balanceados, pero las combinaciones no"),
          p("Cada nivel aparece el mismo número de veces, pero algunas combinaciones 
            de niveles entre factores no están perfectamente balanceadas."),
          p("Esto puede afectar la independencia completa de los efectos.")
      )
    } else {
      div(class = "alert alert-danger",
          icon("exclamation-circle"), 
          strong(" El diseño NO está balanceado"),
          p("Los niveles no aparecen el mismo número de veces. 
            Esto puede indicar un problema en la generación del diseño.")
      )
    }
  })
  
  # NUEVA: Gráfico de frecuencias de niveles
  output$plot_frecuencias <- renderPlot({
    req(test_balance())
    
    balance_df <- test_balance()$balance_niveles
    
    ggplot(balance_df, aes(x = Factor, y = Frecuencia, fill = Nivel)) +
      geom_bar(stat = "identity", position = "dodge") +
      scale_fill_brewer(palette = "Set2") +
      labs(title = "Frecuencia de cada nivel por factor",
           subtitle = "En un diseño balanceado, todas las barras de un factor deben tener la misma altura",
           x = "Factor",
           y = "Número de apariciones") +
      theme_minimal(base_size = 14) +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", color = "#00703C"),
        plot.subtitle = element_text(hjust = 0.5, color = "#666666"),
        legend.position = "bottom"
      )
  })
  
  # NUEVA: Tabla de balance de combinaciones
  output$tabla_balance_combinaciones <- renderDT({
    req(test_balance())
    
    combinaciones <- test_balance()$combinaciones
    
    if (is.null(combinaciones)) {
      return(datatable(data.frame(Mensaje = "No hay suficientes factores para mostrar combinaciones")))
    }
    
    datatable(combinaciones,
             options = list(pageLength = 20, scrollX = TRUE),
             rownames = FALSE) %>%
      formatStyle('Frecuencia',
                  backgroundColor = styleEqual(
                    unique(combinaciones$Frecuencia),
                    rep("#E8F5E9", length(unique(combinaciones$Frecuencia)))
                  ))
  })
  
  # Evaluación ortogonalidad
  output$resultado_ortogonalidad <- renderUI({
    req(matriz_correlacion())
    
    cor_mat <- matriz_correlacion()
    
    # Extraer correlaciones fuera de la diagonal
    n <- nrow(cor_mat)
    cors_fuera_diag <- cor_mat[upper.tri(cor_mat)]
    
    max_cor <- max(abs(cors_fuera_diag))
    
    es_ortogonal <- max_cor < 0.1
    
    if (es_ortogonal) {
      div(class = "alert alert-success",
          icon("check-circle"), 
          strong(" El diseño es ORTOGONAL"),
          p(sprintf("La correlación máxima fuera de la diagonal es %.4f, 
                   lo cual es muy cercano a 0. Los factores son independientes.", max_cor))
      )
    } else {
      div(class = "alert alert-warning",
          icon("exclamation-triangle"), 
          strong(" El diseño presenta cierta correlación"),
          p(sprintf("La correlación máxima fuera de la diagonal es %.4f. 
                   Idealmente debería ser cercana a 0.", max_cor))
      )
    }
  })
  
  # Gráfico corrplot
  output$corrplot_grafico <- renderPlot({
    req(matriz_correlacion())
    
    corrplot(matriz_correlacion(),
            method = "color",
            type = "upper",
            tl.col = "black",
            tl.srt = 45,
            addCoef.col = "black",
            number.cex = 0.8,
            col = colorRampPalette(c("#00703C", "white", "#00944C"))(200),
            title = "Matriz de Correlación entre Factores",
            mar = c(0, 0, 2, 0))
  })
  
  # Tabla de correlación
  output$matriz_correlacion <- renderDT({
    req(matriz_correlacion())
    
    df_cor <- round(matriz_correlacion(), 4)
    
    datatable(df_cor,
             options = list(pageLength = 15, scrollX = TRUE))
  })
  
  # Descargar correlación
  output$descargar_correlacion <- downloadHandler(
    filename = function() {
      paste0("matriz_correlacion_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(matriz_correlacion(), file, row.names = TRUE)
    }
  )
  
  # ============================================================
  # SECCIÓN 2: ANÁLISIS DE RESULTADOS
  # ============================================================
  # DATOS DE EJEMPLO: qPCR con diseño L9
  # ============================================================
  observeEvent(input$cargar_ejemplo, {
    datos_ejemplo <- data.frame(
      Temperatura_Anillamiento = rep(c(55, 55, 55, 58, 58, 58, 61, 61, 61), each = 3),
      Concentracion_MgCl2      = rep(c(1.5, 2.0, 2.5, 1.5, 2.0, 2.5, 1.5, 2.0, 2.5), each = 3),
      Concentracion_Primers    = rep(c(0.2, 0.4, 0.6, 0.4, 0.6, 0.2, 0.6, 0.2, 0.4), each = 3),
      Eficiencia_PCR = c(
        82.1, 83.5, 81.8,
        90.8, 92.3, 91.5,
        87.2, 89.1, 88.4,
        92.6, 93.8, 92.1,
        97.5, 98.2, 96.8,
        88.7, 90.1, 89.4,
        85.3, 87.2, 86.1,
        89.6, 91.2, 90.3,
        94.8, 95.6, 93.9
      ),
      stringsAsFactors = FALSE
    )
    datos_experimentales$datos              <- datos_ejemplo
    datos_experimentales$columnas_factores  <- c("Temperatura_Anillamiento", "Concentracion_MgCl2", "Concentracion_Primers")
    datos_experimentales$columna_respuesta  <- "Eficiencia_PCR"
    datos_experimentales$num_replicas       <- 3
    datos_experimentales$niveles_factores   <- list(
      Temperatura_Anillamiento = c("55", "58", "61"),
      Concentracion_MgCl2      = c("1.5", "2.0", "2.5"),
      Concentracion_Primers    = c("0.2", "0.4", "0.6")
    )
    updateRadioButtons(session, "tipo_sn", selected = "mayor")
    updateNumericInput(session, "num_replicas", value = 3)
    showNotification(
      "Datos de ejemplo de qPCR cargados. Haz clic en Calcular Relacion S/N para continuar.",
      type = "message", duration = 6
    )
  })

  
  # Cargar datos experimentales
  observeEvent(input$cargar_datos, {
    req(input$archivo_datos)
    
    ext <- tools::file_ext(input$archivo_datos$name)
    
    tryCatch({
      if (ext == "csv") {
        datos <- read.csv(input$archivo_datos$datapath, 
                         header = input$tiene_encabezado,
                         stringsAsFactors = FALSE)
      } else if (ext %in% c("xlsx", "xls")) {
        datos <- read_excel(input$archivo_datos$datapath,
                           col_names = input$tiene_encabezado)
      } else {
        stop("Formato no soportado")
      }
      
      datos_experimentales$datos <- datos
      
      showNotification("Datos cargados correctamente", 
                      type = "message", duration = 3)
      
    }, error = function(e) {
      showNotification(paste("Error al cargar:", e$message), 
                      type = "error", duration = 5)
    })
  })
  
  # Selector de columnas
  output$selector_columnas <- renderUI({
    req(datos_experimentales$datos)
    
    cols <- names(datos_experimentales$datos)
    
    # Pre-seleccionar si ya vienen configurados (ej. datos de ejemplo)
    sel_factores  <- if (!is.null(datos_experimentales$columnas_factores))
                       datos_experimentales$columnas_factores else NULL
    sel_respuesta <- if (!is.null(datos_experimentales$columna_respuesta))
                       datos_experimentales$columna_respuesta else cols[length(cols)]
    
    tagList(
      h4("Seleccione las columnas:"),
      checkboxGroupInput("cols_factores",
                        "Columnas de factores:",
                        choices  = cols,
                        selected = sel_factores),
      selectInput("columna_respuesta",
                 "Columna de respuesta:",
                 choices  = cols,
                 selected = sel_respuesta)
    )
  })
  
  # Configuración de niveles de factores (con soporte para decimales)
  output$config_niveles_factores <- renderUI({
    req(input$cols_factores)
    req(datos_experimentales$datos)
    
    datos <- datos_experimentales$datos
    factores <- input$cols_factores
    
    lapply(factores, function(factor) {
      valores_unicos <- unique(datos[[factor]])
      valores_unicos <- valores_unicos[!is.na(valores_unicos)]
      
      # Intentar ordenar (numérico si es posible, sino alfabético)
      valores_unicos <- tryCatch({
        sort(as.numeric(valores_unicos))
      }, warning = function(w) {
        sort(as.character(valores_unicos))
      }, error = function(e) {
        sort(as.character(valores_unicos))
      })
      
      div(
        class = "well",
        style = "background-color: #E8F5E9; border: 1px solid #A5D6A7;",
        h5(strong(factor)),
        p(paste("Valores detectados:", paste(valores_unicos, collapse = ", "))),
        textInput(paste0("niveles_", gsub("[^[:alnum:]]", "_", factor)),
                 paste("Niveles para", factor, "(separados por comas):"),
                 value = paste(valores_unicos, collapse = ", "))
      )
    })
  })
  
  # Guardar configuración de niveles
  observe({
    req(input$cols_factores)
    req(datos_experimentales$datos)
    
    factores <- input$cols_factores
    
    niveles_list <- list()
    for (factor in factores) {
      input_id <- paste0("niveles_", gsub("[^[:alnum:]]", "_", factor))
      niveles_input <- input[[input_id]]
      
      if (!is.null(niveles_input) && niveles_input != "") {
        # Separar por comas y limpiar espacios
        niveles <- trimws(strsplit(niveles_input, ",")[[1]])
        niveles_list[[factor]] <- niveles
      }
    }
    
    if (length(niveles_list) > 0) {
      datos_experimentales$niveles_factores <- niveles_list
    }
  })
  
  # Tabla de datos cargados
  output$tabla_datos_cargados <- renderDT({
    req(datos_experimentales$datos)
    
    datatable(datos_experimentales$datos,
             options = list(pageLength = 10, scrollX = TRUE),
             rownames = FALSE)
  })
  
  # Calcular S/N
  observeEvent(input$calcular_sn, {
    req(datos_experimentales$datos)
    req(input$cols_factores)
    req(input$columna_respuesta)
    
    df       <- datos_experimentales$datos
    factores <- input$cols_factores
    n_rep_ingresadas <- input$num_replicas
    
    # --- COTEJO DE RÉPLICAS ---
    conteo_combinaciones <- df %>%
      group_by(across(all_of(factores))) %>%
      summarise(n_obs = n(), .groups = "drop")
    
    replicas_reales <- unique(conteo_combinaciones$n_obs)
    
    if (length(replicas_reales) > 1) {
      showNotification(
        paste0("⚠️ ADVERTENCIA: Las combinaciones de factores no tienen el mismo número de ",
               "observaciones (se encontraron: ", paste(sort(replicas_reales), collapse = ", "),
               "). Verifica que los datos estén completos antes de continuar."),
        type = "warning",
        duration = 12
      )
      return()
    } else if (replicas_reales != n_rep_ingresadas) {
      showNotification(
        paste0("❌ ERROR: Los datos tienen ", replicas_reales, " réplica(s) por combinación, ",
               "pero ingresaste ", n_rep_ingresadas, ". ",
               "Corrige el número de réplicas para obtener resultados correctos."),
        type = "error",
        duration = 12
      )
      return()
    }
    # --------------------------
    
    datos_experimentales$columnas_factores <- input$cols_factores
    datos_experimentales$columna_respuesta <- input$columna_respuesta
    datos_experimentales$num_replicas <- input$num_replicas
    
    showNotification("Relación S/N calculada exitosamente!", 
                    type = "message", duration = 3)
  })
  
  # Info tipo S/N
  output$info_tipo_sn <- renderUI({
    req(input$tipo_sn)
    
    tipo_texto <- switch(input$tipo_sn,
                        "menor" = "Menor es mejor: se busca minimizar la respuesta y reducir la variabilidad",
                        "mayor" = "Mayor es mejor: se busca maximizar la respuesta y reducir la variabilidad",
                        "nominal" = "Nominal es mejor: se busca alcanzar un valor objetivo con mínima variabilidad")
    
    formula_texto <- switch(input$tipo_sn,
                           "menor" = "S/N = -10 * log10(mean(y²))",
                           "mayor" = "S/N = -10 * log10(mean(1/y²))",
                           "nominal" = "S/N = 10 * log10(mean²/variance)")
    
    div(class = "alert alert-info",
        icon("info-circle"),
        strong(" Tipo de característica: "), tipo_texto,
        br(),
        strong("Fórmula utilizada: "), code(formula_texto)
    )
  })
  
  # Datos con S/N calculado
  datos_con_sn <- reactive({
    req(datos_experimentales$datos)
    req(datos_experimentales$columnas_factores)
    req(datos_experimentales$columna_respuesta)
    req(datos_experimentales$num_replicas)
    
    df <- datos_experimentales$datos
    factores <- datos_experimentales$columnas_factores
    respuesta <- datos_experimentales$columna_respuesta
    n_replicas <- datos_experimentales$num_replicas
    tipo <- input$tipo_sn
    
    # Agrupar por factores y calcular S/N
    df_grouped <- df %>%
      group_by(across(all_of(factores))) %>%
      summarise(
        n_obs = n(),
        media = mean(.data[[respuesta]], na.rm = TRUE),
        desv = sd(.data[[respuesta]], na.rm = TRUE),
        .groups = 'drop'
      )
    
    # Calcular S/N según tipo
    if (tipo == "menor") {
      # Menor es mejor
      df_sn <- df %>%
        group_by(across(all_of(factores))) %>%
        summarise(
          SN_ratio = -10 * log10(mean(.data[[respuesta]]^2, na.rm = TRUE)),
          .groups = 'drop'
        )
    } else if (tipo == "mayor") {
      # Mayor es mejor
      df_sn <- df %>%
        group_by(across(all_of(factores))) %>%
        summarise(
          SN_ratio = -10 * log10(mean(1/(.data[[respuesta]]^2), na.rm = TRUE)),
          .groups = 'drop'
        )
    } else {
      # Nominal es mejor
      df_sn <- df_grouped %>%
        mutate(
          SN_ratio = 10 * log10(media^2 / (desv^2 + 1e-10))
        ) %>%
        select(all_of(c(factores, "SN_ratio")))
    }
    
    # Combinar con estadísticas
    df_result <- left_join(df_grouped, df_sn, by = factores)
    
    df_result
  })
  
  # Tabla S/N
  output$tabla_sn <- renderDT({
    req(datos_con_sn())
    
    datatable(datos_con_sn(),
             options = list(pageLength = 20, scrollX = TRUE),
             rownames = FALSE) %>%
      formatRound(columns = c("media", "desv", "SN_ratio"), digits = 2)
  })
  
  # Descargar S/N
  output$descargar_sn <- downloadHandler(
    filename = function() {
      paste0("analisis_sn_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(datos_con_sn(), file, row.names = FALSE)
    }
  )
  
  # Efectos principales
  efectos_principales <- reactive({
    req(datos_con_sn())
    req(datos_experimentales$columnas_factores)
    req(datos_experimentales$niveles_factores)
    
    df <- datos_con_sn()
    factores <- datos_experimentales$columnas_factores
    niveles_config <- datos_experimentales$niveles_factores
    
    efectos_list <- list()
    
    for (factor in factores) {
      # Obtener niveles configurados
      niveles_definidos <- niveles_config[[factor]]
      
      # SIMPLIFICADO: No hacer conversiones complicadas
      # Trabajar directamente con los valores como vienen
      df_factor <- df
      
      # Convertir la columna a character para comparación
      df_factor[[factor]] <- as.character(df_factor[[factor]])
      
      # También convertir niveles_definidos a character
      niveles_definidos_char <- as.character(niveles_definidos)
      
      # Filtrar solo los valores que están en los niveles configurados
      df_factor <- df_factor[df_factor[[factor]] %in% niveles_definidos_char, ]
      
      # Calcular efectos ANTES de convertir a factor
      efectos_factor <- df_factor %>%
        group_by(!!sym(factor)) %>%
        summarise(
          SN_mean = mean(SN_ratio, na.rm = TRUE),
          SN_sd = sd(SN_ratio, na.rm = TRUE),
          n = n(),
          .groups = 'drop'
        ) %>%
        mutate(Factor = factor)
      
      # IMPORTANTE: NO convertir a factor aquí, dejarlo como character
      # Esto evita todos los problemas de conversión
      
      efectos_list[[factor]] <- efectos_factor
    }
    
    bind_rows(efectos_list)
  })

  
  # Tabla efectos principales
  output$tabla_efectos_principales <- renderDT({
    req(efectos_principales())
    
    datatable(efectos_principales(),
             options = list(pageLength = 20, scrollX = TRUE),
             rownames = FALSE) %>%
      formatRound(columns = c("SN_mean", "SN_sd"), digits = 2)
  })
  
  # ============================================================
  # GRÁFICOS DE EFECTOS - MEJORADOS CON CURVAS SUAVIZADAS
  # ============================================================
  
  output$graficos_efectos <- renderPlot({
    req(efectos_principales())
    req(datos_experimentales$columnas_factores)
    
    df_efectos <- efectos_principales()
    factores <- datos_experimentales$columnas_factores
    
    plots <- list()
    
    for (factor in factores) {
      df_temp <- df_efectos %>% filter(Factor == factor)
      
      # Obtener nombre de la columna de niveles directamente del factor actual
      # (evita el bug de NA al usar bind_rows con múltiples factores)
      df_temp$nivel_display <- df_temp[[factor]]
      df_temp$nivel_num <- 1:nrow(df_temp)
      
      # Crear gráfico con puntos y curva suavizada
      p <- ggplot(df_temp, aes(x = nivel_num, y = SN_mean)) +
        # Curva suavizada para interpolación
        geom_smooth(method = "loess", 
                   formula = y ~ x,
                   se = TRUE,
                   color = "#4CAF50",
                   fill = "#A5D6A7",
                   alpha = 0.3,
                   linewidth = 1) +
        # Línea conectando puntos medidos
        geom_line(color = "#00944C", 
                 linewidth = 1.2,
                 linetype = "dashed",
                 alpha = 0.6) +
        # Puntos medidos
        geom_point(size = 5, 
                  color = "#00703C",
                  shape = 21,
                  fill = "#6BAA3E",
                  stroke = 2) +
        scale_x_continuous(breaks = df_temp$nivel_num,
                         labels = df_temp$nivel_display) +
        labs(title = factor,
             subtitle = "Puntos = valores medidos; Curva = interpolación suavizada",
             x = "Nivel del factor",
             y = "Relación S/N promedio") +
        theme_minimal(base_size = 14) +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", color = "#00703C", size = 16),
          plot.subtitle = element_text(hjust = 0.5, color = "#666666", size = 11),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(color = "#E0E0E0", linewidth = 0.3),
          axis.text.x = element_text(angle = 0, hjust = 0.5, size = 12),
          axis.text.y = element_text(size = 12),
          panel.background = element_rect(fill = "white", color = NA),
          plot.background = element_rect(fill = "#f4f9f4", color = NA)
        )
      
      plots[[factor]] <- p
    }
    
    n_plots <- length(plots)
    n_cols <- min(3, n_plots)
    
    gridExtra::grid.arrange(grobs = plots, ncol = n_cols)
  })
  
  # Descargar gráficos
  output$descargar_graficos <- downloadHandler(
    filename = function() {
      paste0("graficos_efectos_interpolados_", Sys.Date(), ".png")
    },
    content = function(file) {
      req(efectos_principales())
      
      png(file, width = 1600, height = 1000, res = 120)
      
      df_efectos <- efectos_principales()
      factores <- datos_experimentales$columnas_factores
      
      plots <- list()
      
      for (factor in factores) {
        df_temp <- df_efectos %>% filter(Factor == factor)
        df_temp$nivel_display <- df_temp[[factor]]
        df_temp$nivel_num <- 1:nrow(df_temp)
        
        p <- ggplot(df_temp, aes(x = nivel_num, y = SN_mean)) +
          geom_smooth(method = "loess", 
                     formula = y ~ x,
                     se = TRUE,
                     color = "#4CAF50",
                     fill = "#A5D6A7",
                     alpha = 0.3,
                     linewidth = 1) +
          geom_line(color = "#00944C", 
                   linewidth = 1.2,
                   linetype = "dashed",
                   alpha = 0.6) +
          geom_point(size = 5, 
                    color = "#00703C",
                    shape = 21,
                    fill = "#6BAA3E",
                    stroke = 2) +
          scale_x_continuous(breaks = df_temp$nivel_num,
                           labels = df_temp$nivel_display) +
          labs(title = factor,
               subtitle = "Puntos = valores medidos; Curva = interpolación",
               x = "Nivel del factor",
               y = "Relación S/N promedio") +
          theme_minimal(base_size = 14) +
          theme(
            plot.title = element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = element_text(hjust = 0.5, size = 10)
          )
        
        plots[[factor]] <- p
      }
      
      gridExtra::grid.arrange(grobs = plots, ncol = 2)
      
      dev.off()
    }
  )

  # ANOVA
  anova_resultado <- reactive({
    req(datos_con_sn())
    req(datos_experimentales$columnas_factores)
    
    df       <- datos_con_sn()
    factores <- datos_experimentales$columnas_factores
    
    # Convertir columnas de factores a tipo factor (categórico).
    # Si se dejan como numérico, R los trata como covariables continuas
    # (1 GL cada uno en lugar de niveles-1 GL), lo que da resultados incorrectos.
    df_aov <- df
    for (f in factores) {
      df_aov[[f]] <- as.factor(as.character(df_aov[[f]]))
    }
    
    # Verificar grados de libertad residuales ANTES de intentar el modelo
    n_obs       <- nrow(df_aov)
    gl_factores <- sum(sapply(factores, function(f) nlevels(df_aov[[f]]) - 1))
    gl_residual <- n_obs - gl_factores - 1
    
    if (gl_residual <= 0) {
      return(list(
        exito       = FALSE,
        pocos_datos = TRUE,
        n_obs       = n_obs,
        gl_factores = gl_factores,
        gl_residual = gl_residual
      ))
    }
    
    formula_str <- paste("SN_ratio ~", paste(factores, collapse = " + "))
    
    tryCatch({
      modelo <- aov(as.formula(formula_str), data = df_aov)
      list(exito = TRUE, pocos_datos = FALSE,
           modelo = modelo, summary = summary(modelo))
    }, error = function(e) {
      list(exito = FALSE, pocos_datos = FALSE, error = e$message)
    }, warning = function(w) {
      # Algunos diseños producen warnings pero el modelo puede ser válido
      modelo <- aov(as.formula(formula_str), data = df_aov)
      list(exito = TRUE, pocos_datos = FALSE,
           modelo = modelo, summary = summary(modelo),
           advertencia = w$message)
    })
  })
  
  # Info ANOVA
  output$anova_info <- renderUI({
    req(datos_experimentales$num_replicas)
    
    div(class = "alert alert-info",
        icon("info-circle"),
        strong(" Configuración del ANOVA:"),
        p(sprintf("Número de réplicas por combinación: %d", datos_experimentales$num_replicas)),
        p("El ANOVA identifica qué factores tienen un efecto estadísticamente significativo (p < 0.05).")
    )
  })
  
  # Salida ANOVA
  output$anova_output <- renderPrint({
    req(anova_resultado())
    resultado <- anova_resultado()
    
    if (isTRUE(resultado$pocos_datos)) {
      cat(
        "========================================================\n",
        " ANOVA NO DISPONIBLE: GRADOS DE LIBERTAD INSUFICIENTES \n",
        "========================================================\n\n",
        "El diseño actual no tiene suficientes observaciones\n",
        "para estimar el error residual del ANOVA.\n\n",
        sprintf("  Observaciones (filas S/N): %d\n",    resultado$n_obs),
        sprintf("  GL consumidos por factores: %d\n",   resultado$gl_factores),
        sprintf("  GL residual resultante:     %d\n\n", resultado$gl_residual),
        "Para poder ejecutar el ANOVA necesitás al menos:\n",
        "  - Mas replicas por combinacion (minimo 2-3 recomendado), O\n",
        "  - Usar un diseno con mas experimentos.\n\n",
        "Con replica unica (n=1 por combinacion) los S/N son\n",
        "uno por fila y no queda variabilidad residual para\n",
        "el test F. Agrega replicas a tus experimentos.\n",
        sep = ""
      )
    } else if (resultado$exito) {
      print(resultado$summary)
    } else {
      cat("Error en ANOVA:", resultado$error)
    }
  })
  
  # Interpretación ANOVA
  output$anova_interpretacion <- renderUI({
    req(anova_resultado())
    resultado <- anova_resultado()
    if (!resultado$exito) return(NULL)   # cubre pocos_datos y error
    
    anova_table <- as.data.frame(resultado$summary[[1]])
    
    interpretaciones <- list()
    
    for (i in 1:nrow(anova_table)) {
      if (rownames(anova_table)[i] != "Residuals") {
        factor_name <- rownames(anova_table)[i]
        p_value <- anova_table[i, "Pr(>F)"]
        
        if (!is.na(p_value)) {
          if (p_value < 0.001) {
            interpretaciones[[factor_name]] <- tags$li(
              strong(factor_name, ": "),
              span(style = "color: #00703C;", "Altamente significativo"),
              sprintf(" (p < 0.001)")
            )
          } else if (p_value < 0.01) {
            interpretaciones[[factor_name]] <- tags$li(
              strong(factor_name, ": "),
              span(style = "color: #00944C;", "Muy significativo"),
              sprintf(" (p = %.4f)", p_value)
            )
          } else if (p_value < 0.05) {
            interpretaciones[[factor_name]] <- tags$li(
              strong(factor_name, ": "),
              span(style = "color: #6BAA3E;", "Significativo"),
              sprintf(" (p = %.4f)", p_value)
            )
          } else {
            interpretaciones[[factor_name]] <- tags$li(
              strong(factor_name, ": "),
              span(style = "color: #999;", "No significativo"),
              sprintf(" (p = %.4f)", p_value)
            )
          }
        }
      }
    }
    
    tags$ul(interpretaciones)
  })
  
  # Condiciones óptimas
  condiciones_optimas_calc <- reactive({
    req(efectos_principales())
    
    df_efectos <- efectos_principales()
    factores <- unique(df_efectos$Factor)
    
    optimos <- list()
    
    for (factor in factores) {
      df_temp <- df_efectos %>% filter(Factor == factor)
      
      # CORRECCIÓN CRÍTICA: Usar el nombre del factor directamente
      # NO usar names(df_temp)[1] porque bind_rows() crea columnas de todos los factores
      nivel_col <- factor  # ← ESTA ES LA CLAVE
      idx_max <- which.max(df_temp$SN_mean)
      
      # Extraer el valor óptimo
      nivel_optimo_valor <- as.character(df_temp[[nivel_col]][idx_max])
      todos_niveles <- as.character(df_temp[[nivel_col]])
      
      optimos[[factor]] <- list(
        factor = factor,
        nivel_optimo = nivel_optimo_valor,
        sn_optimo = df_temp$SN_mean[idx_max],
        todos_niveles = todos_niveles,
        todos_sn = df_temp$SN_mean
      )
    }
    
    optimos
  })





  
  # Mostrar condiciones óptimas
  output$condiciones_optimas <- renderUI({
    req(condiciones_optimas_calc())
    
    optimos <- condiciones_optimas_calc()
    
    items <- lapply(optimos, function(opt) {
      tags$li(
        strong(opt$factor, ": "),
        span(style = "color: #00703C; font-size: 18px;", opt$nivel_optimo),
        sprintf(" (S/N = %.2f)", opt$sn_optimo)
      )
    })
    
    div(
      class = "alert alert-success",
      h3(icon("check-circle"), " Condiciones Óptimas"),
      p("Basándose en la maximización de la relación S/N:"),
      tags$ul(style = "font-size: 16px;", items)
    )
  })
  
  # Resumen del análisis
  output$resumen_analisis <- renderUI({
    req(datos_con_sn())
    req(efectos_principales())
    
    df <- datos_con_sn()
    
    n_experimentos <- nrow(df)
    n_factores <- length(datos_experimentales$columnas_factores)
    
    sn_min <- min(df$SN_ratio, na.rm = TRUE)
    sn_max <- max(df$SN_ratio, na.rm = TRUE)
    sn_mean <- mean(df$SN_ratio, na.rm = TRUE)
    
    tagList(
      h4("Estadísticas Generales:"),
      tags$ul(
        tags$li("Experimentos realizados: ", strong(n_experimentos)),
        tags$li("Factores analizados: ", strong(n_factores)),
        tags$li("Réplicas por combinación: ", strong(datos_experimentales$num_replicas)),
        tags$li("S/N mínimo: ", strong(sprintf("%.2f", sn_min))),
        tags$li("S/N máximo: ", strong(sprintf("%.2f", sn_max))),
        tags$li("S/N promedio: ", strong(sprintf("%.2f", sn_mean))),
        tags$li("Rango S/N: ", strong(sprintf("%.2f", sn_max - sn_min)))
      )
    )
  })
  
    # Conclusiones
  output$conclusiones_texto <- renderUI({
    req(condiciones_optimas_calc())
    req(efectos_principales())
    
    optimos <- condiciones_optimas_calc()
    df_efectos <- efectos_principales()
    
    rangos <- df_efectos %>%
      group_by(Factor) %>%
      summarise(rango = max(SN_mean) - min(SN_mean), .groups = 'drop') %>%
      arrange(desc(rango))
    
    factor_principal <- rangos$Factor[1]
    rango_principal <- rangos$rango[1]
    
    tipo_texto <- switch(input$tipo_sn,
                        "menor" = "minimizar la respuesta",
                        "mayor" = "maximizar la respuesta",
                        "nominal" = "alcanzar un valor nominal óptimo")
    
    # Calcular el S/N esperado en condiciones óptimas
    sn_total_optimo <- sum(sapply(optimos, function(x) x$sn_optimo))
    sn_promedio_global <- mean(df_efectos$SN_mean)
    n_factores <- length(optimos)
    sn_esperado <- sn_total_optimo - (n_factores - 1) * sn_promedio_global
    
    # Calcular interpolación para factores numéricos CON MÁS DETALLE
    interpolaciones <- list()
    for (nombre_factor in names(optimos)) {
      opt <- optimos[[nombre_factor]]
      niveles_num <- suppressWarnings(as.numeric(opt$todos_niveles))
      
      if (!any(is.na(niveles_num)) && length(niveles_num) >= 3) {
        # Si los niveles son numéricos, hacer interpolación cuadrática
        modelo_spline <- tryCatch({
          smooth.spline(niveles_num, opt$todos_sn, df = 3)
        }, error = function(e) NULL)
        
        if (!is.null(modelo_spline)) {
          # Predecir en puntos finos
          x_pred <- seq(min(niveles_num), max(niveles_num), length.out = 200)
          y_pred <- predict(modelo_spline, x_pred)$y
          
          # Encontrar el máximo
          idx_max <- which.max(y_pred)
          nivel_interpolado <- x_pred[idx_max]
          sn_interpolado <- y_pred[idx_max]
          
          # Calcular mejora sobre el mejor nivel probado
          mejora_sn <- sn_interpolado - opt$sn_optimo
          mejora_porcentaje <- abs(mejora_sn / opt$sn_optimo) * 100
          
          interpolaciones[[nombre_factor]] <- list(
            nivel = round(nivel_interpolado, 3),
            sn = round(sn_interpolado, 2),
            nivel_original = opt$nivel_optimo,
            sn_original = opt$sn_optimo,
            mejora = round(mejora_sn, 3),
            mejora_pct = round(mejora_porcentaje, 2)
          )
        }
      }
    }
    
    tagList(
      h4("Conclusiones del Análisis Taguchi:"),
      
      # NUEVA SECCIÓN: Explicación de efectos
      div(
        class = "alert alert-info",
        style = "background-color: #E3F2FD; border-left: 4px solid #2196F3;",
        h5(icon("info-circle"), strong(" ¿Cómo se calculan los efectos?")),
        p("El efecto de cada factor se calcula como el rango de los promedios S/N en sus diferentes niveles. Un rango mayor indica mayor influencia en la respuesta."),
        p(strong("Fórmula:"), " Efecto = max(S/N promedio) - min(S/N promedio)"),
        tags$ul(
          tags$li("Se agrupan los experimentos por nivel del factor"),
          tags$li("Se calcula el promedio S/N para cada nivel"),
          tags$li("El rango (diferencia entre máximo y mínimo) es la magnitud del efecto"),
          tags$li("Mayor rango = Mayor influencia en la variable de respuesta")
        )
      ),
      
      tags$ol(
        tags$li(
          strong("Objetivo: "),
          sprintf("Análisis realizado con criterio '%s es mejor' para %s.",
                  ifelse(input$tipo_sn == "menor", "Menor",
                        ifelse(input$tipo_sn == "mayor", "Mayor", "Nominal")),
                  tipo_texto)
        ),
        
        tags$li(
          strong("Factor más influyente: "),
          span(style = "color: #D32F2F; font-size: 18px; font-weight: bold;", factor_principal),
          sprintf(" (efecto = %.3f)", rango_principal),
          tags$ul(
            tags$li(sprintf("Este factor explica %.1f%% de la variación total observada", 
                           (rango_principal / sum(rangos$rango)) * 100)),
            tags$li("Es el factor prioritario para optimización")
          )
        ),
        
        tags$li(
          strong("Efectos de todos los factores:"),
          tags$table(
            class = "table table-striped table-hover",
            style = "margin-top: 10px;",
            tags$thead(
              tags$tr(
                tags$th("Factor"),
                tags$th("Efecto (rango S/N)"),
                tags$th("Influencia relativa"),
                tags$th("Interpretación")
              )
            ),
            tags$tbody(
              lapply(1:nrow(rangos), function(i) {
                factor_name <- rangos$Factor[i]
                rango_val <- rangos$rango[i]
                influencia <- (rango_val / sum(rangos$rango)) * 100
                
                interpretacion <- if (i == 1) {
                  "Más influyente - Prioridad alta"
                } else if (influencia > 20) {
                  "Moderadamente influyente"
                } else {
                  "Menos influyente"
                }
                
                tags$tr(
                  tags$td(strong(factor_name)),
                  tags$td(sprintf("%.3f", rango_val)),
                  tags$td(
                    div(
                      style = sprintf("background: linear-gradient(to right, #4CAF50 %.1f%%, #E0E0E0 %.1f%%); 
                                      padding: 5px; border-radius: 3px; text-align: center;",
                                      influencia, influencia),
                      sprintf("%.1f%%", influencia)
                    )
                  ),
                  tags$td(interpretacion)
                )
              })
            )
          )
        ),
        
        tags$li(
          strong("Mejores niveles probados de cada factor: "),
          tags$ul(
            lapply(names(optimos), function(nombre) {
              opt <- optimos[[nombre]]
              tags$li(
                sprintf("%s = ", opt$factor),
                span(style = "color: #00703C; font-weight: bold; font-size: 16px;", opt$nivel_optimo),
                sprintf(" (S/N = %.2f)", opt$sn_optimo)
              )
            })
          )
        ),
        
        # SECCIÓN MEJORADA: Interpolaciones más destacadas
        if (length(interpolaciones) > 0) {
          tags$li(
            strong("🎯 VALORES ÓPTIMOS INTERPOLADOS (Recomendación principal):"),
            div(
              class = "alert alert-success",
              style = "margin-top: 10px; background-color: #E8F5E9; border-left: 4px solid #4CAF50;",
              p(strong("La interpolación cuadrática sugiere que los valores óptimos reales están en:")),
              tags$ul(
                style = "font-size: 16px; line-height: 2;",
                lapply(names(interpolaciones), function(nombre) {
                  interp <- interpolaciones[[nombre]]
                  tags$li(
                    strong(nombre, " ≈ "),
                    span(style = "color: #1565C0; font-weight: bold; font-size: 20px; background-color: #BBDEFB; padding: 5px 10px; border-radius: 5px;", 
                         sprintf("%.3f", interp$nivel)),
                    sprintf(" (S/N estimado = %.2f dB)", interp$sn),
                    tags$br(),
                    span(style = "color: #666; font-size: 14px;",
                         sprintf("Mejora de %.3f dB (%.2f%%) sobre el mejor nivel probado (%s)", 
                                interp$mejora, interp$mejora_pct, interp$nivel_original)),
                    tags$br(),
                    span(style = "color: #2E7D32; font-size: 13px; font-style: italic;",
                         "💡 Este es el valor recomendado para experimentos de confirmación")
                  )
                })
              ),
              p(
                style = "margin-top: 10px; font-size: 13px; color: #555;",
                strong("Nota técnica:"), " Los valores interpolados se calculan mediante spline cúbico suavizado sobre los puntos experimentales. ",
                "Representan el máximo de la función suavizada y pueden ofrecer mejor rendimiento que los niveles probados."
              )
            )
          )
        },
        
        tags$li(
          strong("S/N esperado en condiciones óptimas:"),
          div(
            style = "margin-top: 10px; padding: 15px; background-color: #FFF3E0; border-left: 4px solid #FF9800; border-radius: 5px;",
            if (length(interpolaciones) > 0) {
              tags$div(
                p(strong("Con niveles interpolados (recomendado):")),
                p(
                  style = "font-size: 24px; color: #1565C0; font-weight: bold; margin: 10px 0;",
                  sprintf("%.2f dB", sn_esperado + sum(sapply(interpolaciones, function(x) x$mejora)))
                )
              )
            },
            tags$div(
              p(strong("Con niveles probados:")),
              p(
                style = "font-size: 20px; color: #00703C; font-weight: bold; margin: 10px 0;",
                sprintf("%.2f dB", sn_esperado)
              )
            ),
            p(
              style = "font-size: 12px; color: #666; margin-top: 10px;",
              "Calculado usando el modelo aditivo de Taguchi: S/N = Σ(efectos óptimos) - (n-1) × promedio global"
            )
          )
        ),
        
        tags$li(
          strong("Recomendaciones de acción:"),
          tags$ol(
            style = "margin-top: 10px;",
            tags$li(
              strong("Prioridad 1: "),
              if (length(interpolaciones) > 0) {
                sprintf("Realizar experimentos de confirmación con los VALORES INTERPOLADOS mostrados arriba")
              } else {
                "Realizar experimentos de confirmación con los mejores niveles identificados"
              }
            ),
            tags$li(
              strong("Prioridad 2: "),
              sprintf("Optimizar '%s' con especial atención (mayor influencia: %.1f%%)",
                     factor_principal,
                     (rango_principal / sum(rangos$rango)) * 100)
            ),
            if (length(interpolaciones) > 0) {
              tags$li(
                strong("Prioridad 3: "),
                "Si los valores interpolados no se pueden probar exactamente, usar los niveles probados más cercanos"
              )
            },
            tags$li(
              strong("Prioridad 4: "),
              "Validar que no existan interacciones significativas entre factores (revisar ANOVA)"
            ),
            tags$li(
              strong("Prioridad 5: "),
              "Documentar los resultados de los experimentos de confirmación"
            )
          )
        )
      )
    )
  })

  
  # Descargar reporte (placeholder)
  output$descargar_reporte <- downloadHandler(
    filename = function() {
      paste0("reporte_taguchi_", Sys.Date(), ".html")
    },
    content = function(file) {
      req(datos_con_sn())
      req(efectos_principales())
      req(condiciones_optimas_calc())
      
      # Obtener datos
      df <- datos_con_sn()
      df_efectos <- efectos_principales()
      optimos <- condiciones_optimas_calc()
      
      # Calcular estadísticas
      n_experimentos <- nrow(df)
      n_factores <- length(datos_experimentales$columnas_factores)
      sn_min <- min(df$SN_ratio, na.rm = TRUE)
      sn_max <- max(df$SN_ratio, na.rm = TRUE)
      sn_mean <- mean(df$SN_ratio, na.rm = TRUE)
      
      # Calcular rangos
      rangos <- df_efectos %>%
        group_by(Factor) %>%
        summarise(rango = max(SN_mean) - min(SN_mean), .groups = 'drop') %>%
        arrange(desc(rango))
      
      factor_principal <- rangos$Factor[1]
      rango_principal <- rangos$rango[1]
      
      # S/N esperado
      sn_total_optimo <- sum(sapply(optimos, function(x) x$sn_optimo))
      sn_promedio_global <- mean(df_efectos$SN_mean)
      sn_esperado <- sn_total_optimo - (n_factores - 1) * sn_promedio_global
      
      # Calcular interpolaciones
      interpolaciones <- list()
      for (nombre_factor in names(optimos)) {
        opt <- optimos[[nombre_factor]]
        niveles_num <- suppressWarnings(as.numeric(opt$todos_niveles))
        
        if (!any(is.na(niveles_num)) && length(niveles_num) >= 3) {
          modelo_spline <- tryCatch({
            smooth.spline(niveles_num, opt$todos_sn, df = 3)
          }, error = function(e) NULL)
          
          if (!is.null(modelo_spline)) {
            x_pred <- seq(min(niveles_num), max(niveles_num), length.out = 100)
            y_pred <- predict(modelo_spline, x_pred)$y
            idx_max <- which.max(y_pred)
            
            interpolaciones[[nombre_factor]] <- list(
              nivel = round(x_pred[idx_max], 2),
              sn = round(y_pred[idx_max], 2)
            )
          }
        }
      }
      
      # Tipo de análisis
      tipo_texto <- switch(input$tipo_sn,
                          "menor" = "Menor es mejor",
                          "mayor" = "Mayor es mejor",
                          "nominal" = "Nominal es mejor")
      
      # Generar HTML
      html_content <- paste0('
<!DOCTYPE html>
<html lang="es">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Reporte de Análisis Taguchi</title>
    <style>
        body {
            font-family: Arial, sans-serif;
            max-width: 1200px;
            margin: 0 auto;
            padding: 20px;
            background-color: #f5f5f5;
        }
        .header {
            background: linear-gradient(135deg, #00703C, #6BAA3E);
            color: white;
            padding: 30px;
            border-radius: 10px;
            text-align: center;
            margin-bottom: 30px;
        }
        .section {
            background: white;
            padding: 25px;
            margin-bottom: 20px;
            border-radius: 8px;
            box-shadow: 0 2px 5px rgba(0,0,0,0.1);
        }
        h1 { margin: 0; font-size: 32px; }
        h2 { color: #00703C; border-bottom: 3px solid #6BAA3E; padding-bottom: 10px; }
        h3 { color: #00944C; }
        table {
            width: 100%;
            border-collapse: collapse;
            margin: 15px 0;
        }
        th, td {
            padding: 12px;
            text-align: left;
            border-bottom: 1px solid #ddd;
        }
        th {
            background-color: #00703C;
            color: white;
        }
        tr:hover { background-color: #f5f5f5; }
        .highlight {
            background-color: #E8F5E9;
            padding: 15px;
            border-left: 4px solid #4CAF50;
            margin: 15px 0;
        }
        .optimal-value {
            color: #00703C;
            font-weight: bold;
            font-size: 18px;
        }
        .interpolated-value {
            color: #0066CC;
            font-weight: bold;
            font-size: 16px;
        }
        .stat-box {
            display: inline-block;
            background: #E3F2FD;
            padding: 15px 25px;
            margin: 10px;
            border-radius: 5px;
            text-align: center;
        }
        .stat-label {
            color: #1976D2;
            font-size: 12px;
            text-transform: uppercase;
        }
        .stat-value {
            color: #00703C;
            font-size: 24px;
            font-weight: bold;
        }
        ul { line-height: 1.8; }
        .footer {
            text-align: center;
            color: #666;
            margin-top: 40px;
            padding-top: 20px;
            border-top: 2px solid #ddd;
        }
    </style>
</head>
<body>
    <div class="header">
        <h1>📊 Reporte de Análisis Taguchi</h1>
        <p style="font-size: 18px; margin: 10px 0 0 0;">Generado el ', format(Sys.Date(), "%d de %B de %Y"), '</p>
    </div>
    
    <div class="section">
        <h2>🎯 Objetivo del Análisis</h2>
        <div class="highlight">
            <strong>Criterio aplicado:</strong> ', tipo_texto, '<br>
            <strong>Número de experimentos:</strong> ', n_experimentos, '<br>
            <strong>Factores analizados:</strong> ', n_factores, '<br>
            <strong>Réplicas por combinación:</strong> ', datos_experimentales$num_replicas, '
        </div>
    </div>
    
    <div class="section">
        <h2>📈 Estadísticas Generales</h2>
        <div style="text-align: center;">
            <div class="stat-box">
                <div class="stat-label">S/N Mínimo</div>
                <div class="stat-value">', sprintf("%.2f", sn_min), '</div>
            </div>
            <div class="stat-box">
                <div class="stat-label">S/N Promedio</div>
                <div class="stat-value">', sprintf("%.2f", sn_mean), '</div>
            </div>
            <div class="stat-box">
                <div class="stat-label">S/N Máximo</div>
                <div class="stat-value">', sprintf("%.2f", sn_max), '</div>
            </div>
            <div class="stat-box">
                <div class="stat-label">Rango S/N</div>
                <div class="stat-value">', sprintf("%.2f", sn_max - sn_min), '</div>
            </div>
        </div>
    </div>
    
    <div class="section">
        <h2>⭐ Factor Más Influyente</h2>
        <div class="highlight">
            <h3>', factor_principal, '</h3>
            <p><strong>Rango S/N:</strong> <span class="optimal-value">', sprintf("%.2f", rango_principal), '</span></p>
            <p>Este factor tiene el mayor impacto en la variable de respuesta.</p>
        </div>
    </div>
    
    <div class="section">
        <h2>🎖️ Condiciones Óptimas</h2>
        <table>
            <thead>
                <tr>
                    <th>Factor</th>
                    <th>Nivel Óptimo</th>
                    <th>S/N</th>
                </tr>
            </thead>
            <tbody>',
        paste(sapply(names(optimos), function(nombre) {
          opt <- optimos[[nombre]]
          paste0('
                <tr>
                    <td><strong>', opt$factor, '</strong></td>
                    <td><span class="optimal-value">', opt$nivel_optimo, '</span></td>
                    <td>', sprintf("%.2f", opt$sn_optimo), '</td>
                </tr>')
        }), collapse = ''),
        '
            </tbody>
        </table>
    </div>',
    if (length(interpolaciones) > 0) {
      paste0('
    <div class="section">
        <h2>🔍 Valores Interpolados (Puntos Máximos Estimados)</h2>
        <p style="color: #666; font-style: italic;">Estos valores fueron calculados mediante interpolación cuadrática y representan estimaciones del punto óptimo.</p>
        <table>
            <thead>
                <tr>
                    <th>Factor</th>
                    <th>Valor Interpolado</th>
                    <th>S/N Estimado</th>
                </tr>
            </thead>
            <tbody>',
        paste(sapply(names(interpolaciones), function(nombre) {
          interp <- interpolaciones[[nombre]]
          paste0('
                <tr>
                    <td><strong>', nombre, '</strong></td>
                    <td><span class="interpolated-value">', sprintf("%.2f", interp$nivel), '</span></td>
                    <td>', sprintf("%.2f", interp$sn), '</td>
                </tr>')
        }), collapse = ''),
        '
            </tbody>
        </table>
    </div>')
    } else { '' },
    '
    <div class="section">
        <h2>📊 Efectos Principales de Factores</h2>
        <table>
            <thead>
                <tr>
                    <th>Factor</th>
                    <th>Rango S/N</th>
                    <th>Influencia</th>
                </tr>
            </thead>
            <tbody>',
        paste(sapply(1:nrow(rangos), function(i) {
          factor_name <- rangos$Factor[i]
          rango_val <- rangos$rango[i]
          porcentaje <- (rango_val / sum(rangos$rango)) * 100
          paste0('
                <tr>
                    <td><strong>', factor_name, '</strong></td>
                    <td>', sprintf("%.2f", rango_val), '</td>
                    <td>
                        <div style="background: #E8F5E9; width: ', porcentaje, '%; padding: 5px; border-radius: 3px;">
                            ', sprintf("%.1f%%", porcentaje), '
                        </div>
                    </td>
                </tr>')
        }), collapse = ''),
        '
            </tbody>
        </table>
    </div>
    
    <div class="section">
        <h2>🎯 S/N Esperado en Condiciones Óptimas</h2>
        <div class="highlight">
            <h3 style="text-align: center; font-size: 32px; color: #00703C; margin: 0;">
                ', sprintf("%.2f dB", sn_esperado), '
            </h3>
            <p style="text-align: center; color: #666; margin-top: 10px;">
                Estimación basada en el modelo aditivo de Taguchi
            </p>
        </div>
    </div>
    
    <div class="section">
        <h2>💡 Conclusiones y Recomendaciones</h2>
        <h3>Conclusiones:</h3>
        <ul>
            <li>El factor <strong>', factor_principal, '</strong> es el más influyente con un rango S/N de <strong>', sprintf("%.2f", rango_principal), '</strong></li>
            <li>Se espera un S/N de <strong>', sprintf("%.2f dB", sn_esperado), '</strong> en las condiciones óptimas identificadas</li>
            <li>El diseño Taguchi permitió reducir significativamente el número de experimentos necesarios</li>',
        if (length(interpolaciones) > 0) {
          paste0('
            <li>Se identificaron <strong>', length(interpolaciones), '</strong> puntos óptimos interpolados que podrían mejorar los resultados</li>')
        } else { '' },
        '
        </ul>
        
        <h3>Recomendaciones:</h3>
        <ul>
            <li>✅ Realizar experimentos de confirmación con las condiciones óptimas identificadas</li>
            <li>✅ Enfocar esfuerzos en optimizar <strong>', factor_principal, '</strong> por su alta influencia</li>',
        if (length(interpolaciones) > 0) {
          '
            <li>✅ Considerar probar los valores interpolados para factores numéricos</li>'
        } else { '' },
        '
            <li>✅ Validar que el modelo aditivo es apropiado (verificar ausencia de interacciones significativas)</li>
            <li>✅ Documentar los resultados de los experimentos de confirmación</li>
        </ul>
    </div>
    
    <div class="section">
        <h2>📋 Datos Experimentales Completos</h2>
        <p>Total de experimentos: <strong>', n_experimentos, '</strong></p>
        <table>
            <thead>
                <tr>',
        paste(sapply(names(df), function(col) paste0('
                    <th>', col, '</th>')), collapse = ''),
        '
                </tr>
            </thead>
            <tbody>',
        paste(apply(df, 1, function(row) {
          paste0('
                <tr>',
            paste(sapply(row, function(val) paste0('
                    <td>', val, '</td>')), collapse = ''),
            '
                </tr>')
        }), collapse = ''),
        '
            </tbody>
        </table>
    </div>
    
    <div class="footer">
        <p><strong>Reporte generado automáticamente por Análisis Taguchi App</strong></p>
        <p><strong>Desarrollado por Diana Marcela Brito Hoyos</strong></p>
        <p>Fecha: ', format(Sys.time(), "%d/%m/%Y %H:%M:%S"), '</p>
    </div>
</body>
</html>
')
      
      # Escribir el archivo
      writeLines(html_content, file, useBytes = TRUE)
    }
  )
}

# Ejecutar aplicación
shinyApp(ui = ui, server = server)
