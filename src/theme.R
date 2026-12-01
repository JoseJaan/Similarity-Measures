## Tema, paletas e gravação das figuras, para impressão em PDF vetorial sobre fundo branco.

suppressPackageStartupMessages({
  library(ggplot2)
})

FAMILY_COLORS <- c(
  "Coocorrência" = "#2a78d6",
  "Casamento" = "#eb6834",
  "Inclusiva" = "#1baf7a",
  "Correlação" = "#4a3aa7",
  "Informação" = "#c2298a",
  "Sem classificação" = "#898781"
)

INK_PRIMARY <- "#0b0b0b"
INK_SECONDARY <- "#52514e"
INK_SOFT <- "#898781"
GRID <- "#e1e0d9"
AXIS <- "#c3c2b7"
BACKGROUND <- "#ffffff"

SEQUENTIAL_RAMP <- c("#cde2fb", "#b7d3f6", "#9ec5f4", "#86b6ef", "#6da7ec",
                     "#5598e7", "#3987e5", "#2a78d6", "#256abf", "#1c5cab",
                     "#184f95", "#104281", "#0d366b")

NEGATIVE_POLE <- "#a92c2c"
MIDPOINT <- "#f0efec"
POSITIVE_POLE <- "#184f95"

theme_project <- function(base_size = 10) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(colour = INK_PRIMARY),
      plot.title = element_text(size = base_size * 1.1, face = "plain",
                                colour = INK_PRIMARY, margin = margin(b = 4)),
      plot.subtitle = element_text(size = base_size * 0.9, colour = INK_SECONDARY,
                                   margin = margin(b = 8)),
      plot.caption = element_text(size = base_size * 0.75, colour = INK_SOFT,
                                  hjust = 0, margin = margin(t = 8)),
      axis.title = element_text(size = base_size * 0.9, colour = INK_SECONDARY),
      axis.text = element_text(size = base_size * 0.8, colour = INK_SECONDARY),
      axis.line = element_line(colour = AXIS, linewidth = 0.3),
      axis.ticks = element_line(colour = AXIS, linewidth = 0.3),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = BACKGROUND, colour = NA),
      plot.background = element_rect(fill = BACKGROUND, colour = NA),
      strip.text = element_text(size = base_size * 0.8, colour = INK_PRIMARY,
                                margin = margin(2, 2, 2, 2)),
      strip.background = element_blank(),
      legend.title = element_text(size = base_size * 0.8, colour = INK_SECONDARY),
      legend.text = element_text(size = base_size * 0.8, colour = INK_SECONDARY),
      legend.key.height = unit(0.4, "cm"),
      legend.key.width = unit(0.6, "cm"),
      plot.margin = margin(4, 6, 8, 4)
    )
}

scale_family <- function(type = "fill", ...) {
  if (type == "fill") {
    scale_fill_manual(values = FAMILY_COLORS, name = "Família", drop = TRUE, ...)
  } else {
    scale_colour_manual(values = FAMILY_COLORS, name = "Família", drop = TRUE, ...)
  }
}

scale_sequential <- function(name, ...) {
  scale_fill_gradientn(colours = SEQUENTIAL_RAMP, name = name,
                       labels = decimal_label(2), ...)
}

scale_diverging <- function(name, limits = c(-1, 1), ...) {
  scale_fill_gradient2(low = NEGATIVE_POLE, mid = MIDPOINT, high = POSITIVE_POLE,
                       midpoint = 0, limits = limits, name = name,
                       labels = decimal_label(1), na.value = "#eaeae6", ...)
}

## Texto sobre célula pintada: tinta escura em célula clara, branco em célula escura.
ink_on <- function(intensity, cut = 0.62) {
  ifelse(!is.finite(intensity) | intensity < cut, INK_PRIMARY, "#ffffff")
}

decimal_label <- function(digits = 2) {
  function(v) formatC(v, format = "f", digits = digits, decimal.mark = ",")
}

compact_label <- function(v) {
  formatC(v, format = "fg", digits = 3, decimal.mark = ",")
}

## O destino das figuras. Vem pronto de config.R, então nenhuma função precisa de
## configuração prévia para ser chamada do console.
OUTPUT <- new.env(parent = emptyenv())
OUTPUT$total <- 0

## `overleaf_dir` vazio, ou inexistente, desliga o espelhamento das figuras.
configure_output <- function(figures_dir = FIGURES_DIR, overleaf_dir = OVERLEAF_IMGS_DIR) {
  OUTPUT$figures <- figures_dir
  OUTPUT$overleaf <- if (nzchar(overleaf_dir) && dir.exists(overleaf_dir)) {
    overleaf_dir
  } else {
    NULL
  }
  OUTPUT$total <- 0
  invisible(OUTPUT)
}

## Grava a figura em PDF. Só é chamada quando se quer o arquivo: as funções plot_*
## devolvem o objeto e não escrevem nada por conta própria.
save_figure <- function(p, name, width_cm = 15, height_cm = 9) {
  if (is.null(OUTPUT$figures)) configure_output()
  dir.create(OUTPUT$figures, recursive = TRUE, showWarnings = FALSE)

  ## Sem a quebra manual o rodapé é cortado na borda direita do PDF.
  caption <- p$labels$caption
  if (!is.null(caption) && is.character(caption) && nzchar(caption)) {
    p <- p + labs(caption = paste(strwrap(caption, width = max(40, floor(width_cm * 7.2))),
                                  collapse = "\n"))
  }

  path <- file.path(OUTPUT$figures, paste0(name, ".pdf"))
  device <- if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf
  ggsave(path, plot = p, width = width_cm, height = height_cm, units = "cm",
         device = device)
  if (!is.null(OUTPUT$overleaf)) {
    file.copy(path, file.path(OUTPUT$overleaf, basename(path)), overwrite = TRUE)
  }

  OUTPUT$total <- OUTPUT$total + 1
  cat("  figura ", name, "\n", sep = "")
  invisible(path)
}
