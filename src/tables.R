## Gravação das tabelas em CSV e em LaTeX, nos ambientes table e quadro do templufla.

TABLE_CONFIG <- new.env(parent = emptyenv())

configure_tables <- function(tables_dir) {
  dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
  TABLE_CONFIG$dir <- tables_dir
  TABLE_CONFIG$total <- 0
  invisible(tables_dir)
}

escape_latex <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- gsub("\\", "\\textbackslash{}", x, fixed = TRUE)
  for (symbol in c("&", "%", "$", "#", "_", "{", "}")) {
    x <- gsub(symbol, paste0("\\", symbol), x, fixed = TRUE)
  }
  x <- gsub("~", "\\textasciitilde{}", x, fixed = TRUE)
  gsub("^", "\\textasciicircum{}", x, fixed = TRUE)
}

format_number <- function(x, digits = 4) {
  out <- character(length(x))
  finite <- is.finite(x)
  out[!finite] <- ifelse(is.na(x[!finite]), "-",
                         ifelse(x[!finite] > 0, "$+\\infty$", "$-\\infty$"))
  if (any(finite)) {
    values <- x[finite]
    if (max(abs(values)) >= 1e5) {
      out[finite] <- gsub(".", ",", formatC(values, format = "e", digits = 2),
                          fixed = TRUE)
    } else {
      d <- if (all(abs(values - round(values)) < 1e-9)) 0 else digits
      out[finite] <- formatC(values, format = "f", digits = d,
                             big.mark = ".", decimal.mark = ",")
    }
  }
  out
}

latex_cells <- function(data, digits) {
  for (col in names(data)) {
    data[[col]] <- if (is.numeric(data[[col]])) {
      format_number(data[[col]], digits)
    } else {
      escape_latex(data[[col]])
    }
  }
  data
}

table_header <- function(labels, with_rule) {
  n <- length(labels)
  cells <- if (with_rule && n > 1) {
    ifelse(seq_len(n) < n, paste0("\\linhadir{\\bf ", labels, "}"),
           paste0("\\bf ", labels))
  } else {
    paste0("\\bf ", labels)
  }
  paste0("\t\t", paste(cells, collapse = " & "), " \\\\")
}

save_table <- function(data, name, caption, column_labels = NULL,
                       align = NULL, digits = 4, type = "table",
                       size = NULL, source_note = "Elaborado pelo autor.") {
  utils::write.csv(data, file.path(TABLE_CONFIG$dir, paste0(name, ".csv")),
                   row.names = FALSE, fileEncoding = "UTF-8")

  if (is.null(column_labels)) column_labels <- names(data)
  if (is.null(align)) {
    align <- ifelse(vapply(data, is.numeric, logical(1)), "r", "l")
  }
  label <- paste0(if (type == "quadro") "quad:" else "tab:", gsub("-", "_", name))

  body <- apply(latex_cells(data, digits), 1, function(row) {
    paste0("\t\t", paste(row, collapse = " & "), " \\\\")
  })

  if (type == "quadro") {
    lines <- c(
      "\\begin{quadro}[!htb]",
      "\t\\centering",
      paste0("\t\\caption{", caption, "}"),
      paste0("\t\\label{", label, "}"),
      if (!is.null(size)) paste0("\t", size),
      paste0("\t\\begin{tabular}{|", paste(align, collapse = "|"), "|}"),
      "\t\t\\hline",
      table_header(escape_latex(column_labels), with_rule = FALSE),
      "\t\t\\hline",
      paste0(body, "\n\t\t\\hline"),
      "\t\\end{tabular}",
      paste0("\t\\fonte{", source_note, "}"),
      "\\end{quadro}"
    )
  } else {
    lines <- c(
      "\\begin{table}[!htb]",
      "\t\\centering",
      paste0("\t\\caption{", caption, "}"),
      paste0("\t\\label{", label, "}"),
      if (!is.null(size)) paste0("\t", size),
      paste0("\t\\begin{tabular}{", paste(align, collapse = " "), "}"),
      "\t\t\\hline",
      table_header(escape_latex(column_labels), with_rule = TRUE),
      "\t\t\\hline",
      body,
      "\t\t\\hline",
      "\t\\end{tabular}",
      "\t\\vspace{0.3cm}",
      paste0("\t\\fonte{", source_note, "}"),
      "\\end{table}"
    )
  }

  writeLines(lines, file.path(TABLE_CONFIG$dir, paste0(name, ".tex")), useBytes = TRUE)
  TABLE_CONFIG$total <- TABLE_CONFIG$total + 1
  cat("  tabela ", name, "\n", sep = "")
  invisible(name)
}
