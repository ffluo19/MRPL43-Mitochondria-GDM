#!/usr/bin/env Rscript

files <- list.files(
  "code",
  pattern = "[.]R$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(files) == 0L) {
  stop("No R source files found.")
}

for (file in files) {
  tryCatch(
    parse(file = file),
    error = function(error) {
      stop(file, ": ", conditionMessage(error), call. = FALSE)
    }
  )
  cat("OK:", file, "\n")
}
