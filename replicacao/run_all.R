options(stringsAsFactors = FALSE)

script_directory <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (!length(f)) return(normalizePath(getwd()))
  normalizePath(dirname(sub("^--file=", "", f[[1L]])))
}

root <- script_directory()
full_estimation <- identical(Sys.getenv("RUN_FULL_ESTIMATION", unset = "0"), "1")
Sys.setenv(FISCAL_PACKAGE_ROOT = root)

if (full_estimation) {
  message("Executando o baseline completo de 0,01%...")
  Sys.setenv(FISCAL_G_SHARE = "0.0001",
             FISCAL_RESULT_NAME = "baseline_001_reproduzido")
  source(file.path(root, "codigo", "01_estimar_modelo.R"), chdir = TRUE)
} else {
  message("Usando resultados precomputados. Para reestimar, defina RUN_FULL_ESTIMATION=1.")
}

message("Gerando as figuras do artigo...")
source(file.path(root, "codigo", "02_gerar_figuras.R"), chdir = TRUE)
message("Concluido. Saida: ", file.path(root, "resultados"))
