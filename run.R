# Check the processed data, then rebuild Table 1 and all figures.
if (!file.exists("MANIFEST.tsv") || !file.exists("figures/render_all.R"))
  stop("Run this script from the repository root.")
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
  Sys.setenv(LC_ALL = "en_US.UTF-8", LANG = "en_US.UTF-8")
}
exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
for (script in c("verify.R", "figures/render_all.R")) {
  status <- system2(exe, c("--vanilla", script))
  if (status != 0L) stop("Failed to run ", script)
}
