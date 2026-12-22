# Run inside the repository root. Reuses the archived estimates and tables.
if (.Platform$OS.type=="windows") {
  invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
  Sys.setenv(LC_ALL="en_US.UTF-8",LANG="en_US.UTF-8")
}
stopifnot(file.exists("figures/render_all.R"),capabilities("cairo"))
required <- c("digest","data.table","readxl","ggplot2","dplyr","tidyr","patchwork","openxlsx",
              "ragg","scales","cowplot","ggrepel","igraph")
absent <- required[!vapply(required,requireNamespace,logical(1),quietly=TRUE)]
if(length(absent)) stop("Missing R packages: ",paste(absent,collapse=", "))
exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
run <- function(script,params=character()) {
  message("Rendering with ",script)
  if (system2(exe,c("--vanilla",script,params))!=0L) stop("Error in ",script)
}
for (name in c("supplement_data","figure1","figures2_to_4","figure5","figuresS1_S3","figureS2",
               "figureS4","figureS6","figureS7")) run(paste0("figures/",name,".R"))
run("sources/supplementary_data/redraw_FigureS5.R","generated/FigureS5")
for (ext in c(".png",".pdf")) {
  ok <- file.copy(paste0("generated/FigureS5/FigureS5_redraw",ext),
                  paste0("generated/figures/FigureS5",ext),overwrite=TRUE)
  stopifnot(ok)
}
v <- read.delim("metadata/figure_reference.tsv",colClasses="character")
stopifnot(nrow(v)==12L, !anyDuplicated(v$filename))
p <- file.path("generated","figures",v$filename)
stopifnot(all(file.exists(p)),all(file.exists(sub("[.]png$",".pdf",p))))
v$rendered_sha256 <- vapply(p,function(f) digest::digest(f,file=TRUE,algo="sha256",serialize=FALSE),
                             character(1),USE.NAMES=FALSE)
v$identical_png <- v$rendered_sha256==v$reference_sha256
write.table(v,"generated/qa/rendered_png.tsv",sep="\t",row.names=FALSE,quote=FALSE)
message("Rendered 12 PNG and PDF pairs. ",sum(v$identical_png)," of 12 PNG files match the reference hashes.")
if(any(!v$identical_png)) message("Check plots, fonts, graphics device and software versions for ",
                                 paste(v$filename[!v$identical_png],collapse=", "))
