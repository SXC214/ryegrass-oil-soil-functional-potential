# Rehash the listed files after an intentional release edit. Review changes first.
# To include new files, explicitly append their relative paths to the command.
if (!file.exists("MANIFEST.tsv")) stop("Run this command from the repository root.")
paths <- read.delim("MANIFEST.tsv",quote="",colClasses="character")$path
paths <- sort(unique(c(paths, commandArgs(trailingOnly=TRUE))),method="radix")
stopifnot(all(file.exists(paths)),!any(dir.exists(paths)),!any(grepl("(^/|:|\\\\|[.][.]|^MANIFEST[.]tsv$|[.](fq|fastq|fa|fasta|fna|sra|bam|sam|cram)([.]gz)?$|local_paths|fastq_manifest|sequence_archive|reads_for_archive|(verify|stage)_reads[.]R)",paths)))
sha <- vapply(paths,function(z) digest::digest(z,file=TRUE,algo="sha256",serialize=FALSE),
              character(1),USE.NAMES=FALSE)
write.table(data.frame(path=paths,bytes=file.size(paths),sha256=sha),
            "MANIFEST.tsv",sep="\t",row.names=FALSE,quote=FALSE,fileEncoding="UTF-8")
message(length(paths)," entries. Run verify.R and review the manifest changes.")
