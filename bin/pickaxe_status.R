#!/usr/bin/env Rscript

# Summarize the progress of a batch of pickaxe samples. Run it from the folder where pickaxe.pl was run.
# Writes a TSV and an XLSX with one row per sample, in the same order as the input samples.
# Long subx and annotater_config values are shown as labels, which assets/status_labels.tsv defines.
#
# Usage: pickaxe_status.R [--aidfile SAMPLEFILE] [--outfile OUTFILE] [--verbose]
#        head -n 20 aids.txt | pickaxe_status.R


#### Options ###############################################
pacman::p_load(optparse)   # load other libraries after option parsing so there is less delay on command line.
pdf(NULL)

option_list = list(

  # character
  make_option(c("-a", "--aidfile"), type = "character", default = NULL,
              help = "File with one sample per line [default: samples piped to stdin, else aid.txt]"),
  make_option(c("-o", "--outfile"), type = "character", default = "pickaxe_status.tsv",
              help = "Status outfile; an .xlsx with the same basename is also written [default: %default]"),

  # logical
  make_option(c("-v", "--verbose"), action = "store_true", default = FALSE,
              help = "Add the flagstat column: samtools flagstat ran (BAM input only) [default: %default]")
)
optparser = OptionParser(option_list = option_list)
opts = parse_args(optparser)

aidfile = opts$aidfile
if (is.null(aidfile)) {
  if (system("test -p /dev/stdin") == 0) {
    aidfile = "stdin"    # file("stdin") is the standard input of the script
  } else {
    aidfile = "aid.txt"
  }
}
if (aidfile != "stdin" && !file.exists(aidfile)) {
  print_help(optparser)
  stop("--aidfile file not found: ", aidfile)
}
outfile = opts$outfile

print(opts)
#### Options END ###############################################

pacman::p_load(nvutils, tidyverse)


# skip comments and empty lines, like pickaxe.pl does
con = file(aidfile)
aids = str_subset(readLines(con, warn = FALSE), "^#|^$", negate = TRUE)
close(con)
if (length(aids) == 0) {
  stop("no samples found in ", aidfile)
}

# output folder of each sample; BAM and FASTQ samples have a .pickaxe suffix
dirs = if_else(dir.exists(str_c(aids, ".pickaxe")), str_c(aids, ".pickaxe"), aids)

# job output of each sample; empty when the file does not exist
logfiles = file.path(dirs, str_c("pickaxe.job.", aids, ".out"))
logs = map(logfiles, \(f) {
  if (file.exists(f)) {
    readLines(f, warn = FALSE)
  } else {
    character(0)
  }
})

# last finished step: done, <N>_<step> or TBD (no step finished and no error)
# When the job failed, its error message follows the step or replaces TBD. The patterns are the failure messages of
# pickaxe.job and Slurm (out of memory, time limit, cancelled). Do not match any 'error': cutadapt's tables contain
# the word, and diamond prints 'Error: ... Input file seems to be empty' in samples that finish normally.
last_step = map2_chr(dirs, logs, \(d, x) {
  steps = str_remove(list.files(file.path(d, "okfiles"), pattern = "^[0-9]+_.*\\.OK$"), "\\.OK$")
  step = steps[which.max(as.integer(str_extract(steps, "^[0-9]+")))]
  errors = grep("^ERROR: |^slurmstepd: error: |xiting( now\\.)?$|^Supported assemblers not found", x,
                value = TRUE, useBytes = TRUE)
  # show one message: the 'ERROR: ' line of pickaxe.job if there is one, else the first other message
  errors = head(c(grep("^ERROR: ", errors, value = TRUE, useBytes = TRUE), errors), 1)
  if (file.exists(file.path(d, "pickaxe.OK"))) {
    "done"
  } else if (length(c(step, errors)) == 0) {
    "TBD"
  } else {
    str_c(c(step, errors), collapse = "; ")
  }
})

# 'Pipeline ended with message: ...' in the job output
pipeline_ended = map_chr(logs, \(x) {
  # the job output holds every attempt, so drop a message an earlier attempt already printed
  ended = unique(grep("Pipeline ended", x, value = TRUE, useBytes = TRUE))
  str_c(str_remove(ended, "^Pipeline ended with message: "), collapse = "; ")
})

# subtraction databases in the order used, from the 'index, numseqs, date, filesize' table in the job output
subx = map_chr(logs, \(x) {
  # the job output holds every attempt, so keep one copy of a table a restart printed again
  indexes = unique(grep("^\\S+\\t\\d*\\t\\d{2}/\\d{2}/\\d{4}\\t\\d+$", x, value = TRUE, perl = TRUE, useBytes = TRUE))
  str_c(basename(str_remove(indexes, "\\t.*")), collapse = "; ")
})

# raw reads in millions, such as 360.8M, from the same line as RawReads in pickaxe.pl --stats; NA until preprocessing finishes
num_reads = map_dbl(logs, \(x) {
  reads = str_extract(grep("^[0-9]+ FASTQ reads", x, value = TRUE, useBytes = TRUE), "^[0-9]+")
  as.numeric(last(reads, default = NA_character_)) / 1e6
})
num_reads = if_else(is.na(num_reads), NA_character_, sprintf("%.1fM", num_reads))

# searches in the annotater config
annotater_config = map_chr(dirs, \(d) {
  conf = list.files(file.path(d, "annotator"), pattern = "conf", full.names = TRUE)
  str_c(grep("^-exec", unlist(map(conf, readLines, warn = FALSE)), value = TRUE), collapse = "; ")
})

# replace long subx and annotater_config values with their label; a value that is not in the labels file stays as is
script = str_remove(str_subset(commandArgs(), "^--file="), "^--file=")
labels = read_tsv(file.path(dirname(normalizePath(script)), "../assets/status_labels.tsv"), col_types = "ccc")
subx_labels = filter(labels, column == "subx")
subx = coalesce(subx_labels$label[match(subx, subx_labels$value)], subx)
config_labels = filter(labels, column == "annotater_config")
annotater_config = coalesce(config_labels$label[match(annotater_config, config_labels$value)], annotater_config)
used_labels = bind_rows(filter(subx_labels, label %in% subx), filter(config_labels, label %in% annotater_config)) %>%
  mutate(value = str_replace_all(value, "; ", "\n"))

# Slurm job that wrote the job output; NA before the job starts and for samples run with --shell
jobid = map_chr(logs, \(x) {
  ids = str_extract(grep("^SLURM_JOBID: [0-9]+", x, value = TRUE, useBytes = TRUE), "[0-9]+")
  last(ids, default = NA_character_)
})

# Slurm accounting of those jobs; no rows on a machine without Slurm
sacct = character(0)
if (Sys.which("sacct") != "" && any(!is.na(jobid))) {
  sacct = system2("sacct", c("-X", "-P", "-n", "-j", str_c(unique(na.omit(jobid)), collapse = ","),
                             "--format=JobID,State,Timelimit,Elapsed,AllocCPUS,ReqMem,NodeList"), stdout = TRUE)
}
slurm = tibble(line = sacct) %>%
  separate_wider_delim(line, delim = "|", names = c("jobid", "state", "time_limit", "time", "cpus", "req_mem", "node"))

status = tibble(
  aid = aids,
  last_step = last_step,
  pipeline_ended = na_if(pipeline_ended, ""),
  job_output = file.exists(logfiles),
  flagstat = map_lgl(logs, \(x) any(grepl(" in total ", x, useBytes = TRUE))),    # BAM input only
  subx = na_if(subx, ""),
  unmapped.fq.gz = file.exists(file.path(dirs, "unmapped.fq.gz")),
  kv.vrs.hg19.bam = file.exists(file.path(dirs, "kv.vrs.hg19.bam")),
  raw_contigs = file.exists(file.path(dirs, "assembly.RM.fa")),
  relative_abundance = file.exists(file.path(dirs, "assembly.ra.tsv")),
  # the annotater writes to a folder spelled 'annotator'; the BE report is written last
  annotater_version = file.exists(file.path(dirs, "annotator/version.txt")),
  annotater_config = na_if(annotater_config, ""),
  annotater_BE_report = file.exists(file.path(dirs, "annotator/ann.wTax.BE.report.txt")),
  jobid = jobid,
  num_reads = num_reads
) %>%
  left_join(slurm, by = "jobid") %>%
  relocate(jobid, state, num_reads, .after = aid)
stopifnot(identical(status$aid, aids))
if (!opts$verbose) {
  status = select(status, -flagstat)
}
print(status, n = Inf, width = Inf)

write_tsv(status, outfile)
write_xlsx_pretty(list(status = status, labels = used_labels), paste0(tools::file_path_sans_ext(outfile), ".xlsx"))


cat("\n\n")
devtools::session_info()
