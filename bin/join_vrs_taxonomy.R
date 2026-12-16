#!/usr/bin/env Rscript

# Add virus taxonomy information to a pickaxe report_ViralRefSeq.tsv


#### Options ###############################################
pacman::p_load(optparse)   # load other libraries after option parsing so there is less delay on command line.
pdf(NULL)

option_list <- list(
  
  # character
  make_option("--report", type = "character", default = "report_ViralRefSeq.tsv",
              help = "Virus report tsv [default: %default]"),
  make_option("--taxonomy", type = "character", default = "ref_viruses_rep_genomes_tax.tsv",
              help = "Virus taxonomy tsv [default: %default]"),
  make_option("--outfile", type = "character", default = "report_ViralRefSeq.tax.tsv",
              help = "Virus report with taxonomy outfile [default: %default]")
)
optparser = OptionParser(
  option_list = option_list,
)
opts <- parse_args(optparser)

if (!file.exists(opts$report)) {
  print_help(optparser)
  stop("--report file not found: ", opts$taxonomy)
}
if (!file.exists(opts$taxonomy)) {
  print_help(optparser)
  stop("--taxonomy file not found: ", opts$taxonomy)
}

reportfile = opts$report
taxonomyfile = opts$taxonomy

# rdsdir = "rds"; dir.create(rdsdir, showWarnings = FALSE)
# resultsdir = "results"; dir.create(resultsdir, showWarnings = FALSE)
# plotsdir = "plots"; dir.create(plotsdir, showWarnings = FALSE)

print(opts)
#### Options END ###############################################

pacman::p_load(nvutils, tidyverse)


report = read_tsv(reportfile)
report
if (!"accession" %in% colnames(report)) {
  stop("accession is not a column name in ", opts$report)
}

taxonomy = read_tsv(taxonomyfile)
taxonomy
if (!"accession" %in% colnames(taxonomy)) {
  stop("accession is not a column name in ", opts$taxonomy)
}

joined = report %>%
  left_join(taxonomy, by = "accession")
print(joined, width=Inf, n = 3)
stopifnot(identical(report$accession, joined$accession))

write_tsv(joined, opts$outfile)
write_xlsx_pretty(joined, paste0(tools::file_path_sans_ext(opts$outfile), ".xlsx"))


cat("\n\n")
devtools::session_info()




