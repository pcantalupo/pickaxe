#!/usr/bin/env Rscript
# Reads report_BLAST.tsv, report_ViralRefSeq.tax.tsv and stats.tsv; prints to stdout, writes nothing.
# Paul's criteria: unannotated BLAST contigs, distant e-values, no phage, Polyomaviridae, aligns > 50, high coverage.

pacman::p_load(tidyverse, devtools)

rundir = "."

blast = read_tsv(file.path(rundir, "report_BLAST.tsv"), col_types = cols(.default = "c"))
vrs   = read_tsv(file.path(rundir, "report_ViralRefSeq.tax.tsv"), col_types = cols(.default = "c"))
stats = read_tsv(file.path(rundir, "stats.tsv"), col_types = cols(.default = "c"))

blast = blast %>% mutate(seqLength = as.numeric(seqLength), evalue = as.numeric(e))
vrs = vrs %>% mutate(across(c(vlength, seqcov, avgdepth, aligns, avgMAPQ), as.numeric))
stats = stats %>% mutate(across(c(RawContigs, QCContigs), as.numeric))

# A contig is unannotated when the annotater left its hit columns empty: no hit in any search of the config.
blast = blast %>% mutate(unannotated = is.na(algorithm))

cat("\n== 1. Per sample: contigs and what the searches found\n\n")
persample = stats %>%
  select(aid = Sample, raw_contigs = RawContigs, qc_contigs = QCContigs) %>%
  left_join(blast %>% group_by(aid) %>%
              summarise(in_blast_report = n(), unannotated = sum(unannotated), .groups = "drop"),
            by = "aid") %>%
  left_join(vrs %>% filter(type != "phage") %>% group_by(aid) %>%
              summarise(nonphage_vrs_hits = n(), max_aligns = max(aligns),
                        max_seqcov = max(seqcov), .groups = "drop"),
            by = "aid")
print(persample, n = Inf, width = Inf)

cat("\n== 2. Unannotated BLAST contigs (no hit in any search)\n\n")
unann = blast %>% filter(unannotated) %>% select(aid, seqID, seqLength, qent, ra)
if (nrow(unann) == 0) {
  cat("none\n")
} else {
  print(unann, n = Inf, width = Inf)
}

cat("\n== 3. Weakest e-values among non-human annotated contigs (largest e first)\n\n")
weakest = blast %>%
  filter(!unannotated,
         species != "Homo sapiens") %>%
  arrange(desc(evalue)) %>%
  select(aid, seqID, seqLength, pid, coverage, evalue, algorithm, family, species, desc)
print(head(weakest, 10), n = Inf, width = Inf)
cat("\ne-value range of annotated contigs: ", format(min(weakest$evalue)), " to ",
    format(max(weakest$evalue)), "\n", sep = "")

cat("\n== 4. Viral RefSeq report, phage dropped: families present\n\n")
print(vrs %>% filter(type != "phage") %>% count(family, sort = TRUE), n = Inf, width = Inf)

cat("\n== 5. Polyomaviridae hits\n\n")
polyoma = vrs %>% filter(str_detect(family, "Polyomaviridae") |
                         str_detect(lineage, "Polyomaviridae") |
                         str_detect(vname, regex("polyomavirus", ignore_case = TRUE)))
if (nrow(polyoma) == 0) {
  cat("none in report_ViralRefSeq.tax.tsv\n")
} else {
  print(polyoma %>% select(aid, accession, vname, vlength, seqcov, avgdepth, aligns, avgMAPQ),
        n = Inf, width = Inf)
}
cat("\nPolyomaviridae in report_BLAST.tsv: ")
cat(sum(str_detect(replace_na(blast$family, ""), "Polyomaviridae") |
        str_detect(replace_na(blast$desc, ""), regex("polyomavirus", ignore_case = TRUE))), " contigs\n", sep = "")

cat("\n== 6. Non-phage viruses with more than 50 aligned reads, by coverage\n\n")
strong = vrs %>%
  filter(type != "phage", aligns > 50) %>%
  arrange(desc(seqcov)) %>%
  select(aid, accession, vname, family, vlength, seqcov, avgdepth, aligns, avgMAPQ, avgEditDist)
if (nrow(strong) == 0) {
  cat("none\n")
} else {
  print(strong, n = Inf, width = Inf)
}

cat("\n== 7. All non-phage hits ranked by coverage, top 15 (no aligns cutoff)\n\n")
print(vrs %>% filter(type != "phage") %>% arrange(desc(seqcov)) %>%
        select(aid, accession, vname, family, vlength, seqcov, avgdepth, aligns, avgMAPQ) %>%
        head(15), n = Inf, width = Inf)

cat("\n\n")
devtools::session_info()
