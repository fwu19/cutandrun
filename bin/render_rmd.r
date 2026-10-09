#!/usr/bin/env Rscript

options(stringsAsFactors = F)

args <- as.vector(commandArgs(T))

## prepare report.Rmd ####
file.copy('report/report.setup.Rmd', 'report.Rmd')
if (file.exists('read_qc.rds')){file.append('report.Rmd', 'report/report.read_qc.Rmd')}
if (dir.exists('original_peaks_qc.rds')){file.append('report.Rmd', 'report/report.orig_qc.Rmd')}
if (dir.exists('consensus_peaks_qc.rds')){file.append('report.Rmd', 'report/report.conp_qc.Rmd')}
if (dir.exists('differential_peaks')){
  file.append('report.Rmd', 'report/report.diff_peaks.Rmd')
}
file.append('report.Rmd', 'report/report.deliverables.Rmd')
file.append('report.Rmd', 'report/report.methods.Rmd')

final_report <- ifelse(
  length(args) > 0,
  paste0('00_analysis_report.', args[1], '.Rmd'),
  '00_analysis_report.Rmd'
)
file.rename('report.Rmd', final_report)
rmarkdown::render(final_report)

