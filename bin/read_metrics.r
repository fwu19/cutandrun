#!/usr/bin/env Rscript

options(stringsAsFactors = F)
library(dplyr)

args <- commandArgs(T)

# in_files <- file.path('multiqc_data', c('multiqc_bowtie2.txt', 'multiqc_bowtie2_1.txt', 'multiqc_picard_dups.txt'))

## read sample sheet ####
ss <- read.csv('sample_sheet.csv')

## collect read metrics ####
bt2_target <- read.delim('multiqc_data/multiqc_bowtie2.txt') %>% 
  mutate(
    id = Sample,
    total_aligned = paired_aligned_one + paired_aligned_multi,
    overall_alignment_rate = overall_alignment_rate/100 
    )
bt2_spikein <- read.delim('multiqc_data/multiqc_bowtie2_1.txt') %>% 
  mutate(
    id = Sample,
    total_aligned = paired_aligned_one + paired_aligned_multi,
    overall_alignment_rate = overall_alignment_rate/100 
  )

ms <- bt2_target %>% 
  dplyr::select(-Sample) %>% 
  left_join(
      bt2_spikein %>% 
      dplyr::select(-Sample),
    by = 'id', suffix = c('_target', '_spikein')
  ) %>% 
  relocate(id)
colnames(ms)[2:ncol(ms)] <- paste('bt2', colnames(ms), sep = '_')[2:ncol(ms)]

if (file.exists('multiqc_data/multiqc_picard_dups.txt')){
  dedup <- read.delim('multiqc_data/multiqc_picard_dups.txt') %>% 
    mutate(id = Sample) %>% 
    dplyr::select(id,READ_PAIR_DUPLICATES, PERCENT_DUPLICATION, ESTIMATED_LIBRARY_SIZE) %>% 
    dplyr::rename_with(tolower) 
  colnames(dedup)[2:ncol(dedup)] <- paste('dedup', colnames(dedup), sep = '_')[2:ncol(dedup)]

  ms <- ms %>% 
    left_join(
      dedup,
      by = c('id')
    ) 
}

dat <- list()
dat$reads <- ms %>% 
  left_join(
    ss %>% dplyr::select(id, group, sample_group, target, sample_replicate), 
    by = 'id'
  )

## collect fragment lengths ####
if (dir.exists('fragment_lengths')){
  length.list <- list.files('fragment_lengths/', pattern = 'fragment_lengths', full.names = T, recursive = T)
  
  dat$frag_lens <- bind_rows(lapply(
    length.list,
    function(fname){
      if(file.size(fname) > 1 ){
        read.delim(fname, header = F, col.names = c('length','count'), colClasses = 'numeric') %>%
          mutate(
            weight = count/sum(count),
            id = gsub('.fragment_lengths.txt','',basename(fname)))
      }
    })) %>% 
    left_join(
      dat$reads %>% dplyr::select(id,sample_group, target, sample_replicate),
      by = 'id'
    )
  
}

## save results ####
dat %>% 
  saveRDS('read_qc.rds')