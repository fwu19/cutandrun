#!/usr/bin/env Rscript

options(stringsAsFactors = F)
library(dplyr)
library(patchwork)
library(ggplot2)
library(GenomicRanges)

args <- as.vector(commandArgs(T))

if (!file.exists('sample_sheet.csv')){
  stop ('Provide sample_sheet.csv!')
}

input.dirs <- c(
  'original_peaks',
  'original_peak_widths',
  'reads_in_peak',
  'replicated_peaks',
  'consensus_peaks',
  'consensus_beds',
  'consensus_annotation'
)
  

## read sample sheet ####
ss <- read.csv('sample_sheet.csv')
targets <- sort(setdiff(unique(ss$target), c('IgG', 'Input', 'input'))) # targets to make QC plots
sample_groups <- sort(unique(ss$sample_group))

## import read metrics ####
read_metrics <- readRDS('read_qc.rds')

## original peaks dat ####
{
  dat <- list()
  
## get metrics of the entire set of original peaks ####
if (dir.exists('original_peaks')){
  peak.metrics <- list.files('original_peaks', full.names = T, pattern = 'original_peaks', recursive = T)
  if (length(peak.metrics) > 0){
    dat$npeaks <- bind_rows(lapply(
      peak.metrics, 
      function(fname){
        if(file.size(fname) > 1){ 
          read.csv(fname)
        }else{
            return(NULL)
        }
      }
      )) %>% 
      left_join(
        ss %>% dplyr::select(id,sample_group, target, sample_replicate),
        by = 'id'
      )
  }
  
  
}

## get metrics of the final set of original peak widths  ####
if (dir.exists('original_peak_widths')){
  peak.widths <- list.files('original_peak_widths', full.names = T, pattern = 'original_peak_widths', recursive = T)
  if (length(peak.widths) > 0){
    dat$wpeaks <- bind_rows(lapply(
      peak.widths,       
      function(fname){
        if(file.size(fname) > 1){ 
          read.csv(fname)
        }else{
          return(NULL)
        }
      }
      
      )) %>% 
      left_join(
        dat$npeaks %>% dplyr::select(file,id, sample_group, target, sample_replicate,caller),
        by = 'file'
      )
  }
  
  
}
## get reads in peak ####
if (dir.exists('reads_in_peak')){
  peak.reads <- list.files('reads_in_peak', full.names = T, pattern = 'reads_in_peak', recursive = T)
  dat$frip <- bind_rows(lapply(
    peak.reads,
    function(fname){
      if(file.size(fname) > 1 ){
        read.csv(fname, header = F, col.names = c('file','reads_in_peak')) %>%
          mutate(
            weight = reads_in_peak/sum(reads_in_peak),
            id = gsub('.reads_in_peak.csv','',basename(fname)))
      }
    })) %>% 
    left_join(
      read_metrics$reads %>% dplyr::select(id,sample_group, target, sample_replicate,bt2_total_aligned_target),
      by = 'id'
    ) %>% 
    mutate(
      FRiP = reads_in_peak/bt2_total_aligned_target,
      caller = case_when(
        grepl('seacr', basename(file)) ~ 'SEACR', 
        grepl('broad', basename(file)) ~ 'MACS2broad',
        grepl('narrow', basename(file)) ~ 'MACS2narrow',
        TRUE ~ 'others'
      ),
      filtered = ifelse(grepl('filtered', file),'filtered','unfiltered')
    )
  
}

  ## save results ####
  if (length(dat) > 0){
    dat %>% 
      saveRDS('original_peak_qc.rds')
  }
  

}

## conp dat ####
{
  dat <- list()
  
## get metrics of replicated peaks ####
if (dir.exists('replicated_peaks')){
  rep.metrics <- list.files('replicated_peaks', full.names = T, pattern = 'replicated_peaks', recursive = T)
  if (length(rep.metrics) > 0){
    dat$nreps <- bind_rows(lapply(rep.metrics, read.csv)) %>% 
      left_join(
        ss %>% 
          dplyr::select(group,sample_group, target) %>% 
          unique.data.frame(),
        by = 'group'
      )
  }
}
## get metrics of consensus peaks ####
if (dir.exists('consensus_peaks')){
  
  conp.metrics <- list.files('consensus_peaks', full.names = T, pattern = 'consensus_peaks', recursive = T)
  if (length(conp.metrics) > 0){
    dat$nconps <- bind_rows(lapply(conp.metrics, read.csv))
  }
}

## get consenus peaks ####
if (dir.exists('consensus_beds')){
  conp.bed <- list.files('consensus_beds/', full.names = T, pattern = '.bed', recursive = T)

  ## Compare consensus peaks across sample groups ####  
  conps <- lapply(
    conp.bed, function(fname){
      read.delim(fname, header = F, col.names = c('chrom', 'start', 'end', 'conp.id','sample.groups', 'npeak'))
    }
  ); names(conps) <- basename(conp.bed)
  
  if(length(sample_groups)==1){
    dat$rep2conp <- lapply(
      conps, function(pk){
        mtx <- matrix(rep(1, nrow(pk)), ncol = 1)
        rownames(mtx) <- pk$conp.id
        colnames(mtx) <- sample_groups
        return(mtx)
      }
    )
  }else{
    dat$rep2conp <- lapply(
      conps, function(pk){
        mtx <- t(sapply(
          strsplit(pk$sample.groups, split = ','),
          function(v){
            as.integer(sample_groups %in% v)
          }
        ))
        dimnames(mtx) <- list(pk$conp.id, sample_groups)
        return(mtx)
      }
    )
    
  }
  
  ## Compare MACS2 and SEACR by consensus peaks ####
  conps.gr <- lapply(
    conps, function(x){
      if(nrow(x)>0){
        makeGRangesFromDataFrame(x, ignore.strand = T, seqnames.field = 'chrom', start.field = 'start', end.field = 'end', starts.in.df.are.0based = T)
      }
    }
  )
  
  dat$seacr2macs <- lapply(
    split(names(conps.gr), gsub('.macs2_.*|.seacr_.*', '', names(conps.gr))),
    function(i){
      require(GenomicRanges)
      peak.list <- conps.gr[i]
      
      if(length(peak.list) == 1){return(NULL)} # only one peak set is available
      
      peak.list[sapply(peak.list, length) == 0] <- NULL
      
      if(length(peak.list) < 2){return(NULL)} # less than two peak sets are available
      
      tgt <- gsub('.macs2_.*|.seacr_.*', '', i[1])
      
      conp <- GRanges()
      for (pk in peak.list){
        conp <- c(conp, pk)
      }
      conp <- reduce(conp)
      
      overlap2conp <- as.data.frame(sapply(
        peak.list, function(pk){countOverlaps(conp, pk)>0}
      ))
      colnames(overlap2conp) <- gsub('_peaks', '', stringr::str_extract(colnames(overlap2conp), "macs.*peaks|seacr.*peaks"))
      
      return(overlap2conp)
    })
  
}

## genomic distribution of consensus peaks ####
if (dir.exists('consensus_annotation')){
  ann.txt <- list.files('consensus_annotation', pattern = 'annotation.txt', full.names = T, recursive = T)
  
  
  dat$conp_ann <- lapply(ann.txt, function(fname){
    if (file.size(fname) < 1){return(NULL)}
    read.delim(fname, header = T) %>%   
      subset(!is.na(Annotation)) %>% 
      mutate(
        conp.id = .[,1],
        genomic.location = gsub(' .*', '', Annotation)
      ) %>% 
      dplyr::select(conp.id, genomic.location)
    
  }); names(dat$conp_ann) <- gsub('.annotation.txt','',basename(ann.txt))
  dat$conp_ann[sapply(dat$conp_ann, is.null)] <- NULL
  if(length(dat$conp_ann)==0){dat$conp_ann <- NULL}
}

  ## save results ####
  if (length(dat) > 0){
    dat %>% 
      saveRDS('consensus_peak_qc.rds')
  }
  
}
