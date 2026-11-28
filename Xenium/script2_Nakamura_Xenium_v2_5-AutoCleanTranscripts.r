#Removing cells manually selected as being incorrectly identified as a given cell type during automated cell type sorting
library(tidyverse)
library(writexl)
library(data.table)
library(dplyr)
library(readr)
library(readxl)
library(writexl)


densitypath <- "5_CellTranscripts/density/"
densityfiles <- list.files(path = densitypath)
densitynamelist <- sub(".xlsx","",densityfiles)
densitypathlist <- paste(densitypath,densityfiles,sep = "")
targetthreshold <- 0.5

neuro <- c("Rbfox3","Calb1","Fibcd1","Wfs1")
astro <- c("S100b", "Gfap", "Aqp4")
microglia <- c("Trem2", "Cx3cr1", "Aif1")
oligoden <- c("Olig1", "Sema6a", "Sox10")

celltypemarkers <- list(neuro, astro, microglia, oligoden)
celltypenames <- c("neuro","astro","micro","oligo")
allmarkers <- unlist(celltypemarkers)



for(x in 1:length(celltypenames)){
  celltypefiles <- densitypathlist[grepl(celltypenames[x],densitypathlist)]
  celltypefilenames <- densitynamelist[grepl(celltypenames[x],densitynamelist)]
  if(length(celltypefiles)>0){
    for(y in 1:length(celltypefiles)){
      xlsxfile <- read_xlsx(celltypefiles[y])
      transcripts <- column_to_rownames(xlsxfile, "rn")
      cleanedcells <- as.data.frame(xlsxfile$rn)
      colnames(cleanedcells) <- "rn"
      for(z in 1:ncol(transcripts)){
        targetmarkerdensity <- colSums(as.data.frame(transcripts[rownames(transcripts) %in% celltypemarkers[[x]],z]))
        totalmarkerdensity <- colSums(as.data.frame(transcripts[rownames(transcripts) %in% allmarkers,z]))
        targetfraction <- targetmarkerdensity/totalmarkerdensity
        if(is.nan(targetfraction)){targetfraction <- 0}
        if(targetfraction > targetthreshold){
          cleanedcells <- cbind(cleanedcells, transcripts[z])
        }
      }
      write_xlsx(cleanedcells,paste("6_CleanedTranscripts/cleaned_",celltypefilenames[y],".xlsx", sep = ""))
      cell_id <- colnames(cleanedcells[2:ncol(cleanedcells)])
      cellidmatrix <- as.data.frame(cell_id)
      cellidmatrix$group <- celltypenames[x]
      write_csv(cellidmatrix,paste("7_CleanedIDs/cleaned_cellIDs",celltypefilenames[y],".csv", sep = ""))
    }
  }
}
