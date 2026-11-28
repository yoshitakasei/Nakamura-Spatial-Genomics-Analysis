library(Seurat)
library(ggplot2)
library(future)
library(ggplot2)
library(tidyverse)
library(writexl)
library(data.table)
library(dplyr)

# library(arrow)

#v2 - updated pipeline to id multiple celltypes from an ROI

# ##### Step 1: If the Seurat file was already saved as an RDATA file #####
xenium.obj <- readRDS("1_RDATA/test.RData")

##### Step 2: Define all sample names in samplenamelist - then add all CSVs with tissue section coordinates to the variable csvpaths #####

dirpath <- "2_RegionSelection/"
files <- list.files(path = dirpath)
samplenamelist <- sub(".csv","",files)
csvpaths <- paste(dirpath,files,sep = "")


#### Step 3: define markers for target celltype and markers to use as exclusion criteria - export transcript density graphs ####

neuro <- c("Rbfox3","Calb1","Fibcd1","Wfs1")
astro <- c("S100b", "Gfap", "Aqp4")
microglia <- c("Trem2", "Cx3cr1", "Aif1")
oligoden <- c("Olig1", "Sema6a", "Sox10")

celltypemarkers <- list(neuro, astro, microglia, oligoden)
celltypenames <- c("neuro","astro","micro","oligo")
  
mincellarea <- 35
maxcellarea <- 300
targetmarkerthreshcoeff <- 0 #make bigger to make stricter, includes markesr > mean + markerthreshcoeff * sd
exclusionmarkerthreshcoeff <- 0 #make smaller to make stricter, excludes markers > mean + markerthreshcoeff * sd
mintargetmarkercount <- 3 #minimum number of target transcript counts 

#loop from here to help with automation
for(x in 1:length(samplenamelist)){
  
  #assign sample to temp variable
  samplename <- samplenamelist[x]
  sample <- read.csv(csvpaths[x], skip = 2, stringsAsFactors = FALSE)
  
  #subset xenium object by cells in selected region of interest
  xenium.obj.sample <- subset(xenium.obj, cells = sample$Cell.ID)
  
  #add area metadata
  cellarea <- as.data.frame(sample$Area..µm.2.)
  rownames(cellarea) <- sample$Cell.ID
  colnames(cellarea) <- "Area"
  areaplot <- ggplot(cellarea, aes(x=Area)) + geom_histogram() + labs(title=paste(samplename,"cell area", sep = " "))
  ggsave(paste("3_CellMarkerPlots/area", samplename,"prefiltering.png", sep = "_"), plot = areaplot, width = 10, height = 10, units = "in")
  xenium.obj.sample <- AddMetaData(xenium.obj.sample, cellarea)
  
  #exclude any cells with 0 transcript counts
  xenium.obj.sample <- subset(xenium.obj.sample, subset = nCount_Xenium > 0)
  
  #FILTER 1: exclude cells with areas outside target area range
  xenium.obj.sample <- subset(xenium.obj.sample, subset = Area > mincellarea)
  xenium.obj.sample <- subset(xenium.obj.sample, subset = Area < maxcellarea)
  
  
  #scale transcript counts by area to calculate transcript density - assign to new layer under Xenium assay
  sampledensity <- sweep(xenium.obj.sample@assays$Xenium$counts, 2, xenium.obj.sample@meta.data$Area, FUN="/")
  xenium.obj.sample@assays$Xenium$transcriptdensity <- sampledensity
  celltranscriptdensity <- as.data.frame(xenium.obj.sample@assays$Xenium$transcriptdensity)
  celltranscriptcounts <- as.data.frame(xenium.obj.sample@assays$Xenium$counts)
  
  #create marker datatables
  
  cellidlist <- list()
  cellidDF <- list()
  
  for(y in 1:length(celltypemarkers)){
    targetmarkers <- celltypemarkers[[y]]
    exclusionmarkers <- list_c(celltypemarkers[-y])
    cellname <- celltypenames[y]
    
    targetdensity <- celltranscriptdensity %>% filter(row.names(celltranscriptdensity) %in% targetmarkers)
    targetdensitySUM <- as.data.frame(colSums(targetdensity))
    exclusiondensity <- celltranscriptdensity %>% filter(row.names(celltranscriptdensity) %in% exclusionmarkers)
    exclusiondensitySUM <- as.data.frame(colSums(exclusiondensity))
    
    #log-normal transformation of marker datatables
    targetdensitySUMnonzero <- targetdensitySUM %>% filter(`colSums(targetdensity)`>0)
    targetdensityLOGCOEFF <- min(targetdensitySUMnonzero)/2
    targetdensityLN <- log(targetdensitySUM + targetdensityLOGCOEFF)
    exclusiondensitySUMnonzero <- exclusiondensitySUM %>% filter(`colSums(exclusiondensity)`>0)
    exclusiondensityLOGCOEFF <- min(exclusiondensitySUMnonzero)/2
    exclusiondensityLN <- log(exclusiondensitySUM + exclusiondensityLOGCOEFF)
    
    #filter - select cells with target markers > mean-sd*targetmarkerthreshcoeff of log-normal distributions, exclude cells with exclusion markers > mean - sd*targetmarkerthreshcoeff
    targetLN.mean <- mean(targetdensityLN$`colSums(targetdensity)`)
    targetLN.sd <- sd(targetdensityLN$`colSums(targetdensity)`)
    targetLN.threshold <- targetLN.mean + targetmarkerthreshcoeff*targetLN.sd
    targetLN.thresholded <- targetdensityLN %>% filter(targetdensityLN$`colSums(targetdensity)` > targetLN.threshold)
    exclusionLN.mean <- mean(exclusiondensityLN$`colSums(exclusiondensity)`)
    exclusionLN.sd <- sd(exclusiondensityLN$`colSums(exclusiondensity)`)
    exclusionLN.threshold <- exclusionLN.mean + exclusionmarkerthreshcoeff*exclusionLN.sd
    exclusionLN.thresholded <- exclusiondensityLN %>% filter(exclusiondensityLN$`colSums(exclusiondensity)` > exclusionLN.threshold)
    
    targetcells <- row.names(targetLN.thresholded)
    excludedcells <- row.names(exclusionLN.thresholded)
    filter1cells <- targetcells[!(targetcells %in% excludedcells)]
    
    targetcounts <- celltranscriptcounts %>% filter(row.names(celltranscriptcounts) %in% targetmarkers)
    targetcountsSUM <- as.data.frame(colSums(targetcounts))
    targetcountsSUM <- targetcountsSUM %>% filter(targetcountsSUM$`colSums(targetcounts)` > mintargetmarkercount)
    mincounttargetcells <- row.names(targetcountsSUM)
    filter1cells <- filter1cells[filter1cells %in% mincounttargetcells]
    filter1cellsDF <- as.data.frame(filter1cells)
    filter1cellsDF$group <- cellname
    colnames(filter1cellsDF) <- c("cell_id", "group")
  
    cellidlist[[y]] <- filter1cells
    cellidDF[[y]] <- filter1cellsDF
  }
  
  checkforduplicateids <- unlist(cellidlist)
  duplicateids <- checkforduplicateids[duplicated(checkforduplicateids)]
  duplicateids <- unique(duplicateids)
  duplicateidsDF <- as.data.frame(duplicateids)
  if(nrow(duplicateidsDF)>0){
    duplicateidsDF$group <- "duplicated"  
    colnames(duplicateidsDF) <- c("cell_id","group")
  }
  
  uniquecelltypeidlist <- list()
  for(z in 1:length(cellidDF)){
    cellname <- celltypenames[z]
    uniquecelltypeidlist[[z]] <- subset(cellidDF[[z]], !(cell_id %in% duplicateids))
  }
  alluniquecells <- uniquecelltypeidlist %>% reduce(full_join)
  allcells <- rbind(alluniquecells,duplicateidsDF)
  write_csv(allcells, paste("4_Auto_Cell_ID_CSVs/", samplename, "_autocells.csv", sep=""))
  
  
  for(z in 1:length(cellidDF)){
    
    cellname <- celltypenames[z]
    xenium.obj.final <- subset(xenium.obj.sample, cells = uniquecelltypeidlist[[z]]$cell_id)
    
    finalcounts <- as.data.frame(xenium.obj.final@assays$Xenium$counts)
    finalcountsDT <- setDT(finalcounts, keep.rownames = TRUE)
    write_xlsx(finalcountsDT, paste("5_CellTranscripts/counts/counts_",samplename,"autocell_",cellname,".xlsx",sep=""))
    
    finaldensity <- as.data.frame(xenium.obj.final@assays$Xenium$transcriptdensity)
    finaldensityDT <- setDT(finaldensity, keep.rownames = TRUE)
    write_xlsx(finaldensityDT, paste("5_CellTranscripts/density/density_",samplename,"autocell_",cellname,".xlsx",sep=""))

  }
  
}

