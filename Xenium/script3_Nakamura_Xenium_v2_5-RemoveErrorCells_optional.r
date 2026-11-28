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


errpath <- "6_ErrorCell_CSVs/" #define directory containing CSVs of error cells - REFER TO READ ME FOR FILE NAMING
errfiles <- list.files(path=errpath)
errfilepathlist <- paste(errpath,errfiles,sep="")
errnamelist <- sub(".csv","",errfiles)


for(x in 1:length(errnamelist)){
  errcells <- read_csv(errfilepathlist[x], col_select = c(1,1))
  colnames(errcells) <- "Cell.ID"
  filtered <- errcells %>% filter(Cell.ID != "Annotation Name")
  filtered <- gsub("Cell ", "", filtered$Cell.ID)
  errcellidlist <- filtered %>% unique()
  
  for(y in 1:length(densitynamelist)){
    if(grepl(errnamelist[x], densitynamelist[y])){
      densityname <- densitynamelist[y]
      densityDF <- read_excel(densitypathlist[y])
      densityDFfilter <- densityDF %>% select(-any_of(errcellidlist))
      write_xlsx(densityDFfilter,paste("7_ErrorCellsRemovedTranscripts/", densityname,"_errcells_removed.xlsx", sep=""))
    } 
  }
}
