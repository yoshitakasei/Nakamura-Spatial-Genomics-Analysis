#Organize Transcript XLSX files from 
library(tidyverse)
library(readxl)
library(matrixStats)
library(writexl)
library(data.table)


# 1. assign path to directory of transcripts
xlsx.directory <- "6_CleanedTranscripts/"
groupnames <- c("genotype1", "genotype2")
celltypenames <- c("neuro","astro","micro","oligo")

# savenames <- gsub("_.*_", "_", groupnames)
savenames <- groupnames

files <- list.files(path = xlsx.directory)

#organize dataframes into the following tree levels
#level 1: sort dataframes into groups (ie E3 vs E4)
#level 2: for each group, sort dataframes into respective celltypes (ie neurons, astrocytes, microglia, oligos)
#level 3: for each celltype within each group, (1) create a dataframe aggregating all of the cells together and (2) create a dataframe of the avg count for each gene across cells in given tissue section
grouped.dataframes <- list()

#level 1
for(x in 1:length(groupnames)){
  group.check <- files[grepl(groupnames[x],files)]
  grouped.celltype.files <- list()
  celltype.dataframes <- list()
  
  #level 2
  for(y in 1:length(celltypenames)){
    data.celltype <- list()
    avg.celltype <- list()
    grouped.celltype.files[[y]] <- group.check[grepl(celltypenames[y],group.check)]
    
    #level 3
    for(z in 1:length(grouped.celltype.files[[y]])){
      xlsx.file <- read_excel(paste(xlsx.directory,grouped.celltype.files[[y]][[z]],sep = "/"))
      data.celltype[[z]] <- column_to_rownames(xlsx.file, var = "rn")
      avg.celltype[[z]] <- as.data.frame(rowMeans(data.celltype[[z]]))
    }
    
    celltype.dataframes[[y]] <- data.celltype
    
    data.celltype.merged <- data.celltype %>%
      map(~ rownames_to_column(.x, "rowname")) %>%
      reduce(full_join, by = "rowname") %>%
      column_to_rownames("rowname")
    
    data.celltype.merged <- data.celltype.merged %>%
      mutate(mean = rowMeans(data.celltype.merged, na.rm = TRUE)) %>%
      mutate(std = rowSds(as.matrix(data.celltype.merged))) %>%
      mutate(n = ncol(data.celltype.merged)) 
    
    data.celltype.mergedDT <- setDT(data.celltype.merged, keep.rownames = TRUE)
    write_xlsx(data.celltype.mergedDT,paste("10_FinalCellsRemovedTranscripts_Organized/percell/percell",savenames[x],"_",celltypenames[y],".xlsx", sep = ""))
    
    avg.celltype.merged <- avg.celltype %>%
      map(~ rownames_to_column(.x, "rowname")) %>%
      reduce(full_join, by = "rowname") %>%
      column_to_rownames("rowname")
    
    # colnames(avg.celltype.merged) <- make.unique(rep(celltypenames[y],ncol(avg.celltype.merged)))
    colnames(avg.celltype.merged) <- make.unique(
      tools::file_path_sans_ext(grouped.celltype.files[[y]])
    )
    avg.celltype.mergedDT <- setDT(avg.celltype.merged, make.unique(names(avg.celltype.merged)), keep.rownames = TRUE)
    write_xlsx(avg.celltype.merged,paste("10_FinalCellsRemovedTranscripts_Organized/avg/avg",savenames[x],"_",celltypenames[y],".xlsx", sep = ""))
  }
  
  grouped.dataframes[[x]] <- celltype.dataframes

}
