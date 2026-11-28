library(Seurat)
library(ggplot2)
library(future)
library(ggplot2)
library(tidyverse)
library(writexl)
library(data.table)
library(dplyr)


#define path to xenium output files
path <- ""


#load xenium data
xenium.obj <- LoadXenium(path, fov = "fov",segmentations="cell", flip.xy=TRUE)
xenium.obj@images <- list()
#save xenium data as RData file - Change filename as needed
saveRDS(xenium.obj, "test.RData")
