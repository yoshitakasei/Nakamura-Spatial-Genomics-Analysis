library(readxl)
library(dplyr)
library(stringr)
library(purrr)
library(writexl)

# -------------------------------
# SETTINGS
# -------------------------------
folder <- "10_FinalCellsRemovedTranscripts_Organized/Male2MO/DG/avg"
celltypes <- c("neuro", "astro", "oligo", "micro")
regions <- c("DG")
celltype_order <- celltypes
subcol_order <- NULL  

# -------------------------------
# FUNCTIONS
# -------------------------------

# Clean column names: Prepends Treatment_Sex_ID to the original column names
fix_colnames <- function(df, file_name, group_celltype) {
  id_col <- names(df)[1]
  
  # 1. Extract the core info from the Filename (e.g., CNO_F_10382)
  core_info <- str_extract(file_name, "(CNO|VEH)_[MF]_[\\d_]+")
  
  # 2. Prepend the core info to the original column name (.x)
  # This keeps the full original name (Sex, ID, and measurement) intact.
  new_names <- names(df)[-1] %>% sapply(function(x) {
    if(!is.na(core_info)) {
      # Result: CNO_F_10382_dan_avgCNO_SNC_dan_errcells_removed
      paste0(core_info, "_", group_celltype, "_", x)
    } else {
      paste0(file_name, "_", x)
    }
  })
  
  # 3. Ensure uniqueness (just in case) and apply
  names(df)[-1] <- make.unique(as.character(new_names))
  return(df)
}

# Group columns by cell type and handle Treatment/Sex sorting
group_columns_by_celltype <- function(combined_df, id_col, celltypes, subcol_order = NULL) {
  col_names_only <- names(combined_df)[names(combined_df) != id_col]
  
  col_metadata <- tibble(col_name = col_names_only) %>%
    mutate(
      # Identify Cell Type
      celltype = case_when(
        sapply(celltypes, function(ct) str_detect(col_name, ct)) %>% apply(1, any) ~
          sapply(celltypes, function(ct) ifelse(str_detect(col_name, ct), ct, NA_character_)) %>% 
          apply(1, function(x) na.omit(x)[1]),
        TRUE ~ "other"
      ),
      # Extract Treatment for sorting
      treatment = factor(str_extract(col_name, "CNO|VEH"), levels = c("CNO", "VEH")),
      # Extract Sex for sorting - Looks specifically for M or F between underscores
      sex = factor(str_extract(col_name, "(?<=_)[MF](?=_)"), levels = c("M", "F"))
    )
  
  # Perform the multi-level sort
  ordered_cols <- col_metadata %>%
    arrange(
      factor(celltype, levels = celltypes), 
      treatment,                            
      sex,                                  
      col_name                              
    ) %>%
    pull(col_name)
  
  combined_df %>% select(all_of(id_col), all_of(ordered_cols))
}

group_columns_by_celltype <- function(combined_df, id_col, celltypes, subcol_order = NULL) {
  col_names_only <- names(combined_df)[names(combined_df) != id_col]
  
  col_metadata <- tibble(col_name = col_names_only) %>%
    mutate(
      celltype = case_when(
        sapply(celltypes, function(ct) str_detect(col_name, ct)) %>% apply(1, any) ~
          sapply(celltypes, function(ct) ifelse(str_detect(col_name, ct), ct, NA_character_)) %>% 
          apply(1, function(x) na.omit(x)[1]),
        TRUE ~ "other"
      ),
      treatment = factor(str_extract(col_name, "CNO|VEH"), levels = c("CNO", "VEH")),
      # Look for M or F specifically between underscores
      sex = factor(str_extract(col_name, "(?<=_)[MF](?=_)"), levels = c("M", "F"))
    )
  
  ordered_cols <- col_metadata %>%
    arrange(factor(celltype, levels = celltypes), treatment, sex, col_name) %>%
    pull(col_name)
  
  combined_df %>% select(all_of(id_col), all_of(ordered_cols))
}

# -------------------------------
# PROCESSING (REGION + CELL TYPE)
# -------------------------------
files <- list.files(folder, pattern = "^[^~].*\\.xlsx$", full.names = TRUE)

file_map <- tibble(file = files) %>%
  mutate(
    name = basename(file),
    region = str_extract(name, regex(paste(regions, collapse = "|"), ignore_case = TRUE)),
    celltype = str_extract(name, regex(paste(celltypes, collapse = "|"), ignore_case = TRUE)),
    group = paste(region, celltype, sep = "_")
  )

file_groups <- split(file_map$file, file_map$group)

combined_by_group <- map(file_groups, function(file_list) {
  dfs <- map(file_list, function(f) {
    df <- read_excel(f)
    group_celltype <- str_extract(basename(f), regex(paste(celltypes, collapse = "|"), ignore_case = TRUE))
    file_name <- tools::file_path_sans_ext(basename(f))
    fix_colnames(df, file_name, group_celltype)
  })
  
  combined <- reduce(dfs, full_join, by = names(dfs[[1]])[1])
  group_columns_by_celltype(combined, names(combined)[1], celltype_order, subcol_order)
})

# -------------------------------
# PROCESSING (REGION ONLY)
# -------------------------------
region_groups <- split(file_map$file, file_map$region)

combined_by_region <- map(region_groups, function(file_list) {
  dfs <- map(file_list, function(f) {
    df <- read_excel(f)
    group_celltype <- str_extract(basename(f), regex(paste(celltypes, collapse = "|"), ignore_case = TRUE))
    file_name <- tools::file_path_sans_ext(basename(f))
    fix_colnames(df, file_name, group_celltype)
  })
  
  combined <- reduce(dfs, full_join, by = names(dfs[[1]])[1])
  group_columns_by_celltype(combined, names(combined)[1], celltype_order, subcol_order)
})

# -------------------------------
# WRITE OUTPUTS
# -------------------------------
output_folder <- file.path(folder, "combined")
dir.create(output_folder, showWarnings = FALSE)

walk(names(combined_by_group), ~ write_xlsx(combined_by_group[[.x]], file.path(output_folder, paste0("combined_", .x, ".xlsx"))))
walk(names(combined_by_region), ~ write_xlsx(combined_by_region[[.x]], file.path(output_folder, paste0("combined_", .x, ".xlsx"))))