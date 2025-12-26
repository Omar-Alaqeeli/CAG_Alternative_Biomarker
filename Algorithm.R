# --- SETTINGS ---
folder_path <- "~/Desktop/Pathological/"   # folder with your sequence files
pattern <- "\\.txt$"                # adjust to your file type (e.g. "\\.fasta$")

# --- BUILD 64 CODONS ---
bases <- c("A","C","G","T")
codons64 <- as.vector(outer(bases, outer(bases, bases, paste0), paste0))

# Function to compute combined max runs for one file
compute_max_runs <- function(file_path) {
  # read sequence and clean
  lines <- readLines(file_path, warn = FALSE)
  lines <- lines[!grepl("^>", lines)]               # drop FASTA headers
  seq_raw <- toupper(paste(lines, collapse = ""))
  
  # split into clean fragments
  fragments <- unlist(strsplit(seq_raw, "[^ACGT]+"))
  fragments <- fragments[nchar(fragments) >= 3]
  
  # initialize frame-wise maxima
  max_runs_by_frame <- list(
    frame1 = setNames(integer(length(codons64)), codons64),
    frame2 = setNames(integer(length(codons64)), codons64),
    frame3 = setNames(integer(length(codons64)), codons64)
  )
  
  k <- 3
  
  # process fragments
  for (frag in fragments) {
    n <- nchar(frag)
    if (n < k) next
    for (frame in 0:2) {
      starts <- seq(1 + frame, n - k + 1, by = k)
      if (length(starts) == 0) next
      codon_vec <- substring(frag, starts, starts + k - 1)
      r <- rle(codon_vec)
      for (i in seq_along(r$values)) {
        cod <- r$values[i]
        run_len <- r$lengths[i]
        if (!is.na(cod) && cod %in% codons64) {
          key <- paste0("frame", frame + 1)
          if (run_len > max_runs_by_frame[[key]][cod]) {
            max_runs_by_frame[[key]][cod] <- run_len
          }
        }
      }
    }
  }
  
  # combined max across frames
  combined_max <- setNames(integer(length(codons64)), codons64)
  for (cod in codons64) {
    combined_max[cod] <- max(
      max_runs_by_frame$frame1[cod],
      max_runs_by_frame$frame2[cod],
      max_runs_by_frame$frame3[cod]
    )
  }
  
  return(combined_max)
}

# --- ITERATE ALL FILES ---
files <- list.files(folder_path, pattern = pattern, full.names = TRUE)

# build one row per file
results_list <- list()
for (f in files) {
  cat("Processing:", basename(f), "\n")
  combined <- compute_max_runs(f)
  results_list[[tools::file_path_sans_ext(basename(f))]] <- combined
}

# convert list to data frame (files as rows, codons as columns)
result_matrix <- do.call(rbind, results_list)
result_matrix <- as.data.frame(result_matrix, stringsAsFactors = FALSE)

# add file names as a column
result_matrix <- cbind(File = rownames(result_matrix), result_matrix)
rownames(result_matrix) <- NULL

# --- OUTPUT ---
print(result_matrix)

# save to CSV if needed
write.csv(result_matrix, file = "codon_max_repeats_by_file.csv", row.names = FALSE)