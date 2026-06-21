# scripts/download_crdt.R
# Fetch the public COVID Racial Data Tracker (CRDT) dataset used by the
# real-world fit. Source: The COVID Tracking Project (CC-BY).
dir.create("data/external", recursive = TRUE, showWarnings = FALSE)
url <- "https://raw.githubusercontent.com/COVID19Tracking/covid-tracking-data/master/data/crdt.csv"
dest <- "data/external/crdt.csv"
download.file(url, dest, mode = "wb")
cat("downloaded", dest, "(", file.size(dest), "bytes )\n")
