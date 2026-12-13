## Construction of the data set 'lambda' (data/lambda.rda)
##
## Source: GenBank J02459.1, complete genome of the bacteriophage lambda (identical to the
## RefSeq record NC_001416.1), 48,502 nucleotides.
## The sequence distributed with drimmR since version 1.0.0 differs from this record at 4
## positions (37589 c > t, 37742 c > t, 43082 g > a, 45352 g > a), whose origin is unknown
## (probably an earlier version of the sequence). These substitutions are kept so that the
## published results remain reproducible.

url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?",
              "db=nuccore&id=J02459.1&rettype=fasta&retmode=text")
fasta <- readLines(url)
lambda <- strsplit(tolower(paste(fasta[-1], collapse = "")), "")[[1]]
stopifnot(length(lambda) == 48502)
lambda[c(37589, 37742, 43082, 45352)] <- c("t", "t", "a", "a")
lambda <- seqinr::as.SeqFastadna(lambda, name = "phage", Annot = ">phage")

usethis::use_data(lambda, overwrite = TRUE)
