# Do NOT auto-install: that writes into the user's home library at run time,
# which is both a surprise side effect and unreproducible. The container
# provides these packages; if they are missing, fail loudly instead.
for (package in c('optparse')) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Required R package '", package, "' is not installed. ",
         "Please run this inside the pipeline container.")
  }
  suppressPackageStartupMessages(library(package, character.only = TRUE))
}

option_list = list(
  make_option(c("-i", "--input"), type="character", default=NULL, 
              help="mgmt bed file", metavar="character"),
  make_option(c("-p", "--probes"), type="character", default=NULL, 
              help="top probes", metavar="character"),
  make_option(c("-m", "--model"), type="character", default=NULL, 
              help="mgmt prediction model", metavar="character"),
  make_option(c("-c", "--cpgs"), type="character", default=NULL,
              help="model sites mapped to CpGs (data/mgmt_model_cpgs_hg38.tsv)", metavar="character"),
  make_option(c("-o", "--out_dir"), type="character", default=NULL, 
              help="output directory", metavar="character"),
  make_option(c("-s", "--sample"), type="character", default=NULL, 
              help="sample", metavar="character")
)

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

if (is.null(opt$cpgs) || !file.exists(opt$cpgs)) {
  stop("--cpgs is required: the table mapping the model's sites to CpGs")
}

load(opt$probes)
load(opt$model)

# The model was fitted on strand-specific calls: its 137 sites (pred_pos) are
# the + strand C of a CpG or the - strand C, which sits on the G one base to the
# right. modkit --combine-strands reports each CpG once, at its + strand C, so
# matching pred_pos directly found only the 73 + strand sites and silently
# dropped the rest. Each model site now takes the strand-combined value of its
# CpG, which keeps the weighting of the average the model was fitted on.
sites <- read.delim(opt$cpgs, comment.char = "#")
if (!setequal(sites$model_pos, pred_pos)) {
  stop(opt$cpgs, " does not list the same sites as the model's pred_pos")
}

mgmt_meth <- read.delim(opt$input,header = F)
# modkit bedMethyl is all-tab delimited: column 11 is the percent modified
# (column 10 is Nvalid_cov). Older mixed-delimiter output packed both into V10.
cpg_value <- setNames(as.numeric(mgmt_meth$V11), mgmt_meth$V2)
site_value <- cpg_value[as.character(sites$cpg_start)]
assessed <- !is.na(site_value)

if (!any(assessed)) {
  stop("No MGMT promoter CpG sites from the prediction model were found in ", opt$input)
}

mgmt_average <- mean(site_value[assessed])
mgmt <- data.frame(average=mgmt_average)
pred <- predict(log.model,newdata = mgmt,type = "response")
mgmt$pred <- pred[[1]]
if (pred[[1]] <0.5){mgmt$status <- "Unmethylated"} else {mgmt$status <- "Methylated"}
# How much of the model the average rests on, for the report
mgmt$cpgs_assessed <- length(unique(sites$cpg_start[assessed]))
mgmt$cpgs_model    <- length(unique(sites$cpg_start))
mgmt$sites_assessed <- sum(assessed)
mgmt$sites_model    <- nrow(sites)
write.csv(mgmt,file=paste0(opt$out_dir,"/",opt$sample,"_mgmt_status.csv"),row.names = F)