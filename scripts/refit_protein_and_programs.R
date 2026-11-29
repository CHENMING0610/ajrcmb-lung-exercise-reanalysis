args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
workspace <- normalizePath(args[1])
out <- normalizePath(args[2])
suppressPackageStartupMessages(library(limma))
read_csv <- function(path) read.csv(file.path(workspace, path), check.names=FALSE, stringsAsFactors=FALSE)
read_tsv <- function(path) read.delim(file.path(workspace, path), check.names=FALSE, stringsAsFactors=FALSE)
read_rda <- function(path, object) {
  e <- new.env(parent = emptyenv())
  stopifnot(identical(load(file.path(workspace, path), envir=e), object))
  e[[object]]
}
write_tsv <- function(x, file) write.table(x, file.path(out,file), sep="\t", row.names=FALSE, quote=FALSE)
equal <- function(a,b,tol=1e-10) isTRUE(all.equal(unname(a),unname(b),tolerance=tol,check.attributes=FALSE))
sample_ids <- function(x, y) {
  take <- match(x,y)
  stopifnot(!anyDuplicated(x),!anyDuplicated(y),!anyNA(take))
  take
}

genes <- c(Cyp4b1="ENSRNOG00000055078", Fads1="ENSRNOG00000020480")
features <- c(Cyp4b1="NP_058695.2", Fads1="NP_445897.2")
rna20 <- read_csv("analysis_primary/rna/results/primary_sample_design.csv")
prot20 <- read_csv("analysis_followup/paired_protein/results/paired20_model_design.csv")
prot24 <- read_csv("analysis_primary/protein/results/primary_model_design.csv")
source_rna_design <- read_csv("design_audit/motrpac/primary_rna_sample_design.csv")
source_prot_design <- read_csv("matrix_qc/protein/results/primary24_design.csv")
m <- source_rna_design[sample_ids(rna20$pid,source_rna_design$pid),]
p <- source_prot_design[sample_ids(prot24$pid,source_prot_design$pid),]
stopifnot(all(rna20$sex==m$sex), all(rna20$training==m$group), all(rna20$viallabel==m$viallabel),
          all(prot24$sex==p$sex), all(prot24$training==p$group), all(prot24$viallabel==p$viallabel),
          nrow(rna20)==20, nrow(prot20)==20, nrow(prot24)==24)
prot20 <- prot20[sample_ids(rna20$pid,prot20$pid),]
p <- prot24[sample_ids(prot20$pid,prot24$pid),]
stopifnot(all(prot20$sex==rna20$sex & prot20$sex==p$sex),
          all(prot20$training==rna20$training & prot20$training==p$training),
          all(prot20$RNA_viallabel==rna20$viallabel),
          all(prot20$protein_viallabel==p$viallabel),
          all(prot20$training8w==as.integer(prot20$training=="8w")),
          all(prot24$training8w==as.integer(prot24$training=="8w")))
message('Verified PID alignment and 8w/control orientation with archived biological metadata.')
raw_rna <- read_rda("matrix_qc/rna/inputs/TRNSCRPT_LUNG_RAW_COUNTS.rda","TRNSCRPT_LUNG_RAW_COUNTS")
raw_prot <- read_rda("matrix_qc/protein/raw/PROT_LUNG_NORM_DATA.rda","PROT_LUNG_NORM_DATA")
rna_norm <- read_csv("analysis_primary/rna/results/primary_normalized_counts.csv.gz")
pi_cal <- read_tsv("project/ajrcmb_submission/hypothesis_support/results/score_gene_calibration.tsv")
pi_members <- pi_cal$gene_id[tolower(pi_cal[['R-RNO-1483255_member']])=="true"]
stopifnot(length(pi_members)==63, !any(genes %in% pi_members))
allrna <- c(unname(genes),pi_members)
extract <- function(x, feature_col, identities, samples) {
    mat <- as.matrix(x[sample_ids(identities,x[[feature_col]]), as.character(samples),drop=FALSE])
    rownames(mat) <- identities
    mat
}
rna <- extract(raw_rna,"feature_ID",allrna,rna20$viallabel)
rna <- sweep(rna, 2L, rna20$size_factor,"/")
ref_rna <- extract(rna_norm,"gene_id",allrna,rna20$viallabel)
stopifnot(equal(rna,ref_rna))
rna <- log2(rna+1)
p20 <- extract(raw_prot,"feature_ID",unname(features),prot20$protein_viallabel)
p24 <- extract(raw_prot,"feature_ID",unname(features),prot24$viallabel)
frozen_p <- read_csv("matrix_qc/protein/results/primary24_measurements.csv.gz")
stopifnot(equal(p24,extract(frozen_p,"feature_ID",unname(features),prot24$viallabel)))
stopifnot(all(is.finite(p20)),all(is.finite(p24)))
pi_value <- colMeans(t(scale(t(rna[pi_members,,drop=FALSE]))))
pi_ref <- read_tsv("project/ajrcmb_submission/hypothesis_support/results/animal_program_scores.tsv")
pi_ref <- pi_ref[sample_ids(rna20$pid, pi_ref$pid),]
stopifnot(equal(pi_value,pi_ref[['primary_gene_z__R-RNO-1483255']]))
names_of_layers <- c("RNA20_log2_DESeq2_norm+1","Protein20_official","Protein24_official")
metadata <- list(rna20,prot20,prot24)
layers <- list(rna[unname(genes),],p20,p24)
ci_hc3 <- function(fit, coef_name) {
    beta <- coef(fit)[coef_name]
    se <- sqrt(sandwich::vcovHC(fit, type="HC3")[coef_name,coef_name])
    tcrit <- qt(.975,df.residual(fit))
    data.frame(estimate=unname(beta), SE=se, low=unname(beta)-tcrit*se,
               high=unname(beta)+tcrit*se,p=2*pt(-abs(beta/se),df.residual(fit)))
}
groupmeans <- list()
for (i in seq_along(layers)) {
    frame <- metadata[[i]]
    mat <- layers[[i]]
    for (j in names(genes)) for (s in c("female", "male")) {
        ind <- frame$sex==s
        co <- mat[match(j,names(genes)),ind & frame$training=="control"]
        tr <- mat[match(j,names(genes)),ind & frame$training=="8w"]
        stopifnot(length(co)==length(tr), length(tr)==if(i==3L)6 else 5)
        groupmeans[[length(groupmeans)+1L]] <- data.frame(gene=j,layer=names_of_layers[i],sex=s,
          n_control=length(co),n_training=length(tr),control_mean=mean(co),training_mean=mean(tr),
          training_minus_control=mean(tr)-mean(co))
    }
}
gm <- do.call(rbind,groupmeans)
write_tsv(gm,"rat_group_means.tsv")

feature_ids <- read_csv("matrix_qc/protein/results/primary_test_eligible_feature_ids.csv")$feature_ID
stopifnot(length(feature_ids)==10344)
fit_protein <- function(meta,viallabels,label) {
   m <- extract(raw_prot,"feature_ID",feature_ids,viallabels)
   fit <- eBayes(lmFit(m,
                     model.matrix(~factor(sex)+I(training=="8w"),meta)),robust=TRUE,trend=FALSE)
   estimates <- fit$coefficients[,3L]; p <- fit$p.value[,3L]
   q <- p.adjust(p,"BH",n=length(feature_ids))
   se <- fit$stdev.unscaled[,3L]*sqrt(fit$s2.post)
   crit <- qt(.975,fit$df.total)
   all <- data.frame(feature_ID=feature_ids,estimate=estimates,CI95_low=estimates-crit*se,
                     CI95_high=estimates+crit*se,pvalue=p,padj_fixed_family=q,
                     observed_N=rowSums(is.finite(m)))
   source <- if (label == "protein24") "analysis_primary/protein/results/primary_protein_results.csv.gz" else
      "analysis_followup/paired_protein/results/paired20_protein_results.csv.gz"
   expected <- read_csv(source)
   expected <- expected[sample_ids(all$feature_ID,expected$feature_ID), ]
   stopifnot(identical(as.integer(all$observed_N),as.integer(expected$observed_N)),
             equal(all$estimate,expected$effect_standardized_log2_reference_ratio_difference),
             max(abs(all$padj_fixed_family-expected$padj_fixed_family)) < 1e-8,
             identical(all$padj_fixed_family < .05,expected$padj_fixed_family < .05))
   write_tsv(all,paste0(label,"_all_features.tsv"))
   idx=match(features,names(estimates))
   s <- fit$stdev.unscaled[idx,3L]*sqrt(fit$s2.post[idx]); cv <- qt(.975,fit$df.total[idx])
   data.frame(gene=names(features),layer=label,estimate=unname(estimates[idx]),CI95_low=unname(estimates[idx]-cv*s),
              CI95_high=unname(estimates[idx]+cv*s),p=unname(p[idx]),q=unname(q[idx]),
              n_significant=sum(q<.05,na.rm=TRUE))
}
fit24 <- fit_protein(prot24,prot24$viallabel,"protein24")
fit20 <- fit_protein(prot20,prot20$protein_viallabel,"protein20")
fits <- rbind(fit24,fit20)
write_tsv(fits,"rat_protein_limma_refit.tsv")
ref_24 <- read_csv("analysis_primary/protein/results/primary_protein_results.csv.gz")
ref_20 <- read_csv("analysis_followup/paired_protein/results/paired20_protein_results.csv.gz")
for (i in 1:2) {
  xx <- if(i==1) fit24 else fit20
  yy <- if(i==1) ref_24 else ref_20
  yy <- yy[sample_ids(features,yy$feature_ID),]
  stopifnot(equal(xx$estimate,yy$effect_standardized_log2_reference_ratio_difference),
            equal(xx$q,yy$padj_fixed_family,tol=1e-7),
            all(xx$n_significant==if(i==1)104 else 60))
}
cell <- interaction(rna20$sex,rna20$training)
std_pi <- as.vector(scale(pi_value))
recomputed <- list()
for (i in 1:2) for (j in seq_along(genes)) {
    std_gene <- as.vector(scale(layers[[i]][j,]))
    fit <- lm(std_pi~cell+std_gene)
    ff <- ci_hc3(fit,"std_gene")
    same <- summary(fit)$coefficients["std_gene","Estimate"]
    dx <- residuals(lm(std_gene~cell)); dy <- residuals(lm(std_pi~cell))
    stopifnot(equal(ff$estimate,sum(dx*dy)/sum(dx^2)),equal(ff$estimate,same))
    recomputed[[length(recomputed)+1L]] <- data.frame(gene=names(genes)[j],layer=if(i==1)"RNA20" else "protein20",
      ff,partial_r=cor(dx,dy))
}
assoc <- do.call(rbind,recomputed)
assoc$q <- p.adjust(assoc$p,"BH")
write_tsv(assoc,"rat_PI_association_hc3.tsv")
cat("R",as.character(getRversion()),"limma",as.character(packageVersion("limma")),"sandwich",as.character(packageVersion("sandwich")),"\n")
print(gm)
print(fits)
print(assoc)

paths <- c("R-RNO-1483255","R-RNO-191273","R-RNO-556833")
programs <- setNames(vector("list",length(paths)),paths)
for (k in paths) {
  ids <- pi_cal$gene_id[tolower(pi_cal[[paste0(k,"_member")]])=="true"]
  raw <- extract(raw_rna,"feature_ID",ids,rna20$viallabel)
  log_norm <- log2(sweep(raw,2L,rna20$size_factor,"/")+1)
  programs[[k]] <- colMeans(t(scale(t(log_norm))))
  stopifnot(equal(programs[[k]],pi_ref[[paste0("primary_gene_z__",k)]]))
}
sex <- rna20$sex=="male"
training <- rna20$training=="8w"
contrasts <- list(female_training=c(0,0,1,0),male_training=c(0,0,1,1),
  equal_sex_average_training=c(0,0,1,.5), male_minus_female_training_interaction=c(0,0,0,1))
contrasts_out<-list()
for (k in paths) {
  model <- lm(programs[[k]]~sex*training)
  V <- sandwich::vcovHC(model, type="HC3")
  for (tag in names(contrasts)) {
    a <- contrasts[[tag]]
    e <- sum(coef(model)*a)
    s <- drop(sqrt(t(a)%*%V%*%a))
    df <- df.residual(model)
    cv <- qt(.975,df)
    contrasts_out[[length(contrasts_out)+1L]] <- data.frame(pathway_id=k,contrast=tag,estimate=e,
        CI95_low=e-cv*s,CI95_high=e+cv*s,p_HC3_t=2*pt(-abs(e/s),df))
  }
}
contrasts_out <- do.call(rbind,contrasts_out)
contrasts_out$q_BH12_exploratory <- p.adjust(contrasts_out$p_HC3_t,"BH")
ref_c <- read_tsv("project/ajrcmb_submission/hypothesis_support/results/program_group_effects.tsv")
order <- match(paste(contrasts_out$pathway_id,contrasts_out$contrast),paste(ref_c$pathway_id,ref_c$contrast))
for (k in names(contrasts_out)[-(1:2)]) stopifnot(equal(contrasts_out[[k]],ref_c[[k]][order]))
write_tsv(contrasts_out,"rat_program_group_effects_BH12.tsv")
print(contrasts_out[1:4,])

six_gene_ids <- c(Cyp4b1="ENSRNOG00000055078",Crat="ENSRNOG00000018145",Gpd2="ENSRNOG00000033824",
  Fads1="ENSRNOG00000020480",Glb1="ENSRNOG00000010196")
six_prot_ids <- c(Cyp4b1="NP_058695.2",Crat="NP_001004085.1",Gpd2="NP_036868.1",
  Fads1="NP_445897.2",Glb1="NP_001101662.1")
six_rna <- log2(sweep(extract(raw_rna,"feature_ID",unname(six_gene_ids),rna20$viallabel),2L,rna20$size_factor,"/")+1)
six_prot <- extract(raw_prot,"feature_ID",unname(six_prot_ids),prot20$protein_viallabel)
predictors <- rbind(programs[[1]], six_rna)
responses <- rbind(programs[[2]], six_prot)
six_out <- lapply(seq_len(nrow(predictors)), function(i) {
  x <- predictors[i,]
  y <- responses[i,]
  m <- lm(y~cell+x)
  data.frame(relationship=c("PI_to_cholesterol",names(six_gene_ids))[i],ci_hc3(m,"x"))
})
six_out <- do.call(rbind,six_out)
six_out$q <- p.adjust(six_out$p,"BH")
ref_six <- read_tsv("project/ajrcmb_submission/hypothesis_support/results/conditional_associations.tsv")
order <- match(six_out$relationship,ref_six$relationship)
for (k in seq_along(six_out)[-1]) stopifnot(equal(six_out[[k]],ref_six[[c("relationship","estimate","SE_HC3","CI95_low","CI95_high","p_HC3_t","q_BH6_exploratory")[k]]][order]))
write_tsv(six_out,"rat_original_conditional_associations_BH6.tsv")
print(six_out)
