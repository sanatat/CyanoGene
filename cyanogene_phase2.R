#!/usr/bin/env Rscript
# CyanoGene phase 2: differential expression, GSE321668, KO vs WT.
# Requires DESeq2. Run from the project directory.
args <- commandArgs(trailingOnly=TRUE)
in_dir <- if (length(args)>=1) args[1] else 'cyanogene_results'
out_dir <- if (length(args)>=2) args[2] else 'cyanogene_phase2_results'
if (!requireNamespace('DESeq2', quietly=TRUE)) stop('Install DESeq2 first: sudo apt install r-bioc-deseq2')
suppressPackageStartupMessages(library(DESeq2))
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
write_tsv <- function(x, name) write.table(x, file=file.path(out_dir,name), sep='\t', row.names=FALSE, quote=FALSE, na='NA')
counts_in <- read.delim(file.path(in_dir,'counts.tsv'), row.names=1, check.names=FALSE)
meta <- read.delim(file.path(in_dir,'samples.tsv'), row.names=1, check.names=FALSE)
expected <- c('WT_rep1','WT_rep2','2283_rep1','2283_rep2')
stopifnot(setequal(colnames(counts_in),expected), setequal(rownames(meta),expected))
cts <- as.matrix(counts_in[,expected,drop=FALSE]); meta <- meta[expected,,drop=FALSE]
stopifnot(identical(as.character(meta$condition),c('WT','WT','delta_nfsR','delta_nfsR')),
          all(is.finite(cts)), all(cts>=0), all(cts==floor(cts)), max(cts)<=.Machine$integer.max)
storage.mode(cts) <- 'integer'
meta$condition <- factor(meta$condition, levels=c('WT','delta_nfsR'))
stopifnot(identical(colnames(cts),rownames(meta)))
keep <- rowSums(cts>=10)>=2L
if(sum(keep)<3) stop('Too few expressed genes')
cat('Accession: GSE321668\nContrast: delta_nfsR vs WT\nInput genes:',nrow(cts),'\nGenes after count filter:',sum(keep),'\n')
dds <- DESeqDataSetFromMatrix(countData=cts[keep,,drop=FALSE], colData=meta, design=~condition)
dds <- DESeq(dds)
res <- results(dds,contrast=c('condition','delta_nfsR','WT'),alpha=0.05)
r <- data.frame(gene_id=rownames(res),as.data.frame(res),row.names=NULL,check.names=FALSE)
r <- r[order(r$padj,r$pvalue,na.last=TRUE),]
r$FDR_pass <- !is.na(r$padj) & r$padj<0.05
r$direction <- ifelse(r$FDR_pass & r$log2FoldChange>=1,'up',ifelse(r$FDR_pass & r$log2FoldChange<= -1,'down','other'))
write_tsv(r,'deseq2_all.tsv')
write_tsv(r[r$FDR_pass,],'deseq2_fdr05.tsv')
strong <- r[r$direction %in% c('up','down'),]
write_tsv(strong,'deseq2_candidates.tsv')
write_tsv(head(r,30),'top30.tsv')
normalized <- counts(dds,normalized=TRUE)
write_tsv(data.frame(gene_id=rownames(normalized),normalized,check.names=FALSE),'normalized_counts.tsv')
write_tsv(data.frame(sample=colnames(dds),condition=as.character(colData(dds)$condition),size_factor=sizeFactors(dds),raw_library_counts=colSums(cts)),'size_factors.tsv')
# All finite adjusted p-values plotted; filtered genes remain in the table.
valid <- is.finite(r$log2FoldChange)&!is.na(r$padj)
png(file.path(out_dir,'volcano.png'),width=1200,height=900,res=140)
if(any(valid)) {
  x <- r$log2FoldChange[valid]; y <- -log10(pmax(r$padj[valid],1e-300)); direction <- r$direction[valid]
  colors <- ifelse(direction=='up','#b91c1c',ifelse(direction=='down','#1d4ed8','#a3a3a3'))
  plot(x,y,pch=16,cex=.6,col=colors,xlab='log2 fold change (KO / WT)',ylab='-log10 adjusted p-value',main='GSE321668: DESeq2 volcano')
  abline(v=c(-1,1),h=-log10(.05),lty=2,col='gray40')
  legend('topright',c('Up candidate','Down candidate','Other'),col=c('#b91c1c','#1d4ed8','#a3a3a3'),pch=16,bty='n')
} else {plot.new(); title('No finite adjusted p-values')}
dev.off()
png(file.path(out_dir,'MA.png'),width=1200,height=900,res=140)
plotMA(res,alpha=.05,main='DESeq2 MA plot: KO vs WT'); dev.off()
png(file.path(out_dir,'dispersion.png'),width=1200,height=900,res=140)
plotDispEsts(dds); dev.off()
# Exploratory visualization; use VST rather than raw counts for PCA.
vs <- varianceStabilizingTransformation(dds,blind=TRUE)
v <- assay(vs)
pca <- prcomp(t(v),center=TRUE,scale.=FALSE)
varp <- 100*pca$sdev^2/sum(pca$sdev^2)
write_tsv(data.frame(sample=rownames(pca$x),condition=meta$condition,PC1=pca$x[,1],PC2=pca$x[,2]),'vst_pca_scores.tsv')
png(file.path(out_dir,'vst_pca.png'),width=1200,height=900,res=140)
plot(pca$x[,1:2],pch=ifelse(meta$condition=='WT',16,17),col=ifelse(meta$condition=='WT','#1d4ed8','#b91c1c'),xlab=sprintf('PC1 (%.1f%%)',varp[1]),ylab=sprintf('PC2 (%.1f%%)',varp[2]),main='Variance-stabilized PCA',xlim=extendrange(pca$x[,1],f=.2),ylim=extendrange(pca$x[,2],f=.2));text(pca$x[,1:2],labels=rownames(meta),pos=3,cex=.8);dev.off()
# Top ranked genes, not independent validation of group separation.
ids <- head(r$gene_id[!is.na(r$padj)],30)
if(length(ids)<2) ids <- names(sort(apply(v,1,var),decreasing=TRUE))[1:min(30,nrow(v))]
hm <- v[ids,,drop=FALSE]; hm <- hm[apply(hm,1,sd)>0,,drop=FALSE]
if(nrow(hm)>=2) {
 png(file.path(out_dir,'heatmap_top30.png'),width=1200,height=1500,res=140)
 heatmap(hm,scale='row',Colv=NA,cexRow=.7,cexCol=.9,col=colorRampPalette(c('#2166ac','white','#b2182b'))(101),margins=c(9,10),main='Top-ranked genes (exploratory)');dev.off()
}
summary_lines <- c('accession=GSE321668','contrast=delta_nfsR_vs_WT','design=~condition','replicates_per_group=2',paste0('genes_total=',nrow(cts)),paste0('genes_modelled=',nrow(dds)),paste0('genes_with_adjusted_pvalue=',sum(!is.na(r$padj))),paste0('genes_FDR_lt_0.05=',sum(r$FDR_pass)),paste0('up_FDR_and_abs_LFC_ge_1=',sum(r$direction=='up')),paste0('down_FDR_and_abs_LFC_ge_1=',sum(r$direction=='down')),paste0('VST_PC1_percent=',round(varp[1],3)),paste0('VST_PC2_percent=',round(varp[2],3)),'candidate_threshold=FDR<0.05 and absolute estimated log2FC>=1 (descriptive effect-size filter, not a formal minimum-effect test)','limitations=Two biological replicates per group; association only; no independent validation; no direct target or causal function claims.')
writeLines(summary_lines,file.path(out_dir,'summary.txt'))
writeLines(capture.output(sessionInfo()),file.path(out_dir,'session_info.txt'))
saveRDS(dds,file.path(out_dir,'dds.rds'))
cat(paste(summary_lines,collapse='\n'),'\n\nTop 15 genes:\n');print(head(r[,c('gene_id','baseMean','log2FoldChange','padj','direction')],15),row.names=FALSE)
cat('\nSize factors:\n');print(sizeFactors(dds));cat('\nPhase 2 completed:',out_dir,'\n')
