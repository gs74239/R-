#!/usr/bin/env Rscript
################################################################################
# PCOS颗粒细胞单细胞分析 V8 Final
# 主数据: GSE240688 (BD Rhapsody, 3 PCOS + 3 Control)
# 验证: GSE138518 (bulk 3+3) + GSE155489 (bulk 4+4)
# 输出: PCOS_Results/Figures/ (PNG+PDF) + PCOS_Results/Tables/ (CSV)
################################################################################

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(ComplexHeatmap); library(circlize)
  library(RColorBrewer); library(clusterProfiler); library(org.Hs.eg.db)
  library(enrichplot); library(ggrepel); library(dplyr); library(tidyr)
  library(scales); library(patchwork)
})
options(future.globals.maxSize = 4000 * 1024^2)

out_dir <- "PCOS_Results_V6"
fig_dir <- file.path(out_dir, "Figures")
tab_dir <- file.path(out_dir, "Tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# 公共主题和颜色
theme_pub <- theme_bw(base_size = 12) +
  theme(panel.grid = element_blank(), panel.border = element_rect(color = "black", linewidth = 1),
        axis.text = element_text(color = "black", size = 11),
        axis.title = element_text(face = "bold", size = 12),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
        legend.title = element_text(face = "bold", size = 11))
cols_cond <- c("PCOS" = "#E41A1C", "Control" = "#377EB8")
cols_reg  <- c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "gray70")

# 工具函数
save_plot <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 600, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
}
save_base <- function(name, w, h, expr) {
  png(file.path(fig_dir, paste0(name, ".png")), width = w, height = h, units = "in", res = 600)
  force(expr); dev.off()
  pdf(file.path(fig_dir, paste0(name, ".pdf")), width = w, height = h)
  force(expr); dev.off()
}
save_csv <- function(df, name) write.csv(df, file.path(tab_dir, paste0(name, ".csv")), row.names = FALSE)

safe_expr <- function(obj, genes) {
  genes <- genes[genes %in% rownames(obj)]
  if (length(genes) == 0) return(NULL)
  tryCatch(as.matrix(LayerData(obj, assay = "RNA", layer = "data")[genes, , drop = FALSE]),
           error = function(e) tryCatch(as.matrix(GetAssayData(obj, assay = "RNA", slot = "data")[genes, , drop = FALSE]),
                                        error = function(e2) NULL))
}
safe_zscore <- function(mat) {
  mat <- mat[apply(mat, 1, sd, na.rm = TRUE) > 0, , drop = FALSE]
  mat <- mat[, apply(mat, 2, sd, na.rm = TRUE) > 0, drop = FALSE]
  if (nrow(mat) < 2 || ncol(mat) < 2) return(NULL)
  out <- t(scale(t(mat))); out[!is.finite(out)] <- 0
  out[out > 2.5] <- 2.5; out[out < -2.5] <- -2.5; out
}
add_pval <- function(md, yvar) {
  pv <- wilcox.test(md[[yvar]][md$condition == "PCOS"], md[[yvar]][md$condition == "Control"])$p.value
  if (pv < 0.001) "p < 0.001" else paste0("p = ", signif(pv, 3))
}

################################################################################
# STEP 1: 数据加载（从原始BD Rhapsody构建）
################################################################################
data_dir <- "data/GSE240688"
seurat <- NULL

# 尝试加载已有RDS（检查是否完整）
for (f in c("results/seurat_final.rds", "seurat_final.rds")) {
  if (file.exists(f)) {
    obj <- readRDS(f)
    if (inherits(obj, "Seurat") && ncol(obj) > 10000 &&
        "condition" %in% colnames(obj@meta.data) &&
        all(c("PCOS", "Control") %in% obj$condition)) {
      seurat <- obj
      message("✓ 加载RDS: ", f, " (", ncol(seurat), " cells)")
      break
    }
  }
}

if (is.null(seurat)) {
  message("从BD Rhapsody原始数据构建...")
  
  all_txt <- list.files(data_dir, pattern = "Expression.*\\.txt$", full.names = TRUE, recursive = TRUE)
  expr_files <- grep("\\.gz$", all_txt, invert = TRUE, value = TRUE)
  if (length(expr_files) == 0) expr_files <- list.files(data_dir, pattern = "Expression.*\\.txt\\.gz$", full.names = TRUE)
  stopifnot("未找到Expression文件" = length(expr_files) > 0)
  
  load_bd <- function(fp, sid) {
    df <- data.table::fread(fp, header = TRUE, data.table = FALSE, skip = "Cell_Index", fill = TRUE, nThread = 4)
    vc <- if ("RSEC_Adjusted_Molecules" %in% colnames(df)) "RSEC_Adjusted_Molecules" else "Raw_Molecules"
    dc <- df[, c("Cell_Index", "Gene", vc)]; colnames(dc) <- c("Cell", "Gene", "Count")
    dc <- dc[!is.na(dc$Count) & dc$Count > 0, ]
    cells <- unique(dc$Cell); genes <- unique(dc$Gene)
    Matrix::sparseMatrix(i = match(dc$Gene, genes), j = match(dc$Cell, cells), x = dc$Count,
                         dims = c(length(genes), length(cells)),
                         dimnames = list(genes, paste0(sid, "_", cells)))
  }
  
  sl <- list()
  for (i in seq_along(expr_files)) tryCatch({
    sl[[paste0("S", i)]] <- load_bd(expr_files[i], paste0("S", i))
    message("  S", i, ": ", ncol(sl[[paste0("S", i)]]), " cells")
  }, error = function(e) message("  ✗ S", i))
  
  ag <- unique(unlist(lapply(sl, rownames))); tc <- sum(sapply(sl, ncol))
  merged <- Matrix::Matrix(0, nrow = length(ag), ncol = tc, sparse = TRUE); rownames(merged) <- ag
  ci <- 1
  for (s in names(sl)) { m <- sl[[s]]; nc <- ncol(m); merged[match(rownames(m), ag), ci:(ci + nc - 1)] <- m; ci <- ci + nc }
  colnames(merged) <- unlist(lapply(sl, colnames))
  seurat <- CreateSeuratObject(counts = merged, project = "PCOS", min.cells = 3, min.features = 200)
  rm(merged, sl); gc(verbose = FALSE)
  
  # 分组
  seurat$sample <- gsub("_.*", "", colnames(seurat))
  assigned <- FALSE
  si_file <- file.path(data_dir, "sample_info.csv")
  if (file.exists(si_file)) tryCatch({
    si <- read.csv(si_file, stringsAsFactors = FALSE)
    for (cn in colnames(si)) {
      cv <- tolower(as.character(si[[cn]]))
      if (any(grepl("pcos", cv)) && any(grepl("control|normal", cv))) {
        gsm_map <- setNames(regmatches(basename(expr_files), regexpr("GSM\\d+", basename(expr_files))),
                            paste0("S", seq_along(expr_files)))
        gc_df <- data.frame(gsm = si$geo_accession, cond = ifelse(grepl("pcos", cv, ignore.case = TRUE), "PCOS", "Control"))
        seurat$condition <- gc_df$cond[match(gsm_map[seurat$sample], gc_df$gsm)]
        assigned <- TRUE; break
      }
    }
  }, error = function(e) NULL)
  if (!assigned) { sn <- as.numeric(gsub("S", "", seurat$sample)); seurat$condition <- ifelse(sn <= 3, "PCOS", "Control") }
  seurat$condition <- factor(seurat$condition, levels = c("PCOS", "Control"))
  
  # AbSeq过滤（只过滤feature，不丢细胞）
  keep_feat <- !grepl("pAbO$|^Sample-Tag|^Multiplet|-AHS\\d+|^CTRL-", rownames(seurat))
  message("移除 ", sum(!keep_feat), " 个AbSeq特征")
  seurat <- seurat[keep_feat, ]
  
  # QC
  seurat[["percent.mt"]] <- PercentageFeatureSet(seurat, pattern = "^MT-")
  n0 <- ncol(seurat)
  seurat <- subset(seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 7000 & nCount_RNA > 500 & percent.mt < 25)
  message("QC: ", n0, " → ", ncol(seurat), " cells")
  message("PCOS: ", sum(seurat$condition == "PCOS"), " | Control: ", sum(seurat$condition == "Control"))
  
  # 标准流程
  seurat <- NormalizeData(seurat, verbose = FALSE)
  seurat <- FindVariableFeatures(seurat, nfeatures = 2000, verbose = FALSE)
  seurat <- ScaleData(seurat, verbose = FALSE)
  seurat <- RunPCA(seurat, npcs = 50, verbose = FALSE)
  seurat <- RunUMAP(seurat, dims = 1:30, verbose = FALSE)
  seurat <- FindNeighbors(seurat, dims = 1:30, verbose = FALSE)
  seurat <- FindClusters(seurat, resolution = 0.5, verbose = FALSE)
  
  dir.create("results", showWarnings = FALSE)
  saveRDS(seurat, "results/seurat_final.rds")
  message("✓ 构建完成: ", ncol(seurat), " cells, ", nrow(seurat), " genes")
}

################################################################################
# STEP 2: 功能状态注释
################################################################################
if (!"cell_type" %in% colnames(seurat@meta.data) || all(seurat$cell_type == "Luteal")) {
  message("功能状态注释...")
  func_sigs <- list(
    Steroidogenic    = c("STAR","CYP11A1","HSD3B2","CYP19A1","HSD17B1","LHCGR","NR5A1","FDX1"),
    Inflammatory     = c("TNF","IL6","IL1B","CCL2","CXCL8","PTGS2","NFKB1","RELA","TLR4","S100A8","S100A9"),
    Proliferative    = c("MKI67","TOP2A","PCNA","CDK1","CCNB1","CCNB2","CCNA2","AURKA","BUB1","UBE2C","BIRC5"),
    Oxidative_Stress = c("SOD1","SOD2","CAT","GPX1","GPX4","NQO1","HMOX1","NFE2L2","TXNIP","PRDX1"),
    Metabolic        = c("FASN","ACACA","SCD","SREBF1","ACLY","LDHA","HK1","HK2","PKM","SLC2A1","PDK1"),
    Apoptotic        = c("BAX","BAK1","BCL2","CASP3","CASP9","CYCS","TP53","FAS","MCL1"),
    ECM_Remodeling   = c("MMP2","MMP9","MMP14","COL1A1","COL3A1","FN1","TIMP1","TIMP2","SPARC","TGFB1"),
    Antigen_Present  = c("HLA-DRA","HLA-DRB1","HLA-DPA1","HLA-DPB1","CD74","B2M","HLA-A","HLA-B","HLA-C")
  )
  for (nm in names(func_sigs)) func_sigs[[nm]] <- func_sigs[[nm]][func_sigs[[nm]] %in% rownames(seurat)]
  func_sigs <- func_sigs[sapply(func_sigs, length) >= 3]
  for (nm in names(func_sigs)) seurat <- AddModuleScore(seurat, features = list(func_sigs[[nm]]), name = nm, ctrl = 50)
  
  sc <- paste0(names(func_sigs), "1"); sc <- sc[sc %in% colnames(seurat@meta.data)]
  cl_scores <- seurat@meta.data %>% group_by(seurat_clusters) %>% summarise(across(all_of(sc), mean, na.rm = TRUE), .groups = "drop")
  cl_mat <- as.matrix(cl_scores[, -1]); rownames(cl_mat) <- cl_scores$seurat_clusters
  pf <- apply(cl_mat, 1, function(x) gsub("1$", "", names(which.max(x))))
  
  cnt <- table(pf); idx <- setNames(rep(1, length(cnt)), names(cnt))
  labs <- character(length(pf))
  for (i in seq_along(pf)) { fn <- pf[i]; if (cnt[fn] > 1) { labs[i] <- paste0(fn, "_", idx[fn]); idx[fn] <- idx[fn] + 1 } else labs[i] <- fn }
  names(labs) <- rownames(cl_mat)
  
  cv <- as.character(seurat$seurat_clusters)
  matched <- labs[cv]; if (all(is.na(matched))) matched <- labs[paste0("g", cv)]
  matched[is.na(matched)] <- "Unknown"
  seurat$cell_type <- as.character(matched)
  saveRDS(seurat, "results/seurat_final.rds")
}

# 公共变量
md <- seurat@meta.data
pcos_idx <- which(md$condition == "PCOS"); ctrl_idx <- which(md$condition == "Control")
cts <- sort(unique(seurat$cell_type)); n_ct <- length(cts)
ct_pal <- c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#FFFF33",
            "#A65628","#F781BF","#66C2A5","#FC8D62","#8DA0CB","#E78AC3")
ct_colors <- setNames(ct_pal[1:min(n_ct, 12)], cts)
score_cols <- grep("^(Steroidogenic|Inflammatory|Proliferative|Oxidative_Stress|Metabolic|Apoptotic|ECM_Remodeling|Antigen_Present)1$",
                   colnames(md), value = TRUE)

################################################################################
# STEP 3: DEG
################################################################################
message("DEG分析...")
Idents(seurat) <- "condition"
degs <- FindMarkers(seurat, ident.1 = "PCOS", ident.2 = "Control", test.use = "wilcox",
                    logfc.threshold = 0, min.pct = 0, verbose = FALSE)
degs$gene <- rownames(degs)
degs$regulation <- "NS"
degs$regulation[degs$p_val_adj < 0.05 & degs$avg_log2FC > 0.5] <- "Up"
degs$regulation[degs$p_val_adj < 0.05 & degs$avg_log2FC < -0.5] <- "Down"
sig_degs <- degs[degs$regulation != "NS", ]
save_csv(degs, "DEGs_all"); save_csv(sig_degs, "DEGs_significant")
message("  ", sum(sig_degs$regulation == "Up"), " up + ", sum(sig_degs$regulation == "Down"), " down")

genes_entrez <- bitr(sig_degs$gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db, drop = TRUE)

################################################################################
# ======================== 出图 ========================
################################################################################
message("========== 出图 ==========")

# Fig1: QC
tryCatch({ message("Fig1...")
  for (info in list(c("nFeature_RNA","Genes per Cell","Fig1A"),
                    c("percent.mt","Mitochondrial %","Fig1C"))) {
    pv <- add_pval(md, info[1])
    p <- ggplot(md, aes(x=condition, y=.data[[info[1]]], fill=condition)) +
      geom_violin(alpha=0.8,trim=FALSE) + geom_boxplot(width=0.2,fill="white",outlier.size=0.8) +
      scale_fill_manual(values=cols_cond) + annotate("text",x=1.5,y=max(md[[info[1]]])*0.95,label=pv,size=5,fontface="bold") +
      labs(title=info[2],x="",y=info[2]) + theme_pub + theme(legend.position="none")
    save_plot(p, info[3], 6, 7)
  }
  p <- ggplot(md, aes(x=condition, y=log10(nCount_RNA+1), fill=condition)) +
    geom_violin(alpha=0.8,trim=FALSE) + geom_boxplot(width=0.2,fill="white",outlier.size=0.8) +
    scale_fill_manual(values=cols_cond) + labs(title="UMI (log10)",x="",y="log10(UMI+1)") + theme_pub + theme(legend.position="none")
  save_plot(p, "Fig1B", 6, 7)
  qc <- md %>% group_by(condition) %>% summarise(N=n(),Mean_genes=round(mean(nFeature_RNA),1),
                                                 Median_UMI=median(nCount_RNA),Mean_MT=round(mean(percent.mt),2),.groups="drop")
  save_csv(qc, "QC_Statistics")
  # Fig1D: 各样本QC后细胞数
  md <- seurat@meta.data
  
  qc_after <- md %>% group_by(sample, condition) %>% 
    summarise(Cells = n(), .groups = "drop") %>%
    mutate(SampleLabel = paste0(sample, "\n(", condition, ")"))
  
  p <- ggplot(qc_after, aes(x = SampleLabel, y = Cells, fill = condition)) +
    geom_bar(stat = "identity", alpha = 0.9, color = "black", linewidth = 0.3) +
    geom_text(aes(label = Cells), vjust = -0.4, size = 4, fontface = "bold") +
    scale_fill_manual(values = cols_cond) +
    labs(title = "Cell Count per Sample (After QC)",
         subtitle = paste("Total:", ncol(seurat), "cells"),
         x = "", y = "Number of Cells") +
    theme_pub + theme(legend.title = element_blank())
  
  save_plot(p, "Fig1D", 8, 6)
  message("  ✓ Fig1D")
  message("  ✓")
}, error=function(e) message("  ✗ Fig1: ",conditionMessage(e)))

# Fig2: PCA
tryCatch({ message("Fig2...")
  pca_d <- as.data.frame(Embeddings(seurat,"pca")[,1:2])
  pv <- (seurat@reductions$pca@stdev)^2; pvp <- pv/sum(pv)*100
  pca_d$condition <- md$condition; pca_d$cell_type <- md$cell_type
  p <- ggplot(pca_d,aes(PC_1,PC_2,color=condition))+geom_point(size=0.8,alpha=0.6)+scale_color_manual(values=cols_cond)+
    stat_ellipse(level=0.95)+labs(title="PCA",x=paste0("PC1 (",round(pvp[1],1),"%)"),y=paste0("PC2 (",round(pvp[2],1),"%)"))+theme_pub
  save_plot(p,"Fig2A",8,7)
  p <- ggplot(pca_d,aes(PC_1,PC_2,color=cell_type))+geom_point(size=0.8,alpha=0.6)+scale_color_manual(values=ct_colors)+
    labs(title="PCA: Functional States")+theme_pub
  save_plot(p,"Fig2B",9,7)
  # Fig2C: 各亚群在PCOS和Control中的细胞比例堆叠图
  ct_prop <- md %>% group_by(cell_type, condition) %>% summarise(n=n(), .groups="drop") %>%
    group_by(condition) %>% mutate(pct=n/sum(n)*100)
  p <- ggplot(ct_prop, aes(x=condition, y=pct, fill=cell_type)) +
    geom_bar(stat="identity", position="stack", alpha=0.9, color="white", linewidth=0.2) +
    scale_fill_manual(values=ct_colors) +
    geom_text(aes(label=ifelse(pct>3, paste0(round(pct,1),"%"), "")),
              position=position_stack(vjust=0.5), size=3, color="white", fontface="bold") +
    labs(title="Cell Type Proportion", x="", y="Proportion (%)", fill="Cell Type") +
    theme_pub + theme(legend.text=element_text(size=9))
  save_plot(p, "Fig2C", 8, 7)
  # Fig2D: 每细胞平均基因数小提琴图（按亚群）
  p <- ggplot(md, aes(x=reorder(cell_type, nFeature_RNA, median), y=nFeature_RNA, fill=condition)) +
    geom_violin(alpha=0.75, trim=FALSE, position=position_dodge(0.85), scale="width") +
    geom_boxplot(width=0.15, fill="white", outlier.size=0.4,
                 position=position_dodge(0.85), outlier.alpha=0.3) +
    scale_fill_manual(values=cols_cond) +
    coord_flip() +
    labs(title="Genes per Cell by Cell Type", x="", y="Genes per Cell", fill="Condition") +
    theme_pub + theme(axis.text.y=element_text(size=9))
  save_plot(p, "Fig2D", 11, max(6, length(unique(md$cell_type)) * 0.55))
  message("  ✓")
}, error=function(e) message("  ✗ Fig2: ",conditionMessage(e)))

# Fig3: UMAP
tryCatch({ message("Fig3...")
  save_plot(DimPlot(seurat,group.by="condition",cols=cols_cond,pt.size=0.6,raster=FALSE)+
              labs(title=paste("UMAP |",ncol(seurat),"cells"))+theme_pub, "Fig3A",9,7)
  save_plot(DimPlot(seurat,group.by="cell_type",label=TRUE,label.size=4,pt.size=0.6,raster=FALSE,repel=TRUE,cols=ct_colors)+
              labs(title="UMAP: Functional States")+theme_pub, "Fig3B",10,8)
  save_plot(DimPlot(seurat,group.by="cell_type",split.by="condition",pt.size=0.4,raster=FALSE,ncol=2,cols=ct_colors)+
              labs(title="PCOS vs Control")+theme_pub, "Fig3C",16,7)
  message("  ✓")
}, error=function(e) message("  ✗ Fig3: ",conditionMessage(e)))

# Fig4: DEG
tryCatch({ message("Fig4...")
  top_lab <- head(sig_degs[order(sig_degs$p_val_adj),],30)
  p <- ggplot(degs,aes(avg_log2FC,-log10(p_val_adj),color=regulation))+geom_point(alpha=0.6,size=1.5)+
    geom_hline(yintercept=-log10(0.05),linetype="dashed")+geom_vline(xintercept=c(-0.5,0.5),linetype="dashed")+
    geom_text_repel(data=top_lab,aes(label=gene),size=3.5,fontface="italic",max.overlaps=30)+
    scale_color_manual(values=cols_reg)+labs(title=paste("Volcano:",nrow(sig_degs),"DEGs"),x=expression(log[2]~"FC"),y=expression(-log[10]~"FDR"))+theme_pub
  save_plot(p,"Fig4A",11,9)
  top30 <- head(sig_degs[order(-abs(sig_degs$avg_log2FC)),],30)
  p <- ggplot(top30,aes(reorder(gene,avg_log2FC),avg_log2FC,fill=regulation))+geom_bar(stat="identity",alpha=0.9)+
    scale_fill_manual(values=c("Up"="#E41A1C","Down"="#377EB8"))+coord_flip()+
    labs(title="Top 30 DEGs",x="",y=expression(log[2]~"FC"))+theme_pub+theme(axis.text.y=element_text(face="italic",size=10))
  save_plot(p,"Fig4B",10,12)
  save_csv(head(sig_degs[order(sig_degs$p_val_adj),],100),"Top100_DEGs")
  message("  ✓")
}, error=function(e) message("  ✗ Fig4: ",conditionMessage(e)))

# Fig5A: Top50 Heatmap
tryCatch({ message("Fig5A...")
  g50 <- head(sig_degs[order(sig_degs$p_val_adj),],50)$gene
  em <- safe_expr(seurat,g50); set.seed(42)
  si <- c(sample(pcos_idx,min(400,length(pcos_idx))),sample(ctrl_idx,min(100,length(ctrl_idx))))
  sc <- safe_zscore(em[,si]); ha <- HeatmapAnnotation(Condition=md[colnames(sc),"condition"],col=list(Condition=cols_cond))
  cf <- colorRamp2(c(-2.5,0,2.5),c("navy","white","firebrick3"))
  save_base("Fig5A",10,14,draw(Heatmap(sc,name="Z",col=cf,top_annotation=ha,show_column_names=FALSE,
                                       row_names_gp=gpar(fontsize=8,fontface="italic"),column_title="Top 50 DEGs")))
  message("  ✓")
}, error=function(e){try(dev.off(),silent=TRUE);message("  ✗ Fig5A: ",conditionMessage(e))})

# Fig5B: IR Heatmap
tryCatch({ message("Fig5B...")
  ir_hm <- c("INSR","IRS1","IRS2","PIK3CA","PIK3R1","AKT1","AKT2","FOXO1","GSK3B","MTOR","SLC2A1",
             "FASN","ACACA","SCD","SREBF1","CYP19A1","CYP11A1","HSD3B2","STAR")
  ir_hm <- ir_hm[ir_hm %in% rownames(seurat)]
  em <- safe_expr(seurat,ir_hm); set.seed(42)
  si <- c(sample(pcos_idx,min(400,length(pcos_idx))),sample(ctrl_idx,min(100,length(ctrl_idx))))
  sc <- safe_zscore(em[,si])
  ha <- HeatmapAnnotation(Condition=md[colnames(sc),"condition"],CellType=md[colnames(sc),"cell_type"],
                          col=list(Condition=cols_cond,CellType=ct_colors))
  cf <- colorRamp2(c(-2.5,0,2.5),c("navy","white","firebrick3"))
  save_base("Fig5B",10,9,draw(Heatmap(sc,name="Z",col=cf,top_annotation=ha,show_column_names=FALSE,
                                      row_names_gp=gpar(fontsize=11,fontface="bold.italic"),column_title="Insulin Resistance Related Genes")))
  message("  ✓")
}, error=function(e){try(dev.off(),silent=TRUE);message("  ✗ Fig5B: ",conditionMessage(e))})

# Fig6: Pathway
tryCatch({ message("Fig6...")
  kegg <- enrichKEGG(gene=genes_entrez$ENTREZID,organism='hsa',pvalueCutoff=0.05,qvalueCutoff=0.2)
  if(!is.null(kegg)&&nrow(kegg@result)>0){save_csv(as.data.frame(kegg),"KEGG_Pathways")
    save_plot(dotplot(kegg,showCategory=25,font.size=10)+labs(title="KEGG")+theme_pub,"Fig6A",12,10)}
  for(oi in list(c("BP","Fig6B"),c("CC","Fig6C"),c("MF","Fig6D"))){
    go <- enrichGO(gene=genes_entrez$ENTREZID,OrgDb=org.Hs.eg.db,ont=oi[1],pvalueCutoff=0.05,qvalueCutoff=0.2)
    if(!is.null(go)&&nrow(go@result)>0){save_csv(as.data.frame(go),paste0("GO_",oi[1]))
      save_plot(dotplot(go,showCategory=20,font.size=9)+labs(title=paste("GO",oi[1]))+theme_pub,oi[2],12,10)}}
  message("  ✓")
}, error=function(e) message("  ✗ Fig6: ",conditionMessage(e)))

# Fig7: Functional State
tryCatch({ message("Fig7...")
  ct_n <- md %>% group_by(cell_type) %>% summarise(N=n(),.groups="drop")
  save_plot(ggplot(ct_n,aes(reorder(cell_type,N),N,fill=cell_type))+geom_bar(stat="identity",alpha=0.9)+
              scale_fill_manual(values=ct_colors)+geom_text(aes(label=N),hjust=-0.3,size=4,fontface="bold")+
              coord_flip()+labs(title="Functional State Distribution",x="",y="Cells")+theme_pub+theme(legend.position="none"),"Fig7A",10,7)
  ct_cond <- md %>% group_by(cell_type,condition) %>% summarise(n=n(),.groups="drop") %>%
    group_by(condition) %>% mutate(pct=n/sum(n)*100)
  save_plot(ggplot(ct_cond,aes(reorder(cell_type,pct,sum),pct,fill=condition))+geom_bar(stat="identity",position="dodge",alpha=0.9)+
              scale_fill_manual(values=cols_cond)+coord_flip()+labs(title="PCOS vs Control",x="",y="%")+theme_pub,"Fig7B",11,8)
  # Fisher test
  fr <- data.frame(); for(fs in unique(seurat$cell_type)){
    tab <- table(seurat$cell_type==fs,seurat$condition); ft <- fisher.test(tab)
    pp <- sum(seurat$cell_type==fs&seurat$condition=="PCOS")/sum(seurat$condition=="PCOS")*100
    cp <- sum(seurat$cell_type==fs&seurat$condition=="Control")/sum(seurat$condition=="Control")*100
    fr <- rbind(fr,data.frame(State=fs,PCOS_pct=round(pp,2),Control_pct=round(cp,2),OR=round(ft$estimate,3),P=ft$p.value))}
  fr$FDR <- p.adjust(fr$P,method="BH"); save_csv(fr,"FunctionalState_Enrichment")
  message("  ✓")
}, error=function(e) message("  ✗ Fig7: ",conditionMessage(e)))

# Fig8: Gene Violins
tryCatch({ message("Fig8...")
  Idents(seurat) <- "condition"
  for(info in list(list(c("CYP19A1","HSD3B2","STAR","CYP11A1","INHA"),"Fig8A",5),
                   list(c("HLA-DRB5","HLA-DRB1","IL6ST","CD74","B2M"),"Fig8B",5))){
    gs <- info[[1]][info[[1]]%in%rownames(seurat)]
    if(length(gs)>=2){p <- VlnPlot(seurat,features=gs,group.by="condition",cols=cols_cond,ncol=3,pt.size=0)&theme_pub&theme(axis.text.x=element_text(angle=0))
    save_plot(p,info[[2]],14,info[[3]]*ceiling(length(gs)/3))}}
  message("  ✓")
}, error=function(e) message("  ✗ Fig8: ",conditionMessage(e)))

# Fig9: Hub Genes
tryCatch({ message("Fig9...")
  hc <- sig_degs$gene[sig_degs$gene%in%rownames(seurat)]; em <- safe_expr(seurat,hc)
  set.seed(42); cm <- cor(t(em[,sample(ncol(em),min(2000,ncol(em)))]),method="spearman")
  am <- abs(cm)^6; diag(am) <- 0; conn <- colSums(am)
  r01 <- function(x)(x-min(x,na.rm=T))/(max(x,na.rm=T)-min(x,na.rm=T)+1e-10)
  hs <- merge(data.frame(gene=names(conn),connectivity=as.numeric(conn)),
              sig_degs[,c("gene","avg_log2FC","p_val_adj","pct.1","pct.2")],by="gene")
  hs$hub_score <- 0.35*r01(hs$connectivity)+0.25*r01(abs(hs$avg_log2FC))+0.25*r01(-log10(hs$p_val_adj+1e-300))+0.15*r01((hs$pct.1+hs$pct.2)/2)
  hs <- hs[order(-hs$hub_score),]; top_hub <- head(hs,20)
  save_csv(hs,"Hub_Scores"); save_csv(top_hub,"Top20_Hub")
  top_hub$reg <- ifelse(top_hub$avg_log2FC>0,"Up","Down")
  save_plot(ggplot(top_hub,aes(reorder(gene,hub_score),hub_score,fill=reg))+geom_bar(stat="identity",alpha=0.9)+
              scale_fill_manual(values=c("Up"="#E41A1C","Down"="#377EB8"))+coord_flip()+
              labs(title="Top 20 Hub Genes",x="",y="Hub Score")+theme_pub+theme(axis.text.y=element_text(face="italic")),"Fig9A",11,9)
  message("  ✓")
}, error=function(e) message("  ✗ Fig9: ",conditionMessage(e)))

# Fig10: Biomarker
tryCatch({ message("Fig10...")
  suppressPackageStartupMessages({library(glmnet);library(randomForest);library(pROC)})
  bg <- if(exists("top_hub")) top_hub$gene[1:min(50,nrow(top_hub))] else head(sig_degs$gene,50)
  bg <- bg[bg%in%rownames(seurat)]; eb <- t(safe_expr(seurat,bg)); labels <- factor(md$condition,levels=c("Control","PCOS"))
  set.seed(42); cv <- cv.glmnet(eb,labels,family="binomial",alpha=1,nfolds=5,type.measure="auc")
  lc <- coef(cv,s="lambda.min"); lg <- rownames(lc)[lc[,1]!=0]; lg <- lg[lg!="(Intercept)"]
  ldf <- data.frame(gene=lg,coef=lc[lg,1]); ldf <- ldf[order(-abs(ldf$coef)),]
  save_csv(ldf,"LASSO_Genes"); ldf$dir <- ifelse(ldf$coef>0,"PCOS-high","Control-high")
  save_plot(ggplot(ldf,aes(reorder(gene,coef),coef,fill=dir))+geom_bar(stat="identity",alpha=0.9)+
              scale_fill_manual(values=c("PCOS-high"="#E41A1C","Control-high"="#377EB8"))+coord_flip()+
              labs(title="LASSO Biomarkers",x="",y="Coefficient")+theme_pub,"Fig10A",10,max(6,nrow(ldf)*0.4))
  set.seed(42); rf <- randomForest(x=eb,y=labels,ntree=500,importance=TRUE)
  rdf <- data.frame(gene=rownames(importance(rf)),Gini=importance(rf)[,"MeanDecreaseGini"])
  rdf <- rdf[order(-rdf$Gini),]; save_csv(rdf,"RF_Importance")
  save_plot(ggplot(head(rdf,20),aes(reorder(gene,Gini),Gini))+geom_bar(stat="identity",fill="#E41A1C",alpha=0.85)+
              coord_flip()+labs(title="RF Top 20",x="",y="Gini")+theme_pub+theme(axis.text.y=element_text(face="italic")),"Fig10B",10,9)
  biomarker_final <- intersect(lg,head(rdf$gene,20))
  if(length(biomarker_final)<3) biomarker_final <- lg[1:min(10,length(lg))]
  save_csv(data.frame(gene=biomarker_final),"Final_Biomarkers")
  message("  ✓ ",length(biomarker_final)," biomarkers")
}, error=function(e) message("  ✗ Fig10: ",conditionMessage(e)))

# Fig11: ROC
tryCatch({ message("Fig11...")
  suppressPackageStartupMessages({library(pROC);library(caret)})
  bi <- if(exists("biomarker_final")) biomarker_final else lg
  bi <- bi[bi%in%rownames(seurat)]; em <- t(safe_expr(seurat,bi))
  mdf <- as.data.frame(em); mdf$condition <- factor(md$condition,levels=c("Control","PCOS"))
  set.seed(42); folds <- createFolds(mdf$condition,k=5,returnTrain=TRUE); ap <- data.frame()
  for(i in seq_along(folds)){tr<-mdf[folds[[i]],];te<-mdf[setdiff(1:nrow(mdf),folds[[i]]),]
  gm<-glm(condition~.,data=tr,family="binomial"); ap<-rbind(ap,data.frame(actual=te$condition,prob=predict(gm,te,type="response")))}
  ro <- roc(ap$actual,ap$prob,levels=c("Control","PCOS"),direction="<"); av <- auc(ro)
  rd <- data.frame(Sp=1-ro$specificities,Se=ro$sensitivities)
  save_plot(ggplot(rd,aes(Sp,Se))+geom_line(color="#E41A1C",linewidth=1.5)+geom_abline(slope=1,intercept=0,linetype="dashed")+
              annotate("text",x=0.6,y=0.3,label=paste0("AUC = ",round(av,3)),size=5,fontface="bold")+
              labs(title="ROC",subtitle=paste(length(bi),"biomarkers, 5-fold CV"),x="1-Specificity",y="Sensitivity")+theme_pub,"Fig11A",8,8)
  save_csv(data.frame(AUC=round(av,4),N=length(bi)),"Model_Performance")
  message("  ✓ AUC=",round(av,3))
}, error=function(e) message("  ✗ Fig11: ",conditionMessage(e)))

# Fig12: Drug Targets
tryCatch({ message("Fig12...")
  drug_db <- data.frame(gene=c("INSR","PIK3CA","AKT1","AKT2","MTOR","PPARG","MAPK1","JAK1","JAK2","STAT3",
                               "ESR1","ESR2","AR","CYP19A1","CYP17A1","FASN","HMGCR","SCD","CDK1","CDK2","TP53","BCL2","TNF","IL6","IL1B","PTGS2"),
                        drug_class=c("Insulin sensitizer","PI3K inh","AKT inh","AKT inh","mTOR inh","TZD","MEK inh","JAK inh","JAK inh","STAT3 inh",
                                     "SERM","SERM","Anti-androgen","Aromatase inh","CYP17 inh","FASN inh","Statin","SCD inh","CDK inh","CDK inh",
                                     "MDM2 inh","BCL2 inh","Anti-TNF","Anti-IL6","IL1 ant","COX2 inh"),stringsAsFactors=FALSE)
  dd <- merge(drug_db[drug_db$gene%in%sig_degs$gene,],sig_degs[,c("gene","avg_log2FC","p_val_adj")],by="gene")
  dd$reg <- ifelse(dd$avg_log2FC>0,"Up in PCOS","Down in PCOS"); save_csv(dd,"Drug_Targets")
  save_plot(ggplot(dd,aes(reorder(gene,avg_log2FC),avg_log2FC,fill=reg))+geom_bar(stat="identity",alpha=0.9)+
              scale_fill_manual(values=c("Up in PCOS"="#E41A1C","Down in PCOS"="#377EB8"))+coord_flip()+
              labs(title="Druggable Targets",x="",y=expression(log[2]~"FC"))+theme_pub+theme(axis.text.y=element_text(face="italic")),
            "Fig12A",11,max(6,nrow(dd)*0.4))
  message("  ✓")
}, error=function(e) message("  ✗ Fig12: ",conditionMessage(e)))

# Fig13: GSEA (ridgeplot替代dotplot)
tryCatch({ message("Fig13...")
  gl <- sort(setNames(degs$avg_log2FC,degs$gene),decreasing=TRUE)
  gle <- gl[names(gl)%in%genes_entrez$SYMBOL]
  names(gle) <- genes_entrez$ENTREZID[match(names(gle),genes_entrez$SYMBOL)]
  gle <- sort(gle[!is.na(names(gle))],decreasing=TRUE)
  gk <- gseKEGG(geneList=gle,organism="hsa",minGSSize=10,maxGSSize=500,pvalueCutoff=0.25,verbose=FALSE)
  if(!is.null(gk)&&nrow(gk@result)>0){save_csv(as.data.frame(gk),"GSEA_KEGG")
    save_plot(ridgeplot(gk,showCategory=20)+labs(title="GSEA KEGG")+theme_pub,"Fig13A",13,11)
    for(k in seq_len(min(4,nrow(gk@result)))){pk<-gseaplot2(gk,geneSetID=gk@result$ID[k],title=gk@result$Description[k],pvalue_table=TRUE)
    save_plot(pk,paste0("Fig13B_",k),10,7)}}
  gg <- gseGO(geneList=gle,OrgDb=org.Hs.eg.db,ont="BP",minGSSize=10,maxGSSize=500,pvalueCutoff=0.25,verbose=FALSE)
  if(!is.null(gg)&&nrow(gg@result)>0){save_csv(as.data.frame(gg),"GSEA_GO_BP")
    save_plot(ridgeplot(gg,showCategory=20)+labs(title="GSEA GO BP")+theme_pub,"Fig13C",13,11)}
  message("  ✓")
}, error=function(e) message("  ✗ Fig13: ",conditionMessage(e)))

# Fig14: Cell Cycle
tryCatch({ message("Fig14...")
  seurat <- CellCycleScoring(seurat,s.features=cc.genes.updated.2019$s.genes,
                             g2m.features=cc.genes.updated.2019$g2m.genes,set.ident=FALSE)
  md <- seurat@meta.data
  cc <- md %>% group_by(condition,Phase) %>% summarise(n=n(),.groups="drop") %>% group_by(condition) %>% mutate(pct=n/sum(n)*100)
  save_plot(ggplot(cc,aes(condition,pct,fill=Phase))+geom_bar(stat="identity",position="stack",alpha=0.9)+
              scale_fill_manual(values=c("G1"="#4DAF4A","S"="#FF7F00","G2M"="#984EA3"))+
              geom_text(aes(label=paste0(round(pct,1),"%")),position=position_stack(vjust=0.5),size=4)+
              labs(title="Cell Cycle Phase",x="",y="%")+theme_pub,"Fig14A",7,7)
  save_csv(cc,"CellCycle_Stats")
  cc_ct <- md %>% group_by(cell_type,condition,Phase) %>% summarise(n=n(),.groups="drop") %>%
    group_by(cell_type,condition) %>% mutate(pct=n/sum(n)*100)
  save_plot(ggplot(cc_ct,aes(condition,pct,fill=Phase))+geom_bar(stat="identity",position="stack",alpha=0.9)+
              scale_fill_manual(values=c("G1"="#4DAF4A","S"="#FF7F00","G2M"="#984EA3"))+
              facet_wrap(~cell_type,ncol=3)+labs(title="Cell Cycle by State",x="",y="%")+theme_pub,"Fig14B",12,10)
  message("  ✓")
}, error=function(e) message("  ✗ Fig14: ",conditionMessage(e)))

# Fig15: Monocle3 Trajectory
tryCatch({ message("Fig15...")
  if(!requireNamespace("monocle3",quietly=TRUE)){remotes::install_github("cole-trapnell-lab/monocle3",upgrade="never")}
  suppressPackageStartupMessages(library(monocle3))
  expr_cds <- tryCatch(LayerData(seurat,assay="RNA",layer="counts"),error=function(e)GetAssayData(seurat,assay="RNA",slot="counts"))
  gmd <- data.frame(gene_short_name=rownames(expr_cds),row.names=rownames(expr_cds))
  cds <- new_cell_data_set(expr_cds,cell_metadata=seurat@meta.data,gene_metadata=gmd)
  cds <- preprocess_cds(cds,num_dim=30,verbose=FALSE)
  reducedDims(cds)[["UMAP"]] <- Embeddings(seurat,"umap")[colnames(cds),]
  cds <- cluster_cells(cds,reduction_method="UMAP",verbose=FALSE)
  cds <- learn_graph(cds,use_partition=TRUE,verbose=FALSE)
  save_plot(plot_cells(cds,color_cells_by="cell_type",label_groups_by_cluster=FALSE,label_leaves=FALSE,label_branch_points=TRUE,cell_size=0.8)+
              labs(title="Trajectory")+theme_pub,"Fig15A",10,8)
  save_plot(plot_cells(cds,color_cells_by="condition",label_groups_by_cluster=FALSE,label_leaves=FALSE,cell_size=0.8)+
              labs(title="Trajectory: PCOS vs Control")+theme_pub,"Fig15B",10,8)
  rc <- colnames(cds)[colData(cds)$cell_type%in%c("Steroidogenic","Steroidogenic_1","Metabolic","Metabolic_1")]
  if(length(rc)<5) rc <- colnames(cds)[1:50]
  cds <- order_cells(cds,root_cells=rc[1:min(50,length(rc))])
  save_plot(plot_cells(cds,color_cells_by="pseudotime",label_groups_by_cluster=FALSE,label_leaves=FALSE,cell_size=0.8)+
              scale_color_viridis_c(option="C")+labs(title="Pseudotime")+theme_pub,"Fig15C",10,8)
  pt_d <- data.frame(pt=pseudotime(cds),cond=colData(cds)$condition); pt_d <- pt_d[is.finite(pt_d$pt),]
  save_plot(ggplot(pt_d,aes(pt,fill=cond))+geom_density(alpha=0.5)+scale_fill_manual(values=cols_cond)+
              labs(title="Pseudotime Density",x="Pseudotime",y="Density")+theme_pub,"Fig15D",10,6)
  pt_s <- pt_d %>% group_by(cond) %>% summarise(Mean=round(mean(pt),3),Median=round(median(pt),3),SD=round(sd(pt),3),.groups="drop")
  pt_s$Wilcox_P <- wilcox.test(pt~cond,data=pt_d)$p.value; save_csv(pt_s,"Pseudotime_Stats")
  message("  ✓")
}, error=function(e) message("  ✗ Fig15: ",conditionMessage(e)))

# Fig16: CellChat
tryCatch({ message("Fig16...")
  if(!requireNamespace("CellChat",quietly=TRUE)){remotes::install_github("jinworks/CellChat",upgrade="never")}
  suppressPackageStartupMessages(library(CellChat))
  ecc <- tryCatch(as.matrix(LayerData(seurat,assay="RNA",layer="data")),
                  error=function(e)as.matrix(GetAssayData(seurat,assay="RNA",slot="data")))
  mcc <- data.frame(condition=seurat$condition,labels=factor(seurat$cell_type),row.names=colnames(seurat))
  cc_list <- list()
  for(grp in c("PCOS","Control")){
    cells <- rownames(mcc)[mcc$condition==grp]; ct_n <- table(mcc[cells,"labels"]); valid <- names(ct_n[ct_n>=10])
    if(length(valid)<2) next; cells_v <- cells[mcc[cells,"labels"]%in%valid]
    cc <- createCellChat(ecc[,cells_v],meta=mcc[cells_v,,drop=FALSE],group.by="labels")
    cc@DB <- CellChatDB.human; cc <- subsetData(cc); cc <- identifyOverExpressedGenes(cc)
    cc <- identifyOverExpressedInteractions(cc); cc <- computeCommunProb(cc,type="triMean")
    cc <- filterCommunication(cc,min.cells=10); cc <- computeCommunProbPathway(cc); cc <- aggregateNet(cc)
    cc_list[[grp]] <- cc
    save_base(paste0("Fig16_",grp,"_Network"),8,8,
              netVisual_circle(cc@net$count,vertex.weight=table(cc@idents),weight.scale=TRUE,title.name=paste(grp,"Interactions")))
    save_csv(subsetCommunication(cc),paste0("CellChat_",grp))}
  if(length(cc_list)==2){ccm<-mergeCellChat(cc_list,add.names=names(cc_list))
  save_plot((compareInteractions(ccm,show.legend=FALSE)+theme_pub)|(compareInteractions(ccm,show.legend=FALSE,measure="weight")+theme_pub),"Fig16A",12,6)
  save_base("Fig16B",10,8,netVisual_diffInteraction(ccm,weight.scale=TRUE,measure="weight"))
  save_plot(rankNet(ccm,mode="comparison",stacked=TRUE,do.stat=TRUE),"Fig16C",12,10)
  saveRDS(ccm,file.path(tab_dir,"CellChat_Merged.rds"))}
  message("  ✓")
}, error=function(e){try(dev.off(),silent=TRUE);message("  ✗ Fig16: ",conditionMessage(e))})

# Fig17: Pathway Score
tryCatch({ message("Fig17...")
  sc_c <- score_cols[score_cols%in%colnames(seurat@meta.data)]
  sl <- seurat@meta.data %>% dplyr::select(condition,dplyr::all_of(sc_c)) %>%
    pivot_longer(cols=dplyr::all_of(sc_c),names_to="Pathway",values_to="Score") %>% mutate(Pathway=gsub("1$","",Pathway))
  save_plot(ggplot(sl,aes(Pathway,Score,fill=condition))+geom_violin(alpha=0.6,position=position_dodge(0.8),scale="width")+
              geom_boxplot(width=0.12,position=position_dodge(0.8),fill="white",outlier.size=0.2)+scale_fill_manual(values=cols_cond)+
              labs(title="Pathway Activity",x="",y="Module Score")+theme_pub+theme(axis.text.x=element_text(angle=35,hjust=1)),"Fig17A",14,8)
  pt <- data.frame(); for(pw in unique(sl$Pathway)){d<-sl[sl$Pathway==pw,];wt<-wilcox.test(Score~condition,data=d)
  ms<-d%>%group_by(condition)%>%summarise(m=mean(Score),.groups="drop")
  pt<-rbind(pt,data.frame(Pathway=pw,PCOS=ms$m[ms$condition=="PCOS"],Control=ms$m[ms$condition=="Control"],P=wt$p.value))}
  pt$FDR<-p.adjust(pt$P,method="BH");pt$delta<-pt$PCOS-pt$Control
  pt$sig<-ifelse(pt$FDR<0.001,"***",ifelse(pt$FDR<0.01,"**",ifelse(pt$FDR<0.05,"*","ns")))
  pt$dir<-ifelse(pt$delta>0,"Higher in PCOS","Lower in PCOS"); save_csv(pt,"Pathway_Score_Stats")
  save_plot(ggplot(pt,aes(reorder(Pathway,delta),delta,fill=dir))+geom_bar(stat="identity",alpha=0.9)+
              geom_text(aes(label=sig),hjust=ifelse(pt$delta>0,-0.3,1.3),size=5)+
              scale_fill_manual(values=c("Higher in PCOS"="#E41A1C","Lower in PCOS"="#377EB8"))+coord_flip()+
              labs(title="Pathway Difference",x="",y="PCOS - Control")+theme_pub,"Fig17B",11,7)
  message("  ✓")
}, error=function(e) message("  ✗ Fig17: ",conditionMessage(e)))

# Fig18: IR专题 - 信号通路基因
tryCatch({ message("Fig18 IR...")
  Idents(seurat) <- "condition"
  ir_genes <- c("INSR","IRS1","IRS2","PIK3R1","PIK3CA","AKT1","AKT2","FOXO1","GSK3B","MTOR","SLC2A1","SLC2A4")
  ir_genes <- ir_genes[ir_genes%in%rownames(seurat)]
  if(length(ir_genes)>=3){p<-VlnPlot(seurat,features=ir_genes,group.by="condition",cols=cols_cond,ncol=3,pt.size=0)&theme_pub&
    theme(axis.text.x=element_text(angle=0)); save_plot(p,"Fig18A_IR_Genes",14,5*ceiling(length(ir_genes)/3))}
  met_genes <- c("FASN","ACACA","SCD","SREBF1","ACLY","LDHA","HK1","HK2","PKM","PDK1")
  met_genes <- met_genes[met_genes%in%rownames(seurat)]
  if(length(met_genes)>=3){p<-VlnPlot(seurat,features=met_genes,group.by="condition",cols=cols_cond,ncol=3,pt.size=0)&theme_pub&
    theme(axis.text.x=element_text(angle=0)); save_plot(p,"Fig18B_Metabolic_Genes",14,5*ceiling(length(met_genes)/3))}
  message("  ✓")
}, error=function(e) message("  ✗ Fig18: ",conditionMessage(e)))

# Fig18C-D: IR通路评分
tryCatch({ message("Fig18CD IR Score...")
  ir_pw <- list(Insulin_Signaling=c("INSR","IRS1","IRS2","PIK3R1","PIK3CA","AKT1","AKT2","FOXO1","GSK3B","MTOR"),
                Glucose_Transport=c("SLC2A1","SLC2A4","HK1","HK2","PKM","PFKL","LDHA","PDK1"),
                Lipogenesis=c("FASN","ACACA","SCD","SREBF1","ACLY","PPARG"),
                Androgen_Synthesis=c("CYP19A1","CYP11A1","HSD3B2","HSD17B1","STAR","NR5A1"),
                IR_Inflammation=c("TNF","IL6","IL1B","NFKB1","RELA","PTGS2","CCL2","TLR4"))
  for(nm in names(ir_pw)) ir_pw[[nm]] <- ir_pw[[nm]][ir_pw[[nm]]%in%rownames(seurat)]
  ir_pw <- ir_pw[sapply(ir_pw,length)>=3]
  for(nm in names(ir_pw)) seurat <- AddModuleScore(seurat,features=list(ir_pw[[nm]]),name=paste0("IR_",nm),ctrl=50)
  ir_sc <- paste0("IR_",names(ir_pw),"1"); ir_sc <- ir_sc[ir_sc%in%colnames(seurat@meta.data)]
  ir_long <- seurat@meta.data %>% dplyr::select(condition,dplyr::all_of(ir_sc)) %>%
    pivot_longer(cols=dplyr::all_of(ir_sc),names_to="Pathway",values_to="Score") %>% mutate(Pathway=gsub("^IR_|1$","",Pathway))
  save_plot(ggplot(ir_long,aes(Pathway,Score,fill=condition))+geom_violin(alpha=0.6,position=position_dodge(0.8),scale="width")+
              geom_boxplot(width=0.12,position=position_dodge(0.8),fill="white",outlier.size=0.2)+scale_fill_manual(values=cols_cond)+
              labs(title="Insulin Resistance Pathway Activity",x="",y="Module Score")+theme_pub+
              theme(axis.text.x=element_text(angle=30,hjust=1)),"Fig18C_IR_Score",13,8)
  # Delta bar
  irt <- data.frame(); for(pw in unique(ir_long$Pathway)){d<-ir_long[ir_long$Pathway==pw,];wt<-wilcox.test(Score~condition,data=d)
  ms<-d%>%group_by(condition)%>%summarise(m=mean(Score),.groups="drop")
  irt<-rbind(irt,data.frame(Pathway=pw,PCOS=round(ms$m[ms$condition=="PCOS"],4),Control=round(ms$m[ms$condition=="Control"],4),P=wt$p.value))}
  irt$FDR<-p.adjust(irt$P,method="BH");irt$Delta<-irt$PCOS-irt$Control
  irt$sig<-ifelse(irt$FDR<0.001,"***",ifelse(irt$FDR<0.01,"**",ifelse(irt$FDR<0.05,"*","ns")))
  irt$dir<-ifelse(irt$Delta>0,"Higher in PCOS","Lower in PCOS"); save_csv(irt,"IR_Pathway_Stats")
  save_plot(ggplot(irt,aes(reorder(Pathway,Delta),Delta,fill=dir))+geom_bar(stat="identity",alpha=0.9)+
              geom_text(aes(label=sig),hjust=ifelse(irt$Delta>0,-0.3,1.3),size=5)+
              scale_fill_manual(values=c("Higher in PCOS"="#E41A1C","Lower in PCOS"="#377EB8"))+coord_flip()+
              labs(title="IR Pathway Differences",x="",y="PCOS - Control")+theme_pub,"Fig18D_IR_Delta",11,7)
  # UMAP projection
  if("IR_Insulin_Signaling1"%in%colnames(seurat@meta.data)){
    save_plot(FeaturePlot(seurat,features="IR_Insulin_Signaling1",pt.size=0.3,raster=FALSE)+
                scale_color_gradientn(colors=c("gray90","yellow","red"))+labs(title="Insulin Signaling Score")+theme_pub,"Fig18E_IR_UMAP",9,8)}
  message("  ✓")
}, error=function(e) message("  ✗ Fig18CD: ",conditionMessage(e)))

# Fig19: GSE138518 验证
tryCatch({ message("Fig19 GSE138518...")
  if(!requireNamespace("readxl",quietly=TRUE)) install.packages("readxl"); library(readxl)
  xlsx_file <- file.path(tempdir(),"GSE138518_RNA.xlsx")
  if(!file.exists(xlsx_file)) download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE138nnn/GSE138518/suppl/GSE138518_RNA.xlsx",xlsx_file,mode="wb")
  df138 <- as.data.frame(read_excel(xlsx_file)); rownames(df138) <- make.unique(df138$SYMBOL)
  fpkm_cols <- c("N20_FPKM","N21_FPKM","N25_FPKM","P14_FPKM","P15_FPKM","P16_FPKM")
  mat138_fpkm <- as.matrix(df138[,fpkm_cols]); mat138_fpkm[is.na(mat138_fpkm)] <- 0
  colnames(mat138_fpkm) <- c("N20","N21","N25","P14","P15","P16")
  group138 <- c(rep("Control",3),rep("PCOS",3)); names(group138) <- colnames(mat138_fpkm)
  mat138 <- as.matrix(df138[,c("N20","N21","N25","P14","P15","P16")]); mat138[is.na(mat138)] <- 0
  rownames(mat138) <- make.unique(df138$SYMBOL)
  
  bio <- if(exists("biomarker_final")) biomarker_final else head(sig_degs$gene[order(sig_degs$p_val_adj)],10)
  bio_in <- bio[bio%in%rownames(mat138_fpkm)]
  vl <- data.frame(); for(g in bio_in) vl <- rbind(vl,data.frame(gene=g,expr=log2(as.numeric(mat138_fpkm[g,])+1),group=group138))
  save_plot(ggplot(vl,aes(group,expr,fill=group))+geom_boxplot(alpha=0.8)+geom_jitter(width=0.15,size=2,alpha=0.8)+
              scale_fill_manual(values=cols_cond)+facet_wrap(~gene,scales="free_y",ncol=4)+
              labs(title="Biomarker: GSE138518 (3+3)",x="",y="log2(FPKM+1)")+theme_pub+theme(legend.position="none"),
            "Fig19A_GSE138518",14,4*ceiling(length(bio_in)/4))
  vt <- data.frame(); for(g in bio_in){pe<-as.numeric(mat138_fpkm[g,group138=="PCOS"]);ce<-as.numeric(mat138_fpkm[g,group138=="Control"])
  wt<-wilcox.test(pe,ce); vt<-rbind(vt,data.frame(Gene=g,Mean_PCOS=round(mean(pe),2),Mean_Control=round(mean(ce),2),
                                                  log2FC=round(log2((mean(pe)+1)/(mean(ce)+1)),3),P=round(wt$p.value,4)))}
  vt$Validated <- vt$P<0.05; save_csv(vt,"Validation_GSE138518")
  # DEG + cross-validation
  suppressPackageStartupMessages({library(limma);library(edgeR)})
  keep<-rowSums(mat138>10)>=2; dge<-DGEList(counts=mat138[keep,],group=group138); dge<-calcNormFactors(dge)
  design<-model.matrix(~0+factor(group138)); colnames(design)<-c("Control","PCOS")
  fit<-eBayes(contrasts.fit(lmFit(voom(dge,design,plot=FALSE),design),makeContrasts(PCOS-Control,levels=design)))
  degs_bulk<-topTable(fit,number=Inf,sort.by="P"); degs_bulk$gene<-rownames(degs_bulk); save_csv(degs_bulk,"DEGs_GSE138518")
  sc_up<-sig_degs$gene[sig_degs$regulation=="Up"]; sc_down<-sig_degs$gene[sig_degs$regulation=="Down"]
  mfc<-merge(data.frame(gene=degs$gene,sc_logFC=degs$avg_log2FC),data.frame(gene=degs_bulk$gene,bulk_logFC=degs_bulk$logFC),by="gene")
  crv<-cor(mfc$sc_logFC,mfc$bulk_logFC,method="spearman")
  save_plot(ggplot(mfc,aes(sc_logFC,bulk_logFC))+geom_point(alpha=0.3,size=1,color="gray50")+
              geom_smooth(method="lm",color="red",linewidth=0.8,se=FALSE)+
              annotate("text",x=min(mfc$sc_logFC)*0.8,y=max(mfc$bulk_logFC)*0.9,label=paste0("r = ",round(crv,3)),size=5,fontface="bold")+
              labs(title="logFC: scRNA vs GSE138518",x="scRNA-seq",y="Bulk")+theme_pub,"Fig19B_Correlation",9,8)
  message("  ✓ r=",round(crv,3))
}, error=function(e) message("  ✗ Fig19: ",conditionMessage(e)))

# Fig20: GSE155489 验证
tryCatch({ message("Fig20 GSE155489...")
  gc_file <- file.path(tempdir(),"GSE155489_gc_pcos_counts.csv.gz")
  if(!file.exists(gc_file)) download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155489/suppl/GSE155489_gc_pcos_counts.csv.gz",gc_file,mode="wb")
  df155 <- read.csv(gzfile(gc_file),stringsAsFactors=FALSE)
  rownames(df155) <- make.unique(df155$gene); cc155 <- colnames(df155)[-1]
  mat155 <- as.matrix(df155[,cc155]); mat155[is.na(mat155)] <- 0
  group155 <- c(rep("Control",4),rep("PCOS",4)); names(group155) <- cc155
  
  bio_in155 <- bio[bio%in%rownames(mat155)]
  vl155 <- data.frame(); for(g in bio_in155) vl155 <- rbind(vl155,data.frame(gene=g,expr=log2(as.numeric(mat155[g,])+1),group=group155))
  save_plot(ggplot(vl155,aes(group,expr,fill=group))+geom_boxplot(alpha=0.8)+geom_jitter(width=0.15,size=2,alpha=0.8)+
              scale_fill_manual(values=cols_cond)+facet_wrap(~gene,scales="free_y",ncol=4)+
              labs(title="Biomarker: GSE155489 (4+4)",x="",y="log2(Count+1)")+theme_pub+theme(legend.position="none"),
            "Fig20A_GSE155489",14,4*ceiling(length(bio_in155)/4))
  vt155 <- data.frame(); for(g in bio_in155){pe<-as.numeric(mat155[g,group155=="PCOS"]);ce<-as.numeric(mat155[g,group155=="Control"])
  wt<-wilcox.test(pe,ce); vt155<-rbind(vt155,data.frame(Gene=g,Mean_PCOS=round(mean(pe),1),Mean_Control=round(mean(ce),1),
                                                        log2FC=round(log2((mean(pe)+1)/(mean(ce)+1)),3),P=round(wt$p.value,4)))}
  vt155$Significant <- vt155$P<0.05; save_csv(vt155,"Validation_GSE155489")
  # DEG + correlation
  suppressPackageStartupMessages({library(limma);library(edgeR)})
  keep155<-rowSums(mat155>10)>=2; dge155<-DGEList(counts=mat155[keep155,],group=group155); dge155<-calcNormFactors(dge155)
  d155<-model.matrix(~0+factor(group155)); colnames(d155)<-c("Control","PCOS")
  fit155<-eBayes(contrasts.fit(lmFit(voom(dge155,d155,plot=FALSE),d155),makeContrasts(PCOS-Control,levels=d155)))
  degs155<-topTable(fit155,number=Inf,sort.by="P"); degs155$gene<-rownames(degs155); save_csv(degs155,"DEGs_GSE155489")
  b155_up<-degs155$gene[degs155$logFC>0.5&degs155$adj.P.Val<0.05]; b155_down<-degs155$gene[degs155$logFC< -0.5&degs155$adj.P.Val<0.05]
  cu155<-intersect(sc_up,b155_up); cd155<-intersect(sc_down,b155_down); ca155<-c(cu155,cd155)
  cr155<-data.frame(Category=c("Shared Up","Shared Down","sc-only Up","sc-only Down","Bulk-only Up","Bulk-only Down"),
                    Count=c(length(cu155),length(cd155),length(setdiff(sc_up,b155_up)),length(setdiff(sc_down,b155_down)),
                            length(setdiff(b155_up,sc_up)),length(setdiff(b155_down,sc_down))))
  save_csv(cr155,"CrossValidation_GSE155489")
  save_plot(ggplot(cr155,aes(reorder(Category,Count),Count,fill=Category))+geom_bar(stat="identity",alpha=0.9)+
              geom_text(aes(label=Count),hjust=-0.3,size=4,fontface="bold")+scale_fill_brewer(palette="Set2")+coord_flip()+
              labs(title=paste("GSE155489:",length(ca155),"shared DEGs"),x="",y="Genes")+theme_pub+theme(legend.position="none"),"Fig20B_Overlap",10,6)
  mf155<-merge(data.frame(gene=degs$gene,sc_logFC=degs$avg_log2FC),data.frame(gene=degs155$gene,bulk_logFC=degs155$logFC),by="gene")
  cr155v<-cor(mf155$sc_logFC,mf155$bulk_logFC,method="spearman")
  save_plot(ggplot(mf155,aes(sc_logFC,bulk_logFC))+geom_point(alpha=0.3,size=1,color="gray50")+
              geom_point(data=mf155[mf155$gene%in%ca155,],color="#E41A1C",size=2,alpha=0.8)+
              geom_smooth(method="lm",color="red",linewidth=0.8,se=FALSE)+
              annotate("text",x=min(mf155$sc_logFC)*0.8,y=max(mf155$bulk_logFC)*0.9,label=paste0("r = ",round(cr155v,3)),size=5,fontface="bold")+
              labs(title="logFC: scRNA vs GSE155489",x="scRNA-seq",y="Bulk")+theme_pub,"Fig20C_Correlation",9,8)
  message("  ✓ Shared=",length(ca155)," r=",round(cr155v,3))
}, error=function(e) message("  ✗ Fig20: ",conditionMessage(e)))

################################################################################
# 完成
################################################################################
saveRDS(seurat, "results/seurat_final.rds")
message("\n========== V8完成 ==========")
message("Figures: ", length(list.files(fig_dir, pattern="\\.png$|\\.pdf$")))
message("Tables:  ", length(list.files(tab_dir, pattern="\\.csv$")))




# Fig1D: 各样本QC后细胞数
md <- seurat@meta.data

qc_after <- md %>% group_by(sample, condition) %>% 
  summarise(Cells = n(), .groups = "drop") %>%
  mutate(SampleLabel = paste0(sample, "\n(", condition, ")"))

p <- ggplot(qc_after, aes(x = SampleLabel, y = Cells, fill = condition)) +
  geom_bar(stat = "identity", alpha = 0.9, color = "black", linewidth = 0.3) +
  geom_text(aes(label = Cells), vjust = -0.4, size = 4, fontface = "bold") +
  scale_fill_manual(values = cols_cond) +
  labs(title = "Cell Count per Sample (After QC)",
       subtitle = paste("Total:", ncol(seurat), "cells"),
       x = "", y = "Number of Cells") +
  theme_pub + theme(legend.title = element_blank())

save_plot(p, "Fig1D", 8, 6)
message("  ✓ Fig1D")