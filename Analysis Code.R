
######Salmon Import#####
#Keep coldata csv with the salmon_quant folder
salmonimport <- function(dir){
        #Where sequences and salmon results are
        path_in = paste0(dir, "salmon_gencode_quant")
        csvfile=paste0(dir, "sample_table.csv")
        #number of sequences that have results
        #setwd(path_in)
        files <- list.files(path = path_in, pattern = "*.sf", recursive = TRUE)
        names <- sub("_[^_]+$", "", files) #Remove the "_quant"
        csvfile <- file.path(csvfile)#Can edit in excel
        coldata <- read.csv(csvfile, stringsAsFactors=FALSE, sep = ";")
        
        coldata <- coldata[1:32,]
        coldata$names <- coldata$Name
        coldata$files <- file.path(path_in, paste0(coldata$names, "_quant"), "quant.sf")
        file.exists(coldata$files)
        
        library("tximeta")
        se <- tximeta(coldata)
        dim(se)
        head(rownames(se))
        gse <- summarizeToGene(se)
        levels(gse$Diagnosis) <- c("normal", "cancer")
        return(gse)
}

gse <- salmonimport("")

#####Running DE#####

####Run DDS below to remove redundancy later on in the pipeline#####
library("DESeq2")
dds <- DESeqDataSet(gse, design = ~ Diagnosis)
print(paste("The data set has", nrow(dds), "counts."))
keep <- rowSums(counts(dds)) > 1
dds <- dds[keep,]
print(paste("After filtering the data set has", nrow(dds), "counts."))
dds <- DESeq(dds)
#Will create distance heatmap and PCA plot and save them in results. Will also run DE and make a res.
all_in_one_de <- function(resultsdir){
        library("pheatmap")
        library("RColorBrewer")
        library("ggplot2")
        rld <- rlog(dds, blind = FALSE)
        sampleDists <- dist(t(assay(rld)))
        sampleDistMatrix <- as.matrix( sampleDists )
        rownames(sampleDistMatrix) <- paste( rld$Diagnosis, rld$Name, sep = " - " )
        colnames(sampleDistMatrix) <- NULL
        colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
        pheatmap(sampleDistMatrix,
                 clustering_distance_rows = sampleDists,
                 clustering_distance_cols = sampleDists,
                 col = colors, filename = paste0(resultsdir, "distanceheatmap.pdf"))
        print(paste("Saved heatmap to ", resultsdir, "called distanceheatmap.pdf"))
        pcaData <- plotPCA(rld, intgroup = c("Diagnosis", "Name"), returnData = TRUE)
        percentVar <- round(100 * attr(pcaData, "percentVar"))
        ggplot(pcaData, aes(x = PC1, y = PC2, color = Diagnosis)) +
                geom_point(size =3) +
                # geom_text(label = rownames(pcaData)) +
                xlab(paste0("PC1: ", percentVar[1], "% variance")) +
                ylab(paste0("PC2: ", percentVar[2], "% variance")) +
                coord_fixed() +
                ggtitle("PCA with rlog data (Local)")
        ggsave(paste0(resultsdir, "PCAPlot.pdf"))
        print(paste("Saved PCA Plot to ", resultsdir, "called PCAPlot.pdf"))
        res <- results(dds, alpha = 0.05)
        return(res)
}

res <- all_in_one_de("")

#####Annotation#####
annotate_genes <- function(res){
        library("AnnotationDbi")
        library("org.Hs.eg.db")
        ens.str <- substr(rownames(res), 1, 15)
        res$symbol <- mapIds(org.Hs.eg.db,
                             keys=ens.str,
                             column="SYMBOL",
                             keytype="ENSEMBL",
                             multiVals="first")
        res$entrez <- mapIds(org.Hs.eg.db,
                             keys=ens.str,
                             column="ENTREZID",
                             keytype="ENSEMBL",
                             multiVals="first")
        #res_annotated <- res
        #rownames(res_annotated) <- res_annotated$symbol
        return(res)
}

res_annotated <- annotate_genes(res)

####Extract up and down regulated Genes####
extractgenes = function(res, resultsdir){
        
        resOrdered = res[which(res$padj < 0.05), ]
        up = resOrdered[which(resOrdered$log2FoldChange > 1), ]
        dwn = resOrdered[which(resOrdered$log2FoldChange < -1), ]
        
        resNew = rbind(up, dwn)
        
        write.csv(up, paste0(resultsdir, "upregulated2.csv"), row.names = TRUE)
        write.csv(dwn, paste0(resultsdir, "downregulated2.csv"), row.names = TRUE)
        return(list(resNew, up, dwn))
        
}

de_genes <- extractgenes(res_annotated, "Project_Counts/August2023/results_gencode/")

#####Create top 20 up and top 20 down regulated genes#####
extract_top_20 <- function(genes, resultsdir, label){
        library("magrittr")
        library("dplyr")
        res_table_tb <- genes %>%
                data.frame() %>%
                tibble::rownames_to_column(var = ) %>% 
                as_tibble()
        top20_sig_genes <- res_table_tb %>% 
                arrange(padj) %>% 	#Arrange rows by padj values 		#Extract character vector of ordered genes
                head(n=20) 
        top20_sig_df <- as.data.frame(top20_sig_genes)
        write.csv(top20_sig_df, paste0(resultsdir, "top20_", label, "_genes.csv"))
        return(top20_sig_df)
}

top20_up <- extract_top_20(de_genes[[2]], "", "upregulated")#
top20_down <- extract_top_20(de_genes[[3]], "", "downregulated")


###
plot_top_20 <- function(res_annotated, dds, padj.cutoff = 0.05, lfc.cutoff = 0.58, metadata, resultsdir, label){
        padj.cutoff <- padj.cutoff
        lfc.cutoff <- lfc.cutoff
        res1_table_tb <- res_annotated %>%
                data.frame() %>%
                tibble::rownames_to_column(var = ) %>% 
                as_tibble()
        sig1 <- res1_table_tb %>%
                dplyr::filter(padj < padj.cutoff & abs(log2FoldChange) > lfc.cutoff)
        metadata <- read.csv(paste0("", metadata), header=TRUE, sep=";")
        metadata$Run <- paste0(metadata$SampleName, "_quant")
        sig1_meta <- metadata %>% 
                tibble::rownames_to_column(var="samplename") %>% 
                as_tibble()
        normalized_counts <- counts(dds, normalized=TRUE)
        normalized_counts <- normalized_counts %>% 
                data.frame() %>%
                tibble::rownames_to_column() %>% 
                as_tibble()
        top20_sig1_genes <- sig1 %>% 
                arrange(padj) %>% 	#Arrange rows by padj values
                pull(rowname)%>% 		#Extract character vector of ordered genes
                head(n=20) 
        top20_sig1_norm <- normalized_counts %>%
                dplyr::filter(rowname %in% top20_sig1_genes)
        ens.str1 <- substr(top20_sig1_norm$rowname, 1, 15)
        top20_sig1_norm$symbol <- mapIds(org.Hs.eg.db,
                                         keys=ens.str1,
                                         column="SYMBOL",
                                         keytype="ENSEMBL",
                                         multiVals="first")
        
        top20_sig1_norm <- column_to_rownames(top20_sig1_norm, var = "symbol")
        top20_sig1_norm <- top20_sig1_norm[,-1]
        
        gathered_top20_sig1 <- top20_sig1_norm %>%
                tibble::rownames_to_column(var = "Symbol") %>%
                pivot_longer(-Symbol, names_to = "samplename", values_to = "normalized_counts") %>%
                group_by(samplename)
        
        gathered_top20_sig1 <- gathered_top20_sig1 %>%
                mutate(source_name = samplename)
        
        gathered_top20_sig1 <- gathered_top20_sig1 %>%
                mutate(source_name = substr(source_name, nchar(source_name), nchar(source_name)))
        
        plot <- ggplot(gathered_top20_sig1) +
                geom_point(aes(x = Symbol, y = normalized_counts, color = source_name)) +
                labs(color = "Diagnosis") + 
                scale_color_discrete(labels = c("C" = "Cancer", "N" = "Normal")) +
                scale_y_log10() +
                xlab("Gene Symbols") +
                ylab("log10 Normalized Counts") +
                ggtitle("Top 20 Significant DE Genes for CRC vs Normal") +
                theme_bw() +
                theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
                theme(plot.title = element_text(hjust = 0.5))
        ggsave(filename = paste0(resultsdir, label, '.pdf'), plot = plot, width = 10, height = 6)
        
        
}

plot_top_20(res_annotated = res_annotated, 
            dds = dds, metadata = '', 
            padj.cutoff = 0.05,
            lfc.cutoff = 0.585,
            resultsdir = "", 
            label = "top20plot")

####Plotting top gene counts####
plot_top_gene <- function(resultsdir){
        library("ggbeeswarm")
        library('biomaRt')
        topGene1 <- res_annotated$symbol[9214]
        mart <- useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
        topGene <- getBM(filters = "hgnc_symbol", 
                         attributes = "ensembl_gene_id_version",
                         values = topGene1, mart = mart)
        topGene = topGene[[1]]
        geneCounts <- plotCounts(dds, gene = topGene, intgroup = c("Diagnosis","Name"),
                                 returnData = TRUE)
        ggplot(geneCounts, aes(x = Diagnosis, y = count, color = Name)) +
                scale_y_log10() +  
                geom_beeswarm(cex = 3) + 
                ggtitle(paste("Relative count data for the most significant DE gene: ", topGene1))
        ggsave(paste0(resultsdir, "TopGenePlot.pdf"))
        print(paste("Saved PCA Plot to ", resultsdir, "called TopGenePlot.pdf"))
        
}



geneCounts <- plotCounts(dds, gene = 'ENSG00000166311.10', intgroup = c("Diagnosis","Name"),
                         returnData = TRUE)
ggplot(geneCounts, aes(x = Diagnosis, y = count, color = Name)) +
        scale_y_log10() +  
        geom_box_plot(cex = 3) + 
        ggtitle(paste("Relative count data for the pathogenic variant gene: ", 'SMPD1'))

ggplot(geneCounts, aes(x = Diagnosis, y = count, color = Name)) +
        scale_y_log10() +  
        geom_beeswarm(cex = 3) +  
        ggtitle(paste("Relative expression for the pathogenic variant gene:", 'SMPD1')) +
        
        # Increase font sizes
        theme(
                plot.title = element_text(size = 20, face = "bold"),  # Title size
                axis.title.x = element_text(size = 16, face = "bold"),  # X-axis label
                axis.title.y = element_text(size = 16, face = "bold"),  # Y-axis label
                axis.text.x = element_text(size = 14),  # X-axis tick labels
                axis.text.y = element_text(size = 14),  # Y-axis tick labels
                legend.title = element_text(size = 16, face = "bold"),  # Legend title
                legend.text = element_text(size = 14)  # Legend text
        )

library(ggplot2)
#PERM1: ENSG00000187642.10
#RP1: ENSG00000104237.11
#PRRT2: ENSG00000167371.21
geneCounts <- plotCounts(dds, gene = 'ENSG00000167371.21', intgroup = c("Diagnosis","Name"),
                         returnData = TRUE)
#Making a box and whisker plot library(ggplot2)

ggplot(geneCounts, aes(x = Diagnosis, y = count, fill = Diagnosis)) +
        geom_boxplot(width = 0.6, outlier.shape = NA, color = "black", linewidth = 1) +
        scale_y_log10() +
        scale_fill_manual(values = c("cancer" = "#D55E00", "normal" = "#0072B2")) +  # Use colorblind-friendly palette
        labs(
                title = "Relative expression of PRRT2 by Diagnosis",
                x = "Diagnosis",
                y = "Gene Count"
        ) +
        theme_minimal(base_size = 16) +
        theme(
                plot.title = element_text(size = 20, face = "bold", hjust = 0.5),  # Center title
                axis.title.x = element_text(face = "bold"),
                axis.title.y = element_text(face = "bold"),
                axis.text = element_text(color = "black"),
                legend.position = "none",
                panel.grid.major.x = element_blank(),  # Clean up background
                panel.grid.minor = element_blank()
        )
plot_top_gene("")

mart <- useDataset("hsapiens_gene_ensembl", useMart("ensembl"))
topGene <- getBM(
        filters = "hgnc_symbol", 
        attributes = "ensembl_gene_id_version",
        values = "PERM1", mart = mart
)

###Creating Volcano Plot#####
plot_volcano <- function(resultsdir){
        library("EnhancedVolcano")
        res_shrink <- lfcShrink(dds = dds, res = res, contrast = c("Diagnosis", "cancer", "normal"), type = "normal", lfcThreshold = 0.58)
        
        ens.str3 <- substr(rownames(res_shrink), 1, 15)
        res_shrink$symbol <- mapIds(org.Hs.eg.db,
                                     keys=ens.str3,
                                     column="SYMBOL",
                                     keytype="ENSEMBL",
                                     multiVals="first")
        EnhancedVolcano(res_shrink,
                        lab = res_shrink$symbol,
                        x = 'log2FoldChange',
                        y = 'pvalue',
                        xlim = c(-8, 8),
                        title = 'Normal vs CRC (Local)',
                        FCcutoff = 1.5,
                        pointSize = 3.0,
                        labSize = 3.0)#You have to write dev.off() then dev.new() then start new plot with plot(1:10, 1:10, main="Test Plot")
        pdf(file = paste0(resultsdir, "VolcanoPlot.pdf"))
        
}

plot_volcano("")

##Set Thresholds
perform_GO_analysis <- function(res, resultsdir, padj.cutoff = 0.05, lfc.cutoff = 0.58) {
        # Libraries
        library("magrittr")
        library("tibble")
        library("org.Hs.eg.db")
        library("clusterProfiler")
        library("tidyverse") 
        
        # Convert to tibble, only if 'rowname' column doesn't exist
        if (!"rowname" %in% names(res)) {
                res_table_tb <- res %>%
                        data.frame() %>%
                        tibble::rownames_to_column() %>% 
                        as_tibble()
        } else {
                res_table_tb <- as_tibble(res)
        }
        
        # Get significant genes
        sig <- res_table_tb %>%
                dplyr::filter(padj < padj.cutoff & abs(log2FoldChange) > lfc.cutoff)
        
        # Order by padj and split up and down regulated genes
        up = res_table_tb[which(res_table_tb$log2FoldChange > 0), ]
        dwn = res_table_tb[which(res_table_tb$log2FoldChange < 0), ]
        up_sig = res_table_tb[which(sig$log2FoldChange > 0), ]
        dwn_sig = res_table_tb[which(sig$log2FoldChange < 0), ]
        
        # Convert upregulated genes to tibble and get significant ones
        up_table_tb <- as_tibble(up)
        
        # Convert downregulated genes to tibble and get significant ones
        down_table_tb <- as_tibble(dwn)
        
        # Process gene names
        up_table_tb$rowname <- sub("\\.\\d+", "", up_table_tb$rowname)
        down_table_tb$rowname <- sub("\\.\\d+", "", down_table_tb$rowname)
        
        # GO enrichment for upregulated genes
        ego_up1 <- enrichGO(gene = up_table_tb$rowname,
                            universe = sub("\\.\\d+", "", as.character(res_table_tb$rowname)),
                            keyType = "ENSEMBL",
                            OrgDb = org.Hs.eg.db,
                            ont = "BP",
                            pAdjustMethod = "BH",
                            qvalueCutoff = 0.05,
                            readable = TRUE)
        
        up_plot <- barplot(ego_up1, showCategory = 25)
        ggsave(filename = paste0(resultsdir, "ego_up1_barplot_2025.pdf"), plot = up_plot, width = 10, height = 11)
        
        ggplot(ego_up1)
        # GO enrichment for downregulated genes
        ego_down1 <- enrichGO(gene = down_table_tb$rowname,
                              universe = sub("\\.\\d+", "", as.character(res_table_tb$rowname)),
                              keyType = "ENSEMBL",
                              OrgDb = org.Hs.eg.db,
                              ont = "BP",
                              pAdjustMethod = "BH",
                              qvalueCutoff = 1,
                              readable = TRUE)
  
        dwn_plot <- barplot(ego_down1, showCategory = 25)
        ggsave(filename = paste0(resultsdir, "ego_dwn1_barplot_2025.pdf"), plot = dwn_plot, width = 10, height = 11)
        
        return(list(up = ego_up1, down = ego_down1))
}

# Usage:
perform_GO_analysis(res, resultsdir = "")




#######KEGG ANALYSIS#######

###Making an upregulated res1_table_tb

performGSEA <- function(res = res_annotated, up, dwn, resultsdir, save_path_up, save_path_down) {
        library(dplyr)
        
        # Convert to tibble, only if 'rowname' column doesn't exist
        if (!"rowname" %in% names(res)) {
                res_table_tb <- res %>%
                        data.frame() %>%
                        tibble::rownames_to_column() %>% 
                        as_tibble()
        } else {
                res_table_tb <- as_tibble(res)
        }
        
        # Get significant genes
        sig <- res_table_tb %>%
                dplyr::filter(padj < padj.cutoff & abs(log2FoldChange) > lfc.cutoff)
        
        # Order by padj and split up and down regulated genes
        up = res_table_tb[which(res_table_tb$log2FoldChange > 0), ]
        dwn = res_table_tb[which(res_table_tb$log2FoldChange < 0), ]
        ## For upregulated genes
        
        # Remove any NA values
        res1_entrez_up <- dplyr::filter(up, entrez != "NA")
        # Remove any Entrez duplicates
        res1_entrez_up <- res1_entrez_up[which(!duplicated(res1_entrez_up$entrez)), ]
        
        # Extract the foldchanges
        foldchanges1_up <- res1_entrez_up$log2FoldChange
        
        # Name each fold change with the corresponding Entrez ID
        names(foldchanges1_up) <- res1_entrez_up$entrez
        
        # Sort fold changes in decreasing order
        foldchanges1_up <- sort(foldchanges1_up, decreasing = TRUE)
        
        # GSEA using gene sets from KEGG pathways
        gseaKEGG1_up <- gseKEGG(geneList = foldchanges1_up,
                                organism = "hsa",
                                nPerm = 1000,
                                minGSSize = 20,
                                pvalueCutoff = 0.99,
                                verbose = FALSE)
        
        gseaKEGG_res1_up <- gseaKEGG1_up@result
        write.csv(gseaKEGG_res1_up, paste0(resultsdir, save_path_up), quote = FALSE)
        
        ## For downregulated genes
        
        # Remove any NA values
        res1_entrez_down <- dplyr::filter(dwn, entrez != "NA")
        # Remove any Entrez duplicates
        res1_entrez_down <- res1_entrez_down[which(!duplicated(res1_entrez_down$entrez)), ]
        
        # Extract the foldchanges
        foldchanges1_down <- res1_entrez_down$log2FoldChange
        
        # Name each fold change with the corresponding Entrez ID
        names(foldchanges1_down) <- res1_entrez_down$entrez
        
        # Sort fold changes in decreasing order
        foldchanges1_down <- sort(foldchanges1_down, decreasing = TRUE)
        
        # GSEA using gene sets from KEGG pathways
        gseaKEGG1_down <- gseKEGG(geneList = foldchanges1_down,
                                  organism = "hsa",
                                  nPerm = 1000,
                                  minGSSize = 20,
                                  pvalueCutoff = 0.99,
                                  verbose = FALSE)
        
        gseaKEGG_res1_down <- gseaKEGG1_down@result
        write.csv(gseaKEGG_res1_down, paste0(resultsdir, save_path_down), quote = FALSE)
        
        return(list(up = gseaKEGG_res1_up, down = gseaKEGG_res1_down))
}

# Usage:
performGSEA(
        up = up_data,
        dwn = dwn_data,
        resultsdir = "",
        save_path_up = "kegg_up.csv",
        save_path_down = "kegg_down.csv")