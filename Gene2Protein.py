if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

    BiocManager::install(c("ensembldb", "AnnotationHub"))

library(ensembldb)
library(AnnotationHub)

ah <- AnnotationHub()
edb <- ah[["AH119325"]]

tx <- transcripts(edb, filter = ~ gene_id == "ENSG00000131469")

tx_ids <- tx$tx_id

write.table(tx_ids, "transcripts.tsv", sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

print(tx_ids)

protein <- proteins(edb, filter = ~ gene_id == "ENSG00000131469")

proteinIDs <- protein$protein_id

write.table(proteinIDs, "proteins.tsv", sep="\t", row.names=FALSE, col.names=FALSE, quote=FALSE)

print(proteinIDs)

pr_df <- as.data.frame(protein)
print(head(pr_df))
print(colnames(pr_df))

pr_iranges <- IRanges(
    start = rep(1, nrow(pr_df)),
        end   = pr_df$protein_length,   
            names = pr_df$protein_id
            )

            mapping <- proteinToGenome(pr_iranges, edb)

            mapping_df <- do.call(rbind, lapply(mapping, as.data.frame))
            write.table(mapping_df, "protein_genome_map.tsv",
                        sep="\t", row.names=FALSE, quote=FALSE)