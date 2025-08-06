##### GO, KEGG, and Reactome Enrichment Analysis #####

# Load required packages
library(dplyr)
library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(ggpubr)   # For combining plots
library(KEGGREST)

# 1️⃣ Extract significant proteins (example: Bonferroni p < 0.05/2920)
sig_proteins <- bone %>% 
  filter(outcome == dise) %>% 
  filter(p_value < 0.05 / 2920) %>% 
  arrange(p_value) %>%
  distinct(exposure, .keep_all = TRUE) %>%     # remove duplicates
  pull(Assay)                                  # extract protein symbols

# Convert all tested proteins to Entrez IDs for background
all_gene <- bitr(unique(assay$Assay),
                 fromType = "SYMBOL",
                 toType = "ENTREZID",
                 OrgDb = org.Hs.eg.db)

# Convert significant proteins to Entrez IDs
gene_df <- bitr(sig_proteins,
                fromType = "SYMBOL",
                toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)

sig_gene <- na.omit(as.character(gene_df$ENTREZID))   # Significant genes
bg_gene  <- na.omit(as.character(all_gene$ENTREZID))  # Background genes

# -------------------------------
# 2️⃣ GO Enrichment Analysis
# -------------------------------
ego_bp <- enrichGO(
  gene          = sig_gene,
  universe      = bg_gene,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  readable      = TRUE
)

ego_cc <- enrichGO(
  gene          = sig_gene,
  universe      = bg_gene,
  OrgDb         = org.Hs.eg.db,
  ont           = "CC",
  readable      = TRUE
)

ego_mf <- enrichGO(
  gene          = sig_gene,
  universe      = bg_gene,
  OrgDb         = org.Hs.eg.db,
  ont           = "MF",
  readable      = TRUE
)

# -------------------------------
# 3️⃣ KEGG Enrichment (with local KEGG annotations)
# -------------------------------
# 3.1 Get KEGG gene-pathway relationships and pathway names
kegg_gene <- keggLink("pathway", "hsa")   # Gene → Pathway
kegg_path <- keggList("pathway", "hsa")   # Pathway ID → Name

# 3.2 Build TERM2GENE and TERM2NAME for enricher()
kegg_gene2path <- data.frame(
  term = kegg_gene,                             # Pathway ID
  gene = sub("hsa:", "", names(kegg_gene))      # Entrez ID
)

kegg_term2name <- data.frame(
  term = names(kegg_path),                      # Pathway ID
  name = as.character(kegg_path),               # Pathway name
  stringsAsFactors = FALSE
)

# 3.3 KEGG Enrichment using enricher()
ekegg_all <- enricher(
  gene          = sig_gene,
  universe      = bg_gene,
  TERM2GENE     = kegg_gene2path,
  TERM2NAME     = kegg_term2name,
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.05
)

res_kegg <- as.data.frame(ekegg_all)
head(res_kegg[, c("ID", "Description", "GeneRatio")])

# -------------------------------
# 4️⃣ Reactome Enrichment
# -------------------------------
ereactome <- enrichPathway(
  gene          = sig_gene,
  universe      = bg_gene,
  organism      = "human",
  pvalueCutoff  = 0.1,
  readable      = TRUE
)

# -------------------------------
# 5️⃣ Extract Top Enriched Terms
# -------------------------------
df_bp <- as.data.frame(ego_bp) %>% top_n(-5, wt = p.adjust) %>% mutate(ONTOLOGY = "BP")
df_cc <- as.data.frame(ego_cc) %>% top_n(-5, wt = p.adjust) %>% mutate(ONTOLOGY = "CC")
df_mf <- as.data.frame(ego_mf) %>% top_n(-5, wt = p.adjust) %>% mutate(ONTOLOGY = "MF")

df_kegg <- res_kegg %>% top_n(-10, wt = p.adjust) %>% mutate(ONTOLOGY = "KEGG")
df_reactome <- as.data.frame(ereactome) %>% top_n(-10, wt = p.adjust) %>% mutate(ONTOLOGY = "Reactome")

# -------------------------------
# 6️⃣ Save Results
# -------------------------------
write.csv(as.data.frame(ego_bp),       "enrich/GO_bp_enrichment.csv", row.names = FALSE)
write.csv(as.data.frame(ego_cc),       "enrich/GO_cc_enrichment.csv", row.names = FALSE)
write.csv(as.data.frame(ego_mf),       "enrich/GO_mf_enrichment.csv", row.names = FALSE)
write.csv(res_kegg,                    "enrich/KEGG_enrichment.csv",  row.names = FALSE)
write.csv(as.data.frame(ereactome),    "enrich/Reactome_enrichment.csv", row.names = FALSE)
