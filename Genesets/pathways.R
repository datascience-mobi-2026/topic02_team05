install.packages("msigdbr")
install.packages("pheatmap")


#liste der suchbeggriffe
source("pathways/Literatur_Suchbegriffe.R")

#carls gene set
genesets_carl <- readRDS("Genesets/hallmarks_genesets (1).rds")

#ganze pathway library
library(msigdbr)

# alle gensets den Homo sapiens
msig_all <- msigdbr(species = "Homo sapiens")

#Hallmark, KEGG, Reactome, WikiPathway genesets
msig <- subset(msig_all, gs_collection == "H" | gs_subcollection %in% c(
      "CP:KEGG",
      "CP:REACTOME",
      "CP:WIKIPATHWAYS"
    )
)

#Funktion für:
#suche nach gene sets
#erstelle vektor mit genen (ohne doppekte)
get_genesets <- function(pathway_name) {
  
  pathway <- subset(msig, grepl(pathway_name, gs_name, ignore.case=TRUE) | grepl(pathway_name, gs_description, ignore.case=TRUE))
  
  pathway_names <- unique(pathway$gs_name)
  
  geneset_list <- list()
  
  for (pw in pathway_names) {
    
    genes <- unique(
      pathway$gene_symbol[pathway$gs_name == pw]
    )
    
    geneset_list[[pw]] <- genes
  }
  
  return(geneset_list)
}

genesets_lit <- list()

#erstelle geneset liste aller gene sets mit den suchbegriffen aus der literatur
for(term in search_terms){
  
  genesets_lit <- c(
    genesets_lit,
    get_genesets(term)
  )
}

#entferne reduntante genesets
genesets_lit <- genesets_lit[!duplicated(names(genesets_lit))]

#speichern
saveRDS(
  genesets_lit,
  file = "pathways/genesets_lit.rds"
)

#mergen von Lit und carl
genesets_merged <- c(genesets_carl$genesets, genesets_lit)
 

#jaccard Funktion
jaccard <- function(a, b) {
  length(intersect(a, b)) / # Intersect : Schnittmenge
    length(union(a, b)) # union: Vereinigungsmenge
}

#jaccard Matrix
jaccard_matrix <- outer(
  
  names(genesets_merged),
  names(genesets_merged),
  
  Vectorize(function(x, y) {
    
    jaccard(
      genesets_merged[[x]],
      genesets_merged[[y]]
    )
    
  })
)

rownames(jaccard_matrix) <- names(genesets_merged)
colnames(jaccard_matrix) <- names(genesets_merged)
diag(jaccard_matrix) <- NA
 

# JACCARDS plotten
# maximalen Jaccard pro Literatur-Set berechnen

max_jaccard <- apply(
  jaccard_matrix,
  1,
  max,
  na.rm = TRUE
)

max_jaccard_sorted <- sort(
  max_jaccard,
  decreasing = TRUE
)


# Plot
plot(
  max_jaccard_sorted,
  type = "l",      # Linie
  lwd = 3,
  col = "darkred",
  xlab = "Literature gene sets (sorted)",
  ylab = "Maximum Jaccard similarity",
  main = "Maximum Jaccard similarity to all gene sets"
)

# Threshold einzeichnen
abline(h = 0.82, col = "blue", lty = 2, lwd = 2)


#Redundanzen löschen

threshold <- 0.82

redundant_pairs <- which(
  jaccard_matrix >= threshold & upper.tri(jaccard_matrix),
  arr.ind = TRUE
)

remove_names <- c()

for(i in 1:nrow(redundant_pairs)) {
  
  row_name <- rownames(jaccard_matrix)[redundant_pairs[i, "row"]]
  col_name <- colnames(jaccard_matrix)[redundant_pairs[i, "col"]]
  
  size_row <- length(genesets_merged[[row_name]])
  size_col <- length(genesets_merged[[col_name]])
  
  if(size_row < size_col) {
    remove_names <- c(remove_names, row_name)
  } else {
    remove_names <- c(remove_names, col_name)
  }
}

remove_names <- unique(remove_names)

genesets_cleaned <- genesets_merged[
  !names(genesets_merged) %in% remove_names
]

# Heatmap aller 611 verbleibenden pathways


#heatmaps
library(pheatmap)

dont_keep <- apply(jaccard_matrix, 2, max, na.rm = TRUE) >= 0.82

pheatmap(
  jaccard_matrix[dont_keep, dont_keep],
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  treeheight_row = 0,
  treeheight_col = 0,
  main = "Jaccard similarity between all gene sets",
  legend = TRUE,
  color = colorRampPalette(
    c("antiquewhite", "orange", "red", "darkred")
  )(100)
)

keep <- !dont_keep

pheatmap(
  jaccard_matrix[keep, keep],
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  treeheight_row = 0,
  treeheight_col = 0,
  main = "Jaccard similarity between retained pathways",
  legend = TRUE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  color = colorRampPalette(
    c("antiquewhite", "orange", "red", "darkred")
  )(100)
)

# KONTROLLE:
# NOCHMALS plotten der jaccards für genesets_cleanded zur KONTROLLE , EIG unötig
#jaccard Matrix genesets_cleaned
jaccard_matrix_cleaned <- outer(
  
  names(genesets_cleaned),
  names(genesets_cleaned),
  
  Vectorize(function(x, y) {
    
    jaccard(
      genesets_cleaned[[x]],
      genesets_cleaned[[y]]
    )
    
  })
)

rownames(jaccard_matrix_cleaned) <- names(genesets_cleaned)
colnames(jaccard_matrix_cleaned) <- names(genesets_cleaned)
diag(jaccard_matrix_cleaned) <- NA

# JACCARDS plotten
# maximalen Jaccard pro cleaned-Set berechnen

max_jaccard_cleaned <- apply(
  jaccard_matrix_cleaned,
  1,
  max,
  na.rm = TRUE
)

max_jaccard_sorted_cleaned <- sort(
  max_jaccard_cleaned,
  decreasing = TRUE
)


# Plot
plot(
  max_jaccard_sorted_cleaned,
  type = "l",      # Linie
  lwd = 3,
  col = "darkred",
  xlab = "cleaned gene sets (sorted)",
  ylab = "Maximum Jaccard similarity",
  main = "Maximum Jaccard similarity of cleaned gene sets"
)

# Threshold einzeichnen
abline(h = 0.82, col = "blue", lty = 2, lwd = 2)

#formatierung der finalen Genesets 
 
  genesets_final_formatiert <- list(
      genesets = genesets_cleaned,
      description = rep(NA, length(genesets_cleaned))
    )
  names(genesets_final_formatiert$description) <- names(genesets_cleaned)

#speichern
    saveRDS(
        genesets_cleaned,
        file = "pathways/genesets_final.rds"
      )

#Barplots
    geneset_counts <- c(
      Literature = length(genesets_lit),
      Merged = length(genesets_merged),
      Cleaned = length(genesets_cleaned)
    )
    
    bp <- barplot(
      geneset_counts,
      ylim = c(0, max(geneset_counts) * 1.15),
      main = "Gene Sets Cleaning",
      ylab = "Number of gene sets",
      col = c("grey", "grey", "seashell4"),
      las = 2
    )
    
    text(
      x = bp,
      y = geneset_counts,
      labels = geneset_counts,
      pos = 3,
      cex = 0.9
    )