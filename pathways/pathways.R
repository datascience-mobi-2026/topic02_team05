install.packages("msigdbr")
install.packages("pheatmap")


#liste der suchbeggriffe
source("pathways/Literatur_Suchbegriffe.R")

#carls gene set
genesets_carl <- readRDS("pathways/hallmarks_genesets (1).rds")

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

#speichern
saveRDS(
  genesets_lit,
  file = "pathways/genesets_lit.rds"
)

#entferne reduntante genesets
genesets_lit <- genesets_lit[!duplicated(names(genesets_lit))]
 

#jaccard Funktion
jaccard <- function(a, b) {
  length(intersect(a, b)) / # Intersect : Schnittmenge
    length(union(a, b)) # union: Vereinigungsmenge
}

 # jaccard Matrix
  jaccard_matrix <- outer(
      
        # Iterarion von outer() über alle spalten / zeilen Namen (pathways)
        names(genesets_lit),
      names(genesets_carl$genesets),
     
        # Anwendung der Funktionen auf alle Kombinationen der Gene Sets
        Vectorize(function(lit_name, carl_name) {
            
              jaccard(
                  genesets_lit[[lit_name]], # rausziehen des Genesets aus dem jeweiligen Pathway
                  genesets_carl$genesets[[carl_name]]
                )
            
            })
    )

rownames(jaccard_matrix) <- names(genesets_lit)
colnames(jaccard_matrix) <- names(genesets_carl$genesets)
 
# Overlap Coefficient
 overlap_coefficient <- function(a, b) {
     length(intersect(a, b)) / min(length(a), length(b))
   }
# Overlap Matrix
   overlap_matrix <- outer(
       names(genesets_lit),
       names(genesets_carl$genesets),
       Vectorize(function(lit_name, carl_name) {
           overlap_coefficient(
               genesets_lit[[lit_name]],
               genesets_carl$genesets[[carl_name]]
             )
         })
     )
 rownames(overlap_matrix) <- names(genesets_lit)
 colnames(overlap_matrix) <- names(genesets_carl$genesets)

library(pheatmap)
#heatmaps

pheatmap(
     jaccard_matrix[
         apply(jaccard_matrix, 1, max) >= 0.17,
       ],
     cluster_rows = TRUE,
     cluster_cols = TRUE,
     treeheight_row = 0,
     treeheight_col = 0,
     main = "Jaccard similarity between literature and hallmark gene sets",
     legend = TRUE,
     color = colorRampPalette(
         c("antiquewhite", "orange", "red", "darkred")
       )(100)
   )

pheatmap(
     overlap_matrix[
         apply(overlap_matrix, 1, max) < 0.7,
       ],
    cluster_rows = TRUE,
     cluster_cols = TRUE,
    treeheight_row = 0,
    treeheight_col = 0,
     show_rownames = FALSE,
     main = "Overlap coefficient between literature and hallmark gene sets",
     legend = TRUE,
     color = colorRampPalette(
         c("antiquewhite", "orange", "red", "darkred")
       )(100)
   )


# JACCARDS plotten
# maximalen Jaccard pro Literatur-Set berechnen

max_jaccard <- sapply(
  genesets_lit,
  function(lit_set) {
    
    max(sapply(
      genesets_carl$genesets,
      
      function(carl_set) {
        jaccard(lit_set, carl_set)
      }
    ))
  }
)

# sortieren (hoch -> niedrig)
max_jaccard_sorted <- sort(max_jaccard, decreasing = TRUE)

# Plot
plot(
  max_jaccard_sorted,
  type = "l",      # Linie
  lwd = 3,
  col = "darkred",
  xlab = "Literature gene sets (sorted)",
  ylab = "Maximum Jaccard similarity",
  main = "Maximum Jaccard similarity to Carl gene sets"
)

# Threshold einzeichnen
abline(h = 0.17, col = "blue", lty = 2, lwd = 2)

#OVERLAPS plotten
# maximalen overlap coefficient pro Literatur-Set berechnen

max_overlap <- sapply(
  genesets_lit_jaccard,
  
  function(lit_set) {
    
    max(sapply(
      genesets_carl$genesets,
      
      function(carl_set) {
        overlap_coefficient(lit_set, carl_set)
      }
    ))
  }
)

# sortieren
max_overlap_sorted <- sort(max_overlap, decreasing = TRUE)

# Plot
plot(
  max_overlap_sorted,
  type = "l",
  lwd = 3,
  col = "darkred",
  xlab = "Literature gene sets (sorted)",
  ylab = "Maximum overlap coefficient",
  main = "Maximum overlap coefficient to Carl gene sets"
)

# Threshold
abline(
  h = 0.7,
  col = "blue",
  lty = 2,
  lwd = 2
)





#Redundanzen löschen

keep_lit <- sapply(genesets_lit, function(lit_set) {
     
      max_jaccard <- max(sapply(
           genesets_carl$genesets,
           
             function(carl_set) {
                 jaccard(lit_set, carl_set)
               }
         ))
      
         max_jaccard < 0.17
     })

genesets_lit_jaccard <- genesets_lit[keep_lit]

# Literatur-Sets behalten mit overlap < 0,7
 keep_lit <- sapply(genesets_lit_jaccard, function(lit_set) {
     
       max_overlap <- max(sapply(
           genesets_carl$genesets,
           
             function(carl_set) {
                 overlap_coefficient(lit_set, carl_set)
               }
         ))
       
         max_overlap < 0.7
     })

 genesets_lit_jaccard_overlap <- genesets_lit_jaccard[keep_lit]
 
  #mergen der listen
    genesets_final <- c(
        genesets_carl$genesets,
        genesets_lit_jaccard
      )
  genesets_final_formatiert <- list(
      genesets = genesets_final,
      description = rep(NA, length(genesets_final))
    )
  names(genesets_final_formatiert$description) <- names(genesets_final)
  #speichern
    saveRDS(
        genesets_final,
        file = "pathways/genesets_final.rds"
      )

#Barplots
    geneset_counts <- c(
      Literature = length(genesets_lit),
      Jaccard = length(genesets_lit_jaccard),
      Hallmarks = length(genesets_carl$genesets)
    )
    
    bp <- barplot(
      geneset_counts,
      ylim = c(0, max(geneset_counts) * 1.15),
      main = "Gene Sets Cleaning",
      ylab = "Number of gene sets",
      col = c("grey", "seashell4", "seashell4"),
      las = 2
    )
    
    text(
      x = bp,
      y = geneset_counts,
      labels = geneset_counts,
      pos = 3,
      cex = 0.9
    )

#-----------test code für die console----------

# wie gut funktioniert die Suche in der Datenbank mit den Suchbegriffen aus Literatur --> 87%
hits_per_term <- sapply(search_terms, function(term)
  length(get_genesets(term))
)

success_rate <- mean(hits_per_term > 0) * 100

cat("Trefferquote:", round(success_rate, 1), "%\n")

#Wie ist die Reduncanz der beiden listen? --> 48% der genesets
total_overlap <- sum(
  sapply(
    genesets_lit,
    
    function(lit_set){
      
      max(
        sapply(
          genesets_carl$genesets,
          
          function(carl_set){
            
            length(intersect(lit_set, carl_set))
            
          }
        )
      )
    }
  )
)

total_overlap
total_genes <- sum(lengths(genesets_lit))

overlap_fraction <- total_overlap / total_genes

overlap_fraction