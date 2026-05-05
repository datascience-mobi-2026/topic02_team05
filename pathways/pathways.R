install.packages("msigdbr")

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

#Redundanzen löschen
# Funktion: Jaccard similarity
jaccard <- function(a, b) {
  length(intersect(a, b)) / length(union(a, b))
}

# Literatur-Sets behalten, wenn sie nicht zu ähnlich zu Carl-Sets sind
keep_lit <- sapply(genesets_lit, function(lit_set) {
  
  max_overlap <- max(sapply(genesets_carl$genesets, function(carl_set) {
    jaccard(lit_set, carl_set)
  }))
  
  max_overlap < 0.2   # Schwelle: unter 50% Ähnlichkeit behalten
})

genesets_lit_filtered <- genesets_lit[keep_lit]

#mergen der listen
genesets_final <- c(
  genesets_carl$genesets,
  genesets_lit_filtered
)

length(genesets_final)

#liste formatieren tum carl look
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